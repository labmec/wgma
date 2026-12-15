/**
   modal_2d.cpp

   Modal analysis of waveguides with a 2D cross-section, with optional
   periodic boundaries.

   All the simulation data is read from a .json file:

   USAGE: ./modal_2d param_file.json

   Required keys:
   - "meshfile"      : .msh file (gmsh) of the cross-section
   - "prefix"        : prefix for all output files (directories are created)
   - "wl_vec"        : list of wavelengths (or "wavelength": single value)
   - "ref_index_map" : region name -> refractive index. Each entry can be
                       a number, [re, im] or the path of a csv file with
                       columns (wl n k) separated by spaces
   - "porder"        : polynomial order
   - "n_eigen"       : number of eigenvalues to be computed

   Optional keys (default value):
   - "bcs"                : boundary name -> "PEC" | "PMC" ({}).
                            Only the listed 1D regions (and periodic ones)
                            are treated as boundaries, since meshes may
                            contain interior 1D regions (e.g. arcs)
   - "periodic_bcs"       : dependent boundary -> independent boundary.
                            If absent, pairs are searched for by name:
                            *periodic_xm* (indep) / *periodic_xp* (dep) and
                            *periodic_ym* (indep) / *periodic_yp* (dep).
                            The .msh file must contain the gmsh periodicity info.
   - "ur_map"             : region name -> relative permeability (1)
   - "scale"              : characteristic length (min(wl_vec)/(2 pi))
   - "pml_alpha_x"        : PML attenuation in x, number or [re,im] (0)
   - "pml_alpha_y"        : PML attenuation in y, number or [re,im] (pml_alpha_x)
   - "refine_regions"     : region name -> number of directional refinement
                            steps towards that region (any dimension, e.g. a
                            point at a singular corner) ({}).
                            Refinement may break periodicity.
   - "singular_regions"   : list of region names (any dimension). Elements
                            touching them (through a vertex) get a reduced
                            polynomial order ([])
   - "singular_porder"    : HCurl order near singular regions; H1 order is
                            singular_porder+1 (1)
   - "curved_els"         : use exact representation of curved regions, read
                            from <mesh>_arcdata.csv, <mesh>_cyldata.csv,
                            <mesh>_spheredata.csv and <mesh>_torusdata.csv (false)
   - "target_neff"        : effective index used as target, number or [re,im]
                            (max real part of the refractive indices)
   - "sorting"            : eigenvalue sorting rule ("TargetRealPart")
   - "krylov_dim"         : dimension of the Krylov subspace (-1: solver default)
   - "use_slepc"          : whether to use SLEPc (false)
   - "eigen_verbose"      : verbosity of the eigensolver (false)
   - "filter_bnd_eqs"     : remove dirichlet eqs from the system (true)
   - "optimize_bandwidth" : renumber equations (true)
   - "print_gmesh"        : export geometric mesh (false)
   - "export_vtk"         : export modes in .vtk files (false)
   - "vtk_res"            : resolution of the .vtk files (0)
   - "n_threads"          : number of threads (PZ_NUM_THREADS, or all cores)

   Output:
   - <prefix>_neff.csv        : wl, mode index, re(neff), im(neff) for each mode
   - <prefix>_eigenvalues.csv : output of Wgma2D::WriteToCsv (appended)
   - <prefix>_field_wl<i>     : .vtk files (if export_vtk)
***/

//wgma includes
#include "wganalysis.hpp"
#include "cmeshtools.hpp"
#include "gmeshtools.hpp"
#include "bctypes.hpp"
#include "util.hpp"
#include <json_util.hpp>
#include <rapidcsv.h>
//pz includes
#include <pzcmesh.h>
#include <pzgmesh.h>
#include <pzlog.h>
#include <SPZPeriodicData.h>
#include <pzintel.h>
#include <pzmultiphysicselement.h>
#include <pzbuildmultiphysicsmesh.h>
#include <Electromagnetics/TPZWgma.h>
#include <TPZEigenSort.h>
#include <TPZVTKGenerator.h>
#include <TPZSimpleTimer.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <thread>

//! refractive index as a function of the wavelength
using n_func = std::function<CSTATE(STATE)>;

//! simulation data read from the .json file
struct SimData{
  std::string meshfile;
  std::string prefix;
  TPZVec<STATE> wl_vec;
  std::map<std::string, n_func> ref_index_map;
  std::map<std::string, CSTATE> ur_map;
  std::map<std::string, wgma::bc::type> bcs;
  //! dependent -> independent boundary (empty: search by name)
  std::map<std::string, std::string> periodic_bcs;
  REAL scale{-1};
  CSTATE pml_alpha_x{0};
  CSTATE pml_alpha_y{0};
  bool curved_els{false};
  std::map<std::string, int> refine_regions;
  std::vector<std::string> singular_regions;
  int singular_porder{1};
  bool has_target{false};
  CSTATE target_neff{0};
  std::string sorting{"TargetRealPart"};
  int porder{-1};
  int n_eigen{-1};
  int krylov_dim{-1};
  bool use_slepc{false};
  bool eigen_verbose{false};
  bool filter_bnd_eqs{true};
  bool optimize_bandwidth{true};
  bool print_gmesh{false};
  bool export_vtk{false};
  int vtk_res{0};
  int n_threads{1};
};

//! Reads sim data from file
SimData ReadSimData(const std::string &dataname);

/*********************************************
 * reusable helpers (candidates for the lib) *
 *********************************************/
//! Reads a complex value stored as number or [re, im]
CSTATE ReadComplexValue(const nlohmann::json &obj, const std::string &key);
//! Linear interpolation of refractive index stored in csv file (wl n k)
CSTATE ComputeFromCSV(const std::string &name, STATE wl);
//! Reads .msh file and, if present, periodicity info as a map of periodic elements
TPZAutoPointer<TPZGeoMesh>
ReadMeshWithPeriodicity(const std::string &meshfile, const REAL scale,
                        TPZVec<std::map<std::string, int>> &gmshmats,
                        TPZVec<TPZAutoPointer<std::map<int64_t,int64_t>>> &periodic_els);
//! Replace elements for curved elements using <mesh>_{arc,cyl,sphere,torus}data.csv
void ReplaceForCurvedEls(const std::string &meshfile,
                         TPZAutoPointer<TPZGeoMesh> &gmesh,
                         const REAL scale);
//! Directional refinement towards the given regions (name -> number of steps)
void RefineRegions(TPZAutoPointer<TPZGeoMesh> &gmesh,
                   const TPZVec<std::map<std::string, int>> &gmshmats,
                   const std::map<std::string, int> &refine_regions);
//! Material identifiers (of any dimension) of the given region names
std::set<int> FindMatIds(const TPZVec<std::map<std::string, int>> &gmshmats,
                         const std::vector<std::string> &names);
//! Lowers the order of the elements touching (through a vertex) regions in singids
void LowerOrderNearRegions(TPZVec<TPZAutoPointer<TPZCompMesh>> &meshvec,
                           const std::set<int> &singids,
                           const int ordhcurl);
//! Finds a region of dimension dim whose name matches pattern (and is not in found_bcs)
std::string CheckForBoundary(const TPZVec<std::map<std::string, int>> &gmshmats,
                             const int dim,
                             const std::string &pattern,
                             const TPZVec<std::string> &found_bcs);
//! Finds a pair of periodic boundaries named *periodic_<pt1>* (indep) and *periodic_<pt2>* (dep)
void FindPeriodicBoundaries(const TPZVec<std::map<std::string, int>> &gmshmats,
                            const int dim,
                            const std::string &pt1,
                            const std::string &pt2,
                            std::string &s_dep,
                            std::string &s_indep);
//! Sets bc types for boundaries: given bcs, plus periodic pairs (given or found by name)
std::map<std::string, wgma::bc::type>
SetupBoundaries(const TPZVec<std::map<std::string, int>> &gmshmats,
                const std::map<std::string, wgma::bc::type> &bcs,
                const std::map<std::string, std::string> &periodic_bcs,
                const bool verbose);

int main(int argc, char *argv[]) {
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG();
#endif
  if(argc < 2){
    PZError<<"Unexpected number of parameters. USAGE: ./modal_2d param_file"<<std::endl;
    return -1;
  }

  const std::string dataname = argv[1];
  SimData simdata = ReadSimData(dataname);
  //just to make sure we will output results
  wgma::util::CreatePath(wgma::util::ExtractPath(simdata.prefix));

  TPZSimpleTimer total("Total");

  /*************
   * geometry  *
   ************/
  TPZVec<std::map<std::string, int>> gmshmats;
  TPZVec<TPZAutoPointer<std::map<int64_t,int64_t>>> periodic_els;
  auto gmesh = ReadMeshWithPeriodicity(simdata.meshfile, simdata.scale,
                                       gmshmats, periodic_els);
  if(simdata.curved_els){
    ReplaceForCurvedEls(simdata.meshfile, gmesh, simdata.scale);
  }
  if(simdata.refine_regions.size()){
    if(periodic_els.size()){
      std::cout<<"WARNING: directional refinement may break periodicity"<<std::endl;
    }
    RefineRegions(gmesh, gmshmats, simdata.refine_regions);
  }
  const auto singular_ids = FindMatIds(gmshmats, simdata.singular_regions);
  if(simdata.print_gmesh){
    wgma::gmeshtools::PrintGeoMesh(gmesh, simdata.prefix + "_gmesh");
  }

  /**************
   * boundaries *
   **************/
  const auto modal_bcs = SetupBoundaries(gmshmats, simdata.bcs,
                                         simdata.periodic_bcs, true);
  bool has_periodic{false};
  for(const auto &[name, type] : modal_bcs){
    if(type == wgma::bc::type::PERIODIC){has_periodic = true;}
  }
  if(has_periodic && periodic_els.size() == 0){
    PZError<<"Periodic boundaries were set but mesh "<<simdata.meshfile
           <<" has no periodicity info"<<std::endl;
    DebugStop();
  }
  if(modal_bcs.size() == 0){
    std::cout<<"WARNING: no boundary conditions were set"<<std::endl;
  }

  //output file for effective indices
  const std::string neff_file = simdata.prefix + "_neff.csv";
  std::ofstream neff_out(neff_file);
  neff_out << "wl,mode,neff_re,neff_im\n";
  neff_out << std::setprecision(std::numeric_limits<STATE>::max_digits10);

  const auto nwl = simdata.wl_vec.size();
  for(int iwl = 0; iwl < nwl; iwl++){
    const STATE lambda = simdata.wl_vec[iwl];
    std::cout<<"\n=== wavelength "<<lambda
             <<" ("<<iwl+1<<"/"<<nwl<<") ==="<<std::endl;
    //cmeshes from previous wavelength are gone
    gmesh->ResetReference();

    /*************
     * materials *
     ************/
    std::map<std::string, std::pair<CSTATE, CSTATE>> modal_mats;
    STATE max_n{0};
    for(const auto &[name, nf] : simdata.ref_index_map){
      //only regions present in the mesh
      if(gmshmats[2].count(name) == 0){continue;}
      const CSTATE n = nf(lambda);
      const CSTATE ur = simdata.ur_map.count(name) ? simdata.ur_map.at(name) : CSTATE(1);
      modal_mats[name] = std::make_pair(n*n, ur);
      max_n = std::max(max_n, std::real(n));
    }

    wgma::cmeshtools::PhysicalData modal_data;
    constexpr int modal_dim{2};
    wgma::cmeshtools::SetupGmshMaterialData(gmshmats, modal_mats, modal_bcs,
                                            {simdata.pml_alpha_x, simdata.pml_alpha_y},
                                            modal_data, modal_dim);

    auto modal_cmesh = has_periodic ?
      wgma::wganalysis::CMeshWgma2DPeriodic(gmesh, simdata.porder, modal_data,
                                            periodic_els, lambda, simdata.scale,
                                            simdata.eigen_verbose) :
      wgma::wganalysis::CMeshWgma2D(gmesh, simdata.porder, modal_data,
                                    lambda, simdata.scale, simdata.eigen_verbose);
    if(singular_ids.size()){
      LowerOrderNearRegions(modal_cmesh, singular_ids, simdata.singular_porder);
    }

    /************
     * analysis *
     ************/
    wgma::wganalysis::Wgma2D analysis(modal_cmesh, simdata.n_threads,
                                      simdata.optimize_bandwidth,
                                      simdata.filter_bnd_eqs);

    //eigenvalues are -(kz * scale)^2
    const STATE k0s = (2*M_PI/lambda)*simdata.scale;
    const CSTATE target = simdata.has_target ?
      -(k0s*simdata.target_neff)*(k0s*simdata.target_neff) :
      CSTATE(-1.00001*(k0s*max_n)*(k0s*max_n));
    std::cout<<"target: "<<target<<std::endl;

    const auto sorting = TPZEigenSortFromString(simdata.sorting);
    bool use_slepc = simdata.use_slepc;
    auto solver = wgma::wganalysis::SetupSolver(target, simdata.n_eigen, sorting,
                                                use_slepc, simdata.krylov_dim,
                                                simdata.eigen_verbose);
    analysis.SetSolver(solver);
    analysis.Assemble();

    const bool compute_vectors = simdata.export_vtk;
    constexpr bool verbose{false};
    analysis.Solve(compute_vectors, verbose);

    /***********
     * results *
     ***********/
    const auto ev = analysis.GetEigenvalues();
    for(int isol = 0; isol < ev.size(); isol++){
      const CSTATE neff = std::sqrt(-1.0*ev[isol])/k0s;
      std::cout<<"\tneff["<<isol<<"] = "<<neff<<std::endl;
      neff_out<<lambda<<","<<isol<<","<<neff.real()<<","<<neff.imag()<<"\n";
    }
    neff_out.flush();
    analysis.WriteToCsv(simdata.prefix + "_eigenvalues.csv", lambda);

    if(simdata.export_vtk){
      TPZSimpleTimer tpostprocess("Post processing");
      analysis.LoadAllSolutions();
      const std::string plotfile =
        simdata.prefix + "_field_wl" + std::to_string(iwl);
      TPZVec<std::string> fvars = {"Ez_real", "Ez_abs", "Et_real", "Et_abs"};
      auto vtk = TPZVTKGenerator(modal_cmesh[0], fvars, plotfile, simdata.vtk_res);
      for(int isol = 0; isol < ev.size(); isol++){
        analysis.LoadSolution(isol);
        vtk.Do();
      }
    }
  }
  std::cout<<"\neffective indices written to "<<neff_file<<std::endl;
  return 0;
}

SimData ReadSimData(const std::string &dataname){
  using json = nlohmann::json;

  std::ifstream f(dataname);
  if(!f.good()){
    PZError<<__PRETTY_FUNCTION__<<"\nCould not open file "<<dataname<<std::endl;
    DebugStop();
  }
  json data = json::parse(f);
  SimData sd;

  sd.meshfile = data.at("meshfile");
  sd.prefix = data.at("prefix");
  sd.porder = data.at("porder");
  sd.n_eigen = data.at("n_eigen");

  //wavelengths
  if(data.contains("wl_vec")){
    for(auto wl : data["wl_vec"].get<std::vector<STATE>>()){sd.wl_vec.push_back(wl);}
  }else{
    sd.wl_vec.push_back(data.at("wavelength").get<STATE>());
  }
  if(sd.wl_vec.size() == 0){
    PZError<<__PRETTY_FUNCTION__<<"\nNo wavelengths were given"<<std::endl;
    DebugStop();
  }

  //refractive indices
  const auto &mat_map = data.at("ref_index_map");
  for(const auto &[key, val] : mat_map.items()){
    if(val.is_string()){
      const std::string csvname = val.get<std::string>();
      std::ifstream fcsv(csvname);
      if(!fcsv.good()){
        PZError<<__PRETTY_FUNCTION__<<"\nInvalid file for material "<<key
               <<"\nfile not found: "<<csvname<<std::endl;
        DebugStop();
      }
      sd.ref_index_map[key] = [csvname](STATE wl){return ComputeFromCSV(csvname, wl);};
    }else{
      const CSTATE myval = ReadComplexValue(mat_map, key);
      sd.ref_index_map[key] = [myval](STATE){return myval;};
    }
  }
  //relative permeabilities
  if(data.contains("ur_map")){
    const auto &ur_map = data["ur_map"];
    for(const auto &[key, val] : ur_map.items()){
      sd.ur_map[key] = ReadComplexValue(ur_map, key);
    }
  }

  //boundary conditions
  const auto bcs = data.value("bcs", std::map<std::string, std::string>{});
  for(const auto &[name, type] : bcs){
    if(type == "PEC"){sd.bcs[name] = wgma::bc::type::PEC;}
    else if(type == "PMC"){sd.bcs[name] = wgma::bc::type::PMC;}
    else{
      PZError<<__PRETTY_FUNCTION__<<"\nInvalid bc type "<<type
             <<" for boundary "<<name<<" (expected PEC or PMC)"<<std::endl;
      DebugStop();
    }
  }
  sd.periodic_bcs = data.value("periodic_bcs", std::map<std::string, std::string>{});

  //geometric scale
  const STATE min_wl = *std::min_element(sd.wl_vec.begin(), sd.wl_vec.end());
  sd.scale = data.value("scale", (REAL)(min_wl/(2*M_PI)));

  //pml
  if(data.contains("pml_alpha_x")){sd.pml_alpha_x = ReadComplexValue(data, "pml_alpha_x");}
  sd.pml_alpha_y = data.contains("pml_alpha_y") ?
    ReadComplexValue(data, "pml_alpha_y") : sd.pml_alpha_x;

  //eigensolver
  if(data.contains("target_neff")){
    sd.has_target = true;
    sd.target_neff = ReadComplexValue(data, "target_neff");
  }
  sd.sorting = data.value("sorting", std::string("TargetRealPart"));
  sd.krylov_dim = data.value("krylov_dim", -1);
  sd.use_slepc = data.value("use_slepc", false);
  sd.eigen_verbose = data.value("eigen_verbose", false);

  //fem/output options
  sd.curved_els = data.value("curved_els", false);
  sd.refine_regions = data.value("refine_regions", std::map<std::string, int>{});
  sd.singular_regions = data.value("singular_regions", std::vector<std::string>{});
  sd.singular_porder = data.value("singular_porder", 1);
  if(sd.singular_porder < 1){
    PZError<<__PRETTY_FUNCTION__<<"\nsingular_porder must be at least 1"<<std::endl;
    DebugStop();
  }
  sd.filter_bnd_eqs = data.value("filter_bnd_eqs", true);
  sd.optimize_bandwidth = data.value("optimize_bandwidth", true);
  sd.print_gmesh = data.value("print_gmesh", false);
  sd.export_vtk = data.value("export_vtk", false);
  sd.vtk_res = data.value("vtk_res", 0);

  //threads: json > PZ_NUM_THREADS > all available
  int default_threads = (int)std::thread::hardware_concurrency();
  if(const char *s = std::getenv("PZ_NUM_THREADS")){
    default_threads = std::max(1, std::atoi(s));
  }
  sd.n_threads = data.value("n_threads", default_threads);

  //test that refractive indices can be computed in the whole range
  const STATE max_wl = *std::max_element(sd.wl_vec.begin(), sd.wl_vec.end());
  for(const auto &[name, nf] : sd.ref_index_map){
    for(const auto wl : {min_wl, max_wl}){
      try{nf(wl);}
      catch(...){
        PZError<<__PRETTY_FUNCTION__<<"\nCannot compute ref index of material "
               <<name<<" at wavelength "<<wl<<std::endl;
        DebugStop();
      }
    }
  }
  return sd;
}

/*********************************************
 * reusable helpers (candidates for the lib) *
 *********************************************/

CSTATE ReadComplexValue(const nlohmann::json &obj, const std::string &key){
  const auto &val = obj.at(key);
  if(val.is_array()){
    if(val.size() < 1 || val.size() > 2){
      PZError<<__PRETTY_FUNCTION__<<"\nInvalid data for key "<<key<<std::endl;
      DebugStop();
    }
    return val.size() == 2 ? CSTATE(val[0].get<STATE>(), val[1].get<STATE>())
                           : CSTATE(val[0].get<STATE>(), 0);
  }
  return CSTATE(val.get<STATE>(), 0);
}

CSTATE ComputeFromCSV(const std::string &name, STATE wl){
  //file has already been tested
  rapidcsv::Document doc(name, rapidcsv::LabelParams(-1, -1),
                         rapidcsv::SeparatorParams(' '));
  auto wlvec = doc.GetColumn<STATE>(0);
  auto nvec = doc.GetColumn<STATE>(1);
  auto kvec = doc.GetColumn<STATE>(2);
  const auto nwl = wlvec.size();
  auto wlpos = std::lower_bound(wlvec.begin(), wlvec.end(), wl) - wlvec.begin();
  if(wlpos == 0 || wlpos == nwl){
    if(wlpos == nwl) wlpos--;
    if(std::abs(wlvec[wlpos]-wl) < 1e-3){
      return CSTATE(nvec[wlpos], -kvec[wlpos]);
    }
    PZError<<__PRETTY_FUNCTION__<<"\nInvalid range for wl "<<wl
           <<" in file "<<name<<std::endl;
    DebugStop();
  }
  const auto wl1 = wlvec[wlpos-1];
  const CSTATE n1{nvec[wlpos-1], -kvec[wlpos-1]};
  const auto wl2 = wlvec[wlpos];
  const CSTATE n2{nvec[wlpos], -kvec[wlpos]};
  return n1 + (wl-wl1)*(n2-n1)/(wl2-wl1);
}

TPZAutoPointer<TPZGeoMesh>
ReadMeshWithPeriodicity(const std::string &meshfile, const REAL scale,
                        TPZVec<std::map<std::string, int>> &gmshmats,
                        TPZVec<TPZAutoPointer<std::map<int64_t,int64_t>>> &periodic_els)
{
  TPZSimpleTimer timer("ReadMesh");
  constexpr bool verbosity_lvl{false};
  TPZAutoPointer<SPZPeriodicData> periodic_data{nullptr};
  auto gmesh = wgma::gmeshtools::ReadPeriodicGmshMesh(meshfile, scale,
                                                      gmshmats, periodic_data,
                                                      verbosity_lvl);
  periodic_els.Resize(0);
  if(periodic_data){
    TPZVec<std::pair<int,int>> desired_mats;
    const auto np = periodic_data->dep_mat_ids.size();
    for(auto i = 0; i < np; i++){
      desired_mats.push_back({periodic_data->dep_mat_ids[i],
                              periodic_data->indep_mat_ids[i]});
    }
    wgma::gmeshtools::GetPeriodicElements(gmesh.operator->(), desired_mats,
                                          periodic_data, periodic_els);
  }
  return gmesh;
}

void ReplaceForCurvedEls(const std::string &meshfile,
                         TPZAutoPointer<TPZGeoMesh> &gmesh,
                         const REAL scale)
{
  TPZSimpleTimer timer("Replacing curved els");
  //useful lambda for reading csv file
  auto getNextLineAndSplitIntoTokens =
    [](std::istream &str) -> std::vector<std::string> {
    std::vector<std::string> result;
    std::string line;
    std::getline(str, line);
    std::stringstream lineStream(line);
    std::string cell;
    while (std::getline(lineStream, cell, ',')) {
      result.push_back(cell);
    }
    // This checks for a trailing comma with no data after it.
    if (!lineStream && cell.empty()) {
      result.push_back("");
    }
    return result;
  };

  //reads all lines with exactly ncols columns (after the header)
  auto ReadRows = [&](const std::string &file, const size_t ncols){
    std::vector<std::vector<std::string>> rows;
    std::ifstream read(file);
    if (!read) {
      std::cout << "Couldn't find the file " << file << std::endl;
      return rows;
    }
    auto line = getNextLineAndSplitIntoTokens(read); // header
    line = getNextLineAndSplitIntoTokens(read);
    while (line.size() == ncols) {
      rows.push_back(line);
      line = getNextLineAndSplitIntoTokens(read);
    }
    return rows;
  };

  //let us remove the .msh extension
  const std::string file_prefix = meshfile.substr(0, meshfile.length() - 4);
  const auto factor = 1./scale;

  TPZVec<wgma::gmeshtools::ArcData> arcs;
  // xc, yc, zc, r, matid
  for(const auto &l : ReadRows(file_prefix + "_arcdata.csv", 5)){
    wgma::gmeshtools::ArcData arc;
    arc.m_xc = std::stod(l[0]) * factor;
    arc.m_yc = std::stod(l[1]) * factor;
    arc.m_zc = std::stod(l[2]) * factor;
    arc.m_radius = std::stod(l[3]) * factor;
    arc.m_matid = std::stoi(l[4]);
    arcs.push_back(arc);
  }

  TPZVec<wgma::gmeshtools::CylinderData> cyls;
  // xc, yc, zc, xaxis, yaxis, zaxis, r, matid
  for(const auto &l : ReadRows(file_prefix + "_cyldata.csv", 8)){
    wgma::gmeshtools::CylinderData cyl;
    cyl.m_xc = std::stod(l[0]) * factor;
    cyl.m_yc = std::stod(l[1]) * factor;
    cyl.m_zc = std::stod(l[2]) * factor;
    cyl.m_xaxis = std::stod(l[3]) * factor;
    cyl.m_yaxis = std::stod(l[4]) * factor;
    cyl.m_zaxis = std::stod(l[5]) * factor;
    cyl.m_radius = std::stod(l[6]) * factor;
    cyl.m_matid = std::stoi(l[7]);
    cyls.push_back(cyl);
  }

  TPZVec<wgma::gmeshtools::SphereData> spheres;
  // xc, yc, zc, r, matid
  for(const auto &l : ReadRows(file_prefix + "_spheredata.csv", 5)){
    wgma::gmeshtools::SphereData sphere;
    sphere.m_xc = std::stod(l[0]) * factor;
    sphere.m_yc = std::stod(l[1]) * factor;
    sphere.m_zc = std::stod(l[2]) * factor;
    sphere.m_radius = std::stod(l[3]) * factor;
    sphere.m_matid = std::stoi(l[4]);
    spheres.push_back(sphere);
  }

  TPZVec<wgma::gmeshtools::TorusData> toruses;
  // xc, yc, zc, r_small, r_large, matid
  for(const auto &l : ReadRows(file_prefix + "_torusdata.csv", 6)){
    wgma::gmeshtools::TorusData torus;
    torus.m_xc = std::stod(l[0]) * factor;
    torus.m_yc = std::stod(l[1]) * factor;
    torus.m_zc = std::stod(l[2]) * factor;
    torus.m_r_small = std::stod(l[3]) * factor;
    torus.m_r_large = std::stod(l[4]) * factor;
    torus.m_matid = std::stoi(l[5]);
    toruses.push_back(torus);
  }

  wgma::gmeshtools::SetExactArcRepresentation(gmesh, arcs, false);
  wgma::gmeshtools::SetExactCylinderRepresentation(gmesh, cyls, false);
  wgma::gmeshtools::SetExactSphereRepresentation(gmesh, spheres, false);
  wgma::gmeshtools::SetExactTorusRepresentation(gmesh, toruses, false);
  wgma::gmeshtools::ReplaceNeighsWithBlend(*gmesh);
}

void RefineRegions(TPZAutoPointer<TPZGeoMesh> &gmesh,
                   const TPZVec<std::map<std::string, int>> &gmshmats,
                   const std::map<std::string, int> &refine_regions)
{
  TPZSimpleTimer timer("Directional refinement");
  for(const auto &[name, nref] : refine_regions){
    const auto ids = FindMatIds(gmshmats, {name});
    if(nref > 0){
      std::cout<<"Refining around "<<name<<" "<<nref<<" times"<<std::endl;
      wgma::gmeshtools::DirectionalRefinement(gmesh, ids, nref);
    }
  }
}

std::set<int> FindMatIds(const TPZVec<std::map<std::string, int>> &gmshmats,
                         const std::vector<std::string> &names)
{
  std::set<int> ids;
  for(const auto &name : names){
    bool found{false};
    for(int idim = 0; idim < gmshmats.size() && !found; idim++){
      const auto it = gmshmats[idim].find(name);
      if(it != gmshmats[idim].end()){
        ids.insert(it->second);
        found = true;
      }
    }
    if(!found){
      PZError<<"Region "<<name<<" not found in mesh"<<std::endl;
      DebugStop();
    }
  }
  return ids;
}

void LowerOrderNearRegions(TPZVec<TPZAutoPointer<TPZCompMesh>> &meshvec,
                           const std::set<int> &singids,
                           const int ordhcurl)
{
  /*
    De Rham compatibility requires h1 order = hcurl order + 1.
    Minimum hcurl order is 1.
  */
  const int ordh1 = ordhcurl + 1;
  constexpr int h1index = TPZWgma::H1Index();
  constexpr int hcurlindex = TPZWgma::HCurlIndex();

  auto mfmesh = meshvec[0];
  TPZVec<TPZCompMesh*> atomicmeshes(2, nullptr);
  atomicmeshes[h1index] = meshvec[1 + h1index].operator->();
  atomicmeshes[hcurlindex] = meshvec[1 + hcurlindex].operator->();

  int64_t count{0};
  for(auto cel : mfmesh->ElementVec()){
    if(!cel){continue;}
    auto gel = cel->Reference();
    if(!gel){continue;}
    //is there a singular region touching one of the vertices?
    bool near_sing{false};
    for(int in = 0; in < gel->NCornerNodes() && !near_sing; in++){
      TPZGeoElSide gels(gel, in);
      TPZGeoElSide neigh(gels.Neighbour());
      while(gels != neigh && !near_sing){
        if(neigh.Element() && singids.count(neigh.Element()->MaterialId())){
          near_sing = true;
        }
        neigh = neigh.Neighbour();
      }
    }
    if(!near_sing){continue;}
    auto celmf = dynamic_cast<TPZMultiphysicsElement*>(cel);
    if(!celmf){continue;}
    auto intelh1 = dynamic_cast<TPZInterpolatedElement*>(celmf->Element(h1index));
    auto intelhcurl = dynamic_cast<TPZInterpolatedElement*>(celmf->Element(hcurlindex));
    if(intelh1){intelh1->PRefine(ordh1);}
    if(intelhcurl){intelhcurl->PRefine(ordhcurl);}
    count++;
  }
  std::cout<<"Lowered order of "<<count<<" elements near singular regions"<<std::endl;

  for(auto mesh : atomicmeshes){
    mesh->ExpandSolution();
  }
  TPZBuildMultiphysicsMesh::AddConnects(atomicmeshes, mfmesh.operator->());
  TPZBuildMultiphysicsMesh::TransferFromMeshes(atomicmeshes, mfmesh.operator->());
  mfmesh->ExpandSolution();
}

std::string CheckForBoundary(const TPZVec<std::map<std::string, int>> &gmshmats,
                             const int dim,
                             const std::string &pattern,
                             const TPZVec<std::string> &found_bcs){
  const auto rx = std::regex{pattern, std::regex_constants::icase};
  for(const auto &[name, id] : gmshmats[dim]){
    if(std::find(found_bcs.begin(), found_bcs.end(), name) == found_bcs.end()){
      if(std::regex_search(name, rx)){return name;}
    }
  }
  return "";
}

void FindPeriodicBoundaries(const TPZVec<std::map<std::string, int>> &gmshmats,
                            const int dim,
                            const std::string &pt1,
                            const std::string &pt2,
                            std::string &s_dep,
                            std::string &s_indep){
  const TPZVec<std::string> found_bcs = {};
  const std::string pattern_1 = "periodic_" + pt1;
  const auto indepname = CheckForBoundary(gmshmats, dim, pattern_1, found_bcs);
  if(indepname.size() == 0){return;}
  const std::string pattern_2 = "periodic_" + pt2;
  const auto depname = CheckForBoundary(gmshmats, dim, pattern_2, found_bcs);
  if(depname.size() == 0){
    PZError<<"ERROR:\nFound periodic boundary "<<indepname
           <<" but did not find corresponding "<<pattern_2
           <<"\nAborting.."<<std::endl;
    DebugStop();
  }
  s_dep = depname;
  s_indep = indepname;
}

std::map<std::string, wgma::bc::type>
SetupBoundaries(const TPZVec<std::map<std::string, int>> &gmshmats,
                const std::map<std::string, wgma::bc::type> &bcs,
                const std::map<std::string, std::string> &periodic_bcs,
                const bool verbose)
{
  constexpr int bcdim{1};
  std::map<std::string, wgma::bc::type> modal_bcs;

  auto CheckExists = [&gmshmats](const std::string &name){
    if(gmshmats[bcdim].count(name) == 0){
      PZError<<"Boundary "<<name<<" not found in mesh"<<std::endl;
      DebugStop();
    }
  };
  auto AddPeriodic = [&](const std::string &dep, const std::string &indep){
    CheckExists(dep);
    CheckExists(indep);
    modal_bcs[dep] = wgma::bc::type::PERIODIC;
    modal_bcs[indep] = wgma::bc::type::PERIODIC;
    if(verbose){
      std::cout<<"periodic bcs: "<<dep<<" (dep) and "<<indep<<" (indep)"<<std::endl;
    }
  };

  if(periodic_bcs.size()){
    for(const auto &[dep, indep] : periodic_bcs){AddPeriodic(dep, indep);}
  }else{
    for(const auto &[pt1, pt2] : {std::pair{"xm","xp"}, std::pair{"ym","yp"}}){
      std::string dep, indep;
      FindPeriodicBoundaries(gmshmats, bcdim, pt1, pt2, dep, indep);
      if(dep.size()){AddPeriodic(dep, indep);}
    }
  }

  for(const auto &[name, type] : bcs){
    CheckExists(name);
    if(modal_bcs.count(name)){
      PZError<<"Boundary "<<name<<" is both periodic and given in \"bcs\""<<std::endl;
      DebugStop();
    }
    modal_bcs[name] = type;
  }
  return modal_bcs;
}