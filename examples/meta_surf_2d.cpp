/**
   meta_surf_2d.cpp

   Scattering analysis of a unit cell of a metasurface (periodic in x and y),
   illuminated through a waveguide port boundary condition (WPBC) at the
   input port ("port_in") and, optionally, truncated by a WPBC at the
   output port ("port_out"). The modes at each port are either plane waves
   (homogeneous ports) or computed by a modal analysis.

   USAGE: ./meta_surf_2d param_file.json

   Required keys:
   - "meshfile"       : .msh file (gmsh) with periodicity information
   - "prefix"         : prefix for all output files
   - "scale"          : characteristic length (geometric scaling)
   - "porder"         : polynomial order
   - "mats_3d"        : volume regions
   - "mats_port_in"   : regions of the input port (<mat>_port_in or <mat>_port)
   - "source_coeffs"  : list of [mode index, coefficient] of the source
   - "max_k_in", "max_k_out" : number of modes is 2*(2k+1)^2 at each port
   - "wl_vec" + "ref_index_map" (number, [re, im] or csv file per region)
     or, legacy format, "test_str": [[wl, {region: [n, k]}], ...]

   Optional keys (default value):
   - "mats_port_out"         : regions of the output port ([])
   - "modal_port_in/out"     : modal analysis instead of plane waves (false)
   - "periodic_bcs_3d", "periodic_bcs_port_in", "periodic_bcs_port_out":
                               dependent -> independent boundary ({}: search by name)
   - "pml_coeff"             : PML attenuation, number or [re, im] (0)
   - "refine_regions"        : region -> number of directional refinements ({})
   - "p_regions"             : region -> polynomial order ({})
   - "curved_els"            : read <mesh>_{arc,cyl,sphere,torus}data.csv (false)
   - "direct_solver"         : direct solver instead of GMRES (false)
   - "solver_tol"            : GMRES tolerance (5e-5)
   - "filter_bnd_eqs"        : remove dirichlet eqs (true)
   - "optimize_bandwidth"    : renumber eqs in modal analysis (true)
   - "print_gmesh"           : export geometric mesh (true)
   - "export_vtk_modes"      : export port modes (false)
   - "export_vtk_scatt"      : export scattered field (true)
   - "export_sol" + "export_mats": export solution at integration points (false)
   - "eigen_verbose"         : verbose eigensolver (false)
   - "vtk_res"               : vtk resolution (0)
   - "n_threads"             : number of threads (all cores)

   Output: <prefix>_reflection.csv (appended): wl, then s11, s21 for each
   source mode, then the residual of the solver.
***/

#include "wganalysis.hpp"
#include "planewaveanalysis.hpp"
#include "scattering.hpp"
#include "wpbc.hpp"
#include "gmeshtools.hpp"
#include "precond.hpp"
#include "post/waveguidecoupling.hpp"
#include "post/orthowgsol.hpp"
#include "post/exportsolution.hpp"
#include "post/solutionnorm.hpp"
#include "post/wgnorm.hpp"
#include "post/waveguideportbc.hpp"
#include "post/planewave.hpp"
#include "util.hpp"
#include <json_util.hpp>
#include <rapidcsv.h>

#include <SPZPeriodicData.h>
#include <TPZSimpleTimer.h>
#include <TPZVTKGenerator.h>
#include <TPZLinearEigenSolver.h>
#include <Electromagnetics/TPZWgma.h>
#include <pzbuildmultiphysicsmesh.h>
#include <TPZCompMeshTools.h>
#include <TPZParallelUtils.h>
#include <TPZMatrixWindow.h>
#include <TPZSpStructMatrix.h>
#include <TPZStructMatrixOMPorTBB.h>
#include <TPZYSMPMatrix.h>
#include <TPZNullMaterial.h>
#include <pzelementgroup.h>
#include <pzinterpolationspace.h>
#include <pzstepsolver.h>
#include <pzvec_extras.h>
#include <pzvec.h>
#include <pzfmatrix.h>
#include <tpzautopointer.h>
#include <pzlog.h>

#include <chrono>
#include <fstream>
#include <functional>
#include <numeric>
#include <optional>
#include <regex>
#include <sstream>
#include <thread>

using namespace std::complex_literals;

//! refractive index as a function of the wavelength
using n_func = std::function<CSTATE(STATE)>;
//! map of periodic elements (dependent -> independent), one per periodic pair
using PeriodicEls = TPZVec<TPZAutoPointer<std::map<int64_t,int64_t>>>;
//! (name, matid) of all regions, indexed by dimension
using GmshMats = TPZVec<std::map<std::string, int>>;

//! simulation data read from the .json file
using wgma::scattering::ModalData;
using wgma::scattering::WpbcData;
using wgma::scattering::SplitMaterialsNearWpbc;
using wgma::scattering::UpdatePhysicalDataSplittedMats;
using wgma::scattering::ComputeWpbcCoeffs;
using wgma::scattering::RestrictDofsAndSolve;

struct SimData{
  //!.msh mesh
  std::string meshfile;
  //!wavelength vector
  TPZVec<STATE> wl_vec;
  //!map of refractive indices (as functions of the wavelength)
  std::map<std::string,n_func> ref_index_map;
  //!current wavelength
  STATE lambda{4.0};
  //!refractive indices at the current wavelength
  std::map<std::string,CSTATE> refractive_indices;
  //!geometric scaling (floating point precision)
  REAL scale{1};
  //!materials used in the 3D analysis
  TPZVec<std::string> mats_3d;
  //!custom periodic boundaries (dep -> indep) of the 3D domain
  std::map<std::string,std::string> custom_periodic_bcs_3d;
  //!whether to perform modal analysis on inlet port (instead of plane wave)
  bool modal_port_in{false};
  //!materials used in the ingoing waveguide port
  TPZVec<std::string> mats_port_in;
  //!custom periodic boundaries (dep -> indep) of the inlet port
  std::map<std::string,std::string> custom_periodic_bcs_port_in;
  //!whether to perform modal analysis on outlet port (instead of plane wave)
  bool modal_port_out{false};
  //!materials used in the outgoing waveguide port
  TPZVec<std::string> mats_port_out;
  //!custom periodic boundaries (dep -> indep) of the outlet port
  std::map<std::string,std::string> custom_periodic_bcs_port_out;
  //!coefficient of PML attenuation
  CSTATE pml_coeff{0};
  //!map of domain regions and number of directional refinement steps
  std::map<std::string,int> refine_regions;
  //!map of domain regions and p order
  std::map<std::string,int> p_regions;
  //!whether to export solution at integration points of given regions
  bool export_sol{false};
  //!materials in which solution is to be exported (empty for all vol regions)
  TPZVec<std::string> export_mats;
  //!whether curved regions are described in csv files
  bool curved_els{false};
  //!polynomial order
  int porder{-1};
  //! maximum integer used on in port (nmodes = 2*(2*k+1)(2*k+1))
  int max_k_in{0};
  //! maximum integer used on out port (nmodes = 2*(2*k+1)(2*k+1))
  int max_k_out{0};
  //! whether to use direct solver
  bool direct_solver{false};
  //! tolerance for the iterative solver
  REAL solver_tol{5e-5};
  //!pairs of mode index/coefficient to be used as source
  std::vector<std::pair<int,double>> source_coeffs;
  //!whether to filter dirichlet eqs
  bool filter_bnd_eqs{true};
  //!renumber equations (for modal analysis, scattering is always false)
  bool optimize_bandwidth{true};
  //!output geometric mesh in .txt and .vtk files
  bool print_gmesh{true};
  //!post process modal fields
  bool export_vtk_modes{false};
  //!post process scatt fields
  bool export_vtk_scatt{true};
  //!whether eigensolver is verbose
  bool eigen_verbose{false};
  //!vtk resolution
  int vtk_res{0};
  //!number of threads
  int n_threads{(int)std::thread::hardware_concurrency()};
  //!prefix for both meshes and output files
  std::string prefix{""};
};




/*******************************
 * application-specific methods *
 *******************************/

//! Reads sim data from file
SimData ReadSimData(const std::string &dataname);

//! Computes the modes of a port (plane waves or modal analysis)
TPZAutoPointer<ModalData>
ComputePortSolutions(TPZAutoPointer<TPZGeoMesh> gmesh,
                     const GmshMats &gmshmats,
                     const SimData &simdata,
                     const PeriodicEls &el_map,
                     const bool modal,
                     const TPZVec<std::string> &mats,
                     const int max_k,
                     const std::string &suffix);

//! Plane wave solutions for a rectangular homogeneous waveguide port
TPZAutoPointer<ModalData>
ComputePlaneWaveSolutions(TPZAutoPointer<TPZGeoMesh> gmesh,
                          const GmshMats &gmshmats,
                          const SimData& simdata,
                          const PeriodicEls &el_map,
                          const TPZVec<std::string> &mats,
                          const int max_k,
                          const std::string &suffix);

//! Modal analysis of a waveguide port
TPZAutoPointer<ModalData>
ComputeModalAnalysis(TPZAutoPointer<TPZGeoMesh> gmesh,
                     const GmshMats &gmshmats,
                     const SimData& simdata,
                     const PeriodicEls &el_map,
                     const TPZVec<std::string> &mats,
                     const int max_k,
                     const std::string &suffix);

//! Material data for the analysis of a port
wgma::cmeshtools::PhysicalData
FillDataForModalAnalysis(const GmshMats &gmshmats,
                         const SimData& simdata,
                         const TPZVec<std::string> &mats,
                         const std::string &suffix,
                         const bool planewave);

//! Creates the computational mesh of the 3D domain
TPZAutoPointer<TPZCompMesh>
CreateScattMesh(TPZAutoPointer<TPZGeoMesh> gmesh,
                const GmshMats &gmshmats,
                const std::map<int,int> &split_mats,
                std::set<int> &mats_near_wpbc,
                const SimData &simdata,
                const PeriodicEls &el_map);

//! Solves the scattering problem at the current wavelength. Returns the residual.
REAL SolveScattering(TPZAutoPointer<TPZGeoMesh> gmesh,
                     TPZAutoPointer<ModalData> &src_an,
                     TPZAutoPointer<ModalData> &match_an,
                     const GmshMats &gmshmats,
                     const std::map<int,int> &split_mats,
                     const PeriodicEls &periodic_els,
                     const SimData &simdata,
                     TPZFMatrix<CSTATE> &last_sol);

//! Appends s11, s21 (for each source mode) to <prefix>_reflection.csv
void ExportReflection(const SimData &simdata,
                      const TPZFMatrix<CSTATE> &sol,
                      const TPZVec<CSTATE> &src_coeffs,
                      const int64_t refl_pos, const int64_t trans_pos,
                      const REAL residual);

//! Exports the solution at the integration points of the given regions
void ExportSolutionAtPoints(TPZAutoPointer<TPZCompMesh> scatt_mesh,
                            const GmshMats &gmshmats,
                            const SimData &simdata);

/***************************************
 * candidates for the wgma library     *
 * (definitions at the end of the file) *
 ***************************************/
//! Sets periodic bcs: custom pairs (dep -> indep) or pairs found by name
TPZVec<std::string>
SetupPeriodicBcs(const GmshMats &gmshmats, const int bcdim,
                 const std::string &suffix,
                 const std::map<std::string,std::string> &custom_bcs,
                 std::map<std::string, wgma::bc::type> &bcs,
                 const bool verbose);

//! Increases the polynomial order of the given regions (and their neighbours)
bool PRefineRegions(TPZAutoPointer<TPZCompMesh> cmesh, const GmshMats &gmshmats,
                    const std::map<std::string,int> &p_regions);
//! Lowest order on the elements next to directionally refined regions
void LowerOrderNearRefinedRegions(TPZAutoPointer<TPZCompMesh> cmesh,
                                  const GmshMats &gmshmats,
                                  const std::map<std::string,int> &refine_regions);
//! Increases the integration order of blend elements
void IncreaseIntOrderBlendEls(TPZAutoPointer<TPZCompMesh> cmesh, const int incr);
//! Transforms back the modes after the change of variables of the modal analysis
void TransformModes(wgma::wganalysis::Wgma2D& an);
//! Exports (up to 20) modes in .vtk format
void PostProcessModes(wgma::wganalysis::Wgma2D &an, std::string filename,
                      const int vtkres, const int nthreads);

int main(int argc, char *argv[]) {

  wgma::wganalysis::using_tbb_mat=true;
  wgma::planewaveanalysis::using_tbb_mat=true;
  wgma::scattering::using_tbb_mat=true;
#ifdef PZ_LOG
  TPZLogger::InitializePZLOG();
#endif
  if(argc<2){
    PZError<<"Unexpected number of parameters. USAGE: ./meta_surf_2d param_file"<<std::endl;
    return -1;
  }

  auto total_timer_begin = std::chrono::high_resolution_clock::now();
  SimData simdata = ReadSimData(argv[1]);
  //just to make sure we will output results
  wgma::util::CreatePath(wgma::util::ExtractPath(simdata.prefix));

  TPZSimpleTimer total("Total");

  /*************
   * geometry  *
   ************/
  GmshMats gmshmats;
  PeriodicEls periodic_els;
  auto gmesh = wgma::gmeshtools::ReadMeshWithPeriodicity(simdata.meshfile, simdata.scale,
                                                         gmshmats, periodic_els);
  if(periodic_els.size() == 0){
    simdata.modal_port_in = true;
    simdata.modal_port_out = true;
    std::cout<<"Performing modal analysis on both ports since no periodic regions were found"<<std::endl;
  }
  if(simdata.curved_els){
    wgma::gmeshtools::ReplaceForCurvedEls(simdata.meshfile, gmesh, simdata.scale);
  }
  //this might break periodicity!
  wgma::gmeshtools::RefineRegions(gmesh, gmshmats, simdata.refine_regions);
  if(simdata.print_gmesh){
    wgma::gmeshtools::PrintGeoMesh(gmesh, simdata.prefix + "_gmesh");
  }

  /******************
   * wavelength loop *
   ******************/
  //filled in the first iteration, allows for a faster assembly
  std::map<int,int> split_mats;
  //solution from the previous wavelength (initial guess for GMRES)
  TPZFMatrix<CSTATE> last_sol;
  const int nwl_pts = simdata.wl_vec.size();
  std::cout<<"Running for "<<nwl_pts<<" wavelengths"<<std::endl;

  //whether there was an error in the last point
  bool last_pt_error{true};
  for(int iwl = 0; iwl < nwl_pts; iwl++){
    TPZSimpleTimer timer("Total",true);
    auto timer_begin = std::chrono::high_resolution_clock::now();
    simdata.lambda = simdata.wl_vec[iwl];
    simdata.refractive_indices = {};
    for(auto [name,func] : simdata.ref_index_map){
      simdata.refractive_indices[name] = func(simdata.lambda);
    }

    auto modal_an_in =
      ComputePortSolutions(gmesh, gmshmats, simdata, periodic_els,
                           simdata.modal_port_in, simdata.mats_port_in,
                           simdata.max_k_in, "_port_in");
    TPZAutoPointer<ModalData> modal_an_out{nullptr};
    if(simdata.mats_port_out.size()){
      modal_an_out =
        ComputePortSolutions(gmesh, gmshmats, simdata, periodic_els,
                             simdata.modal_port_out, simdata.mats_port_out,
                             simdata.max_k_out, "_port_out");
    }

    if(iwl == 0){
      //new materials for the elements next to the ports (new_mat -> old_mat)
      std::set<int> all_matids;
      for(auto &mats : gmshmats){
        for(auto &[name,id] : mats){all_matids.insert(id);}
      }
      for(auto [old_mat,new_mat] :
            SplitMaterialsNearWpbc(modal_an_in->cmesh_mf, all_matids)){
        split_mats[new_mat] = old_mat;
      }
      if(modal_an_out){
        for(auto [old_mat,new_mat] :
              SplitMaterialsNearWpbc(modal_an_out->cmesh_mf, all_matids)){
          split_mats[new_mat] = old_mat;
        }
      }
    }

    const auto res = SolveScattering(gmesh, modal_an_in, modal_an_out, gmshmats,
                                     split_mats, periodic_els, simdata, last_sol);
    auto timer_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::milli> duration = timer_end-timer_begin;
    std::cout<<"wavelength "<<simdata.lambda<<" took "<<duration.count()<<" ms"<<std::endl;

    if(res > simdata.solver_tol){
      //try again from a zero initial guess and,
      //if it is the second failure in a row, with the direct solver
      last_sol.Zero();
      std::cout<<"trying again for wavelength "<<simdata.lambda<<std::endl;
      if(last_pt_error){
        std::cout<<"\tdirect solver for wavelength "<<simdata.lambda<<std::endl;
        simdata.direct_solver = true;
      }
      last_pt_error = true;
      iwl--;
    }else{
      last_pt_error = false;
      simdata.direct_solver = false;
    }
  }
  auto total_timer_end = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> duration = total_timer_end-total_timer_begin;
  std::cout<<"analysis of "<<nwl_pts<<" points took "<<duration.count()<<" s"<<std::endl;
  return 0;
}

/********************************
 * application-specific methods *
 ********************************/

SimData ReadSimData(const std::string &dataname){
  using json = nlohmann::json;

  std::ifstream f(dataname);
  if(!f.good()){
    PZError<<__PRETTY_FUNCTION__<<"\nCould not open file "<<dataname<<std::endl;
    DebugStop();
  }
  json data = json::parse(f);
  SimData sd;

  //materials
  for(auto mat : data["mats_3d"].get<std::vector<std::string>>()){
    sd.mats_3d.push_back(mat);
  }
  for(auto mat : data["mats_port_in"].get<std::vector<std::string>>()){
    sd.mats_port_in.push_back(mat);
  }
  for(auto mat : data.value("mats_port_out",std::vector<std::string>{})){
    sd.mats_port_out.push_back(mat);
  }

  //every port material must have a corresponding 3d material
  auto HasVolMat = [&sd](const std::string &mat, const std::string &suffix){
    if(mat.size() < suffix.size()){return false;}
    const auto name = mat.substr(0, mat.length()-suffix.size());
    return std::find(sd.mats_3d.begin(), sd.mats_3d.end(), name) != sd.mats_3d.end();
  };
  std::cout << "3d materials: "<<std::endl;
  for(auto mat : sd.mats_3d){std::cout << "\t"<<mat<<std::endl;}
  for(auto [mats, suffix] : {std::pair{&sd.mats_port_in, "_port_in"},
                             std::pair{&sd.mats_port_out, "_port_out"}}){
    for(auto mat : *mats){
      if(!HasVolMat(mat, suffix) && !HasVolMat(mat, "_port")){
        PZError<<__PRETTY_FUNCTION__
               <<"\nCould not find corresponding material of "<<mat<<std::endl;
        DebugStop();
      }
    }
  }

  sd.pml_coeff = data.contains("pml_coeff") ? wgma::util::ReadComplexValue(data, "pml_coeff") : CSTATE(0);

  //wavelengths and refractive indices
  if(data.contains("test_str")){//legacy format: [[wl, {name: [n, k]}], ...]
    auto test_str =
      data["test_str"].get<std::vector<std::tuple<double,std::map<std::string,std::vector<double>>>>>();
    //name -> (wl -> refractive index)
    std::map<std::string, std::map<STATE,CSTATE>> table;
    for(auto [wl, matinfo] : test_str){
      sd.wl_vec.push_back(wl);
      for(const auto &[name,n] : matinfo){
        if(n.size() == 0 || n.size() > 2){DebugStop();}
        table[name][wl] = n.size() == 2 ? CSTATE(n[0], n[1]) : CSTATE(n[0], 0);
      }
    }
    for(const auto &[name, values] : table){
      sd.ref_index_map[name] = [values = values, name = name](STATE wl){
        //the wavelengths are exactly those of test_str
        auto it = values.lower_bound(wl - 1e-12*std::abs(wl));
        if(it == values.end() || std::abs(it->first - wl) > 1e-12*std::abs(wl)){
          PZError<<"Refractive index of "<<name<<" not given for wl "<<wl<<std::endl;
          DebugStop();
        }
        return it->second;
      };
    }
  }else{
    for(auto wl : data["wl_vec"].get<std::vector<STATE>>()){sd.wl_vec.push_back(wl);}
    const auto &mat_map = data["ref_index_map"];
    for(const auto &[key, val] : mat_map.items()){
      if(val.is_string()){
        //refractive index stored in csv file
        const std::string csvname = val.get<std::string>();
        std::ifstream fcsv(csvname);
        if(!fcsv.good()){
          PZError<<__PRETTY_FUNCTION__<<"\nInvalid file for material "<<key
                 <<"\nfile not found: "<<csvname<<std::endl;
          DebugStop();
        }
        sd.ref_index_map[key] = [csvname](STATE wl){return wgma::util::ComputeFromCSV(csvname,wl);};
      }else{
        const CSTATE myval = wgma::util::ReadComplexValue(mat_map, key);
        sd.ref_index_map[key] = [myval](STATE){return myval;};
      }
    }
    //test the whole range of wavelengths
    for(const auto wl : {*std::min_element(sd.wl_vec.begin(), sd.wl_vec.end()),
                         *std::max_element(sd.wl_vec.begin(), sd.wl_vec.end())}){
      for(const auto &[name,func] : sd.ref_index_map){
        try{func(wl);}
        catch(...){
          PZError<<__PRETTY_FUNCTION__<<"\nCannot compute ref index of material "
                 <<name<<" at wavelength "<<wl<<std::endl;
          DebugStop();
        }
      }
    }
  }
  //every material must have a ref index
  for(auto mat : sd.mats_3d){
    if(sd.ref_index_map.count(mat)==0){
      PZError<<__PRETTY_FUNCTION__
             <<"\nCould not find refractive index of material: "<<mat<<std::endl;
      DebugStop();
    }
  }

  //ports
  using strmap = std::map<std::string,std::string>;
  sd.modal_port_in = data.value("modal_port_in", false);
  sd.modal_port_out = data.value("modal_port_out", false);
  sd.custom_periodic_bcs_3d = data.value("periodic_bcs_3d", strmap{});
  sd.custom_periodic_bcs_port_in = data.value("periodic_bcs_port_in", strmap{});
  sd.custom_periodic_bcs_port_out = data.value("periodic_bcs_port_out", strmap{});
  if(sd.custom_periodic_bcs_port_in.size() && !sd.modal_port_in){
    std::cout<<"Performing modal analysis on input port due to custom periodic BCs"<<std::endl;
    sd.modal_port_in=true;
  }
  if(sd.custom_periodic_bcs_port_out.size() && !sd.modal_port_out){
    std::cout<<"Performing modal analysis on output port due to custom periodic BCs"<<std::endl;
    sd.modal_port_out=true;
  }
  sd.max_k_in = data["max_k_in"];
  sd.max_k_out = data["max_k_out"];
  sd.source_coeffs = data["source_coeffs"].get<std::vector<std::pair<int,double>>>();

  //mesh and fem
  sd.meshfile = data["meshfile"];
  sd.prefix = data["prefix"];
  sd.scale = data["scale"];
  sd.porder = data["porder"];
  sd.curved_els = data.value("curved_els", false);
  sd.refine_regions = data.value("refine_regions", std::map<std::string,int>{});
  sd.p_regions = data.value("p_regions", std::map<std::string,int>{});
  sd.filter_bnd_eqs = data.value("filter_bnd_eqs",true);
  sd.optimize_bandwidth = data.value("optimize_bandwidth",true);

  //solver
  sd.direct_solver = data.value("direct_solver",false);
  sd.solver_tol = data.value("solver_tol",(REAL)5e-5);
  sd.eigen_verbose = data.value("eigen_verbose",false);
  sd.n_threads = data.value("n_threads",(int)std::thread::hardware_concurrency());

  //output
  sd.print_gmesh = data.value("print_gmesh",true);
  sd.export_vtk_modes = data.value("export_vtk_modes",false);
  sd.export_vtk_scatt = data.value("export_vtk_scatt",true);
  sd.vtk_res = data.value("vtk_res",(int)0);
  sd.export_sol = data.value("export_sol",false);
  if(sd.export_sol){
    for(auto mat : data["export_mats"].get<std::vector<std::string>>()){
      sd.export_mats.push_back(mat);
    }
  }
  return sd;
}

TPZAutoPointer<ModalData>
ComputePortSolutions(TPZAutoPointer<TPZGeoMesh> gmesh,
                     const GmshMats &gmshmats,
                     const SimData &simdata,
                     const PeriodicEls &el_map,
                     const bool modal,
                     const TPZVec<std::string> &mats,
                     const int max_k,
                     const std::string &suffix)
{
  return modal ?
    ComputeModalAnalysis(gmesh, gmshmats, simdata, el_map, mats, max_k, suffix) :
    ComputePlaneWaveSolutions(gmesh, gmshmats, simdata, el_map, mats, max_k, suffix);
}

TPZAutoPointer<ModalData>
ComputePlaneWaveSolutions(TPZAutoPointer<TPZGeoMesh> gmesh,
                          const GmshMats &gmshmats,
                          const SimData& simdata,
                          const PeriodicEls &el_map,
                          const TPZVec<std::string> &mats,
                          const int max_k,
                          const std::string &suffix)
{
  TPZSimpleTimer analysis("Plane Wave Solutions");
  constexpr bool planewave{true};
  auto modal_data = FillDataForModalAnalysis(gmshmats,simdata,mats,suffix,planewave);

  //dimensions of the port
  REAL xMin{0},xMax{0},yMin{0},yMax{0},zMin{0},zMax{0};
  std::set<int> mat_ids;
  for(auto &matinfo : modal_data.matinfovec){
    mat_ids.insert(std::get<0>(matinfo));
  }
  wgma::gmeshtools::FindRegionLimits(gmesh, mat_ids, xMin, xMax,
                                     yMin, yMax, zMin, zMax);
  const STATE lx = xMax-xMin;
  const STATE ly = yMax-yMin;

  auto modal_cmesh =
    wgma::planewaveanalysis::CMeshPlaneWave2D(gmesh, simdata.porder, modal_data,
                                              el_map, simdata.lambda, lx, ly, max_k,
                                              simdata.scale, simdata.eigen_verbose);

  TPZAutoPointer<wgma::planewaveanalysis::Analysis> an =
    new wgma::planewaveanalysis::Analysis(modal_cmesh, simdata.n_threads,
                                          simdata.optimize_bandwidth,
                                          simdata.filter_bnd_eqs);
  an->Run();
  //load all obtained modes into the mesh
  an->LoadSolution();
  TPZVec<CSTATE> betavec = an->GetEigenvalues();

  //now we normalise them
  {
    TPZSimpleTimer timer("Normalise");
    auto cmesh = an->GetMesh();
    //leave empty for all valid matids
    std::set<int> matids {};
    constexpr bool conj{true};
    auto norm =
      wgma::post::WgNorm<wgma::post::MultiphysicsIntegrator,1>(cmesh,matids,
                                                               conj,simdata.n_threads);
    norm.SetNThreads(simdata.n_threads);
    norm.SetBeta(betavec);
    norm.SetWavelength(simdata.lambda/simdata.scale);
    norm.Normalise();
    TPZFMatrix<CSTATE> &mesh_sol=cmesh->Solution();
    an->LoadSolution(mesh_sol);
  }

  an->GetSolver().SetMatrix(nullptr);
  TPZAutoPointer<ModalData> data = new ModalData;
  data->cmesh_h1 = an->GetH1Mesh();
  data->cmesh_hcurl = an->GetHCurlMesh();
  data->cmesh_mf = an->GetMesh();
  data->eigenvalues = an->GetEigenvalues();
  return data;
}

TPZAutoPointer<ModalData>
ComputeModalAnalysis(TPZAutoPointer<TPZGeoMesh> gmesh,
                     const GmshMats &gmshmats,
                     const SimData& simdata,
                     const PeriodicEls &el_map,
                     const TPZVec<std::string> &mats,
                     const int max_k,
                     const std::string &suffix)
{
  TPZSimpleTimer analysis("Modal analysis");
  constexpr bool planewave{false};
  auto modal_data = FillDataForModalAnalysis(gmshmats,simdata,mats,suffix,planewave);

  STATE max_n{0};
  std::set<int> modal_mats;
  for(auto [matid, er, ur] : modal_data.matinfovec){
    const auto n = std::sqrt(er);
    if(std::real(n) > max_n){max_n = std::real(n);}
    modal_mats.insert(matid);
  }

  const STATE k0scale = (2*M_PI/simdata.lambda)*simdata.scale;
  const STATE target = -1.00001*(k0scale*max_n)*(k0scale*max_n);
  std::cout<<"max n: "<<max_n<<std::endl;
  std::cout<<"target: "<<target<<std::endl;
  const bool verbose = simdata.eigen_verbose;
  auto modal_cmesh =
    wgma::wganalysis::CMeshWgma2DPeriodic(gmesh, simdata.porder, modal_data,
                                          el_map, simdata.lambda,
                                          simdata.scale, verbose);

  /************************
   * solve(modal analysis) *
   ************************/
  int nEigenpairs = 2*(max_k*2+1)*(max_k*2+1);
  constexpr TPZEigenSort sortingRule {TPZEigenSort::UserDefined};
  bool usingSLEPC {true};
  const int krylovDim =
    nEigenpairs < 20 ? nEigenpairs*5 : (int)std::ceil(3*nEigenpairs);
  auto solver =
    wgma::wganalysis::SetupSolver(target, nEigenpairs, sortingRule,
                                  usingSLEPC,krylovDim,verbose);
  //sorting by attenuation (imaginary part of beta)
  solver->SetUserSortingFunc([](CSTATE a, CSTATE b)->bool{
    const auto sqrt_a_im = std::fabs(std::imag(std::sqrt(-a)));
    const auto sqrt_b_im = std::fabs(std::imag(std::sqrt(-b)));
    return sqrt_a_im < sqrt_b_im;
  });

  TPZAutoPointer<wgma::wganalysis::Wgma2D> an =
    new wgma::wganalysis::Wgma2D(modal_cmesh, simdata.n_threads,
                                 simdata.optimize_bandwidth,
                                 simdata.filter_bnd_eqs);
  an->SetSolver(*solver);
  {
    TPZSimpleTimer timer("Assemble (both matrices)");
    an->Assemble();
  }
  {
    constexpr bool computeVectors{true};
    an->Solve(computeVectors,verbose);
  }
  //load all obtained modes into the mesh
  an->LoadAllSolutions();

  TPZVec<CSTATE> &betavec = an->GetEigenvalues();
  //eigenvalues are -beta^2
  const auto betavec_cp = betavec;
  nEigenpairs = betavec.size();
  std::cout<<nEigenpairs<<" eigenpairs have converged"<<std::endl;
  for(CSTATE &b : betavec){
    constexpr STATE tol{1e-8};
    b = std::sqrt(-b);
    //evanescent modes must decay in the positive direction
    if(std::abs(b.real())<tol && b.imag() > 0){b=-b;}
  }

  const std::string modalfile{simdata.prefix+"_modal"+suffix};
  if(simdata.export_vtk_modes){
    const auto beta_sqrt = betavec;
    an->SetEigenvalues(betavec_cp);
    PostProcessModes(*an, modalfile, simdata.vtk_res,simdata.n_threads);
    an->LoadAllSolutions();
    an->SetEigenvalues(beta_sqrt);
  }

  {
    TPZSimpleTimer timer("Ortho");
    constexpr STATE tol{5e-1};
    constexpr bool conj{false};
    const int n_ortho = wgma::post::OrthoWgSol(an,tol,conj);
    std::cout<<"orthogonalised  "<<n_ortho<<" degenerate eigenpairs"<<std::endl;
  }
  //in the modal analysis we perform a change of variables, now we transform back
  {
    TPZSimpleTimer timer("TransformModes");
    TransformModes(*an);
  }
  {
    TPZSimpleTimer timer("Normalise");
    auto cmesh = an->GetMesh();
    constexpr bool conj{true};
    auto norm =
      wgma::post::WgNorm<wgma::post::MultiphysicsIntegrator>(cmesh,modal_mats,
                                                             conj,simdata.n_threads);
    norm.SetNThreads(simdata.n_threads);
    norm.SetBeta(betavec);
    norm.SetWavelength(simdata.lambda/simdata.scale);
    norm.Normalise();
    TPZFMatrix<CSTATE> &mesh_sol=cmesh->Solution();
    an->SetEigenvectors(mesh_sol);
    an->LoadAllSolutions();
  }
  //we dont need the matrices anymore, let us free up memory
  an->GetSolver().SetMatrixA(nullptr);
  an->GetSolver().SetMatrixB(nullptr);
  TPZAutoPointer<ModalData> data = new ModalData;
  data->cmesh_h1 = an->GetH1Mesh();
  data->cmesh_hcurl = an->GetHCurlMesh();
  data->cmesh_mf = an->GetMesh();
  data->eigenvalues = an->GetEigenvalues();
  return data;
}

wgma::cmeshtools::PhysicalData
FillDataForModalAnalysis(const GmshMats &gmshmats,
                         const SimData& simdata,
                         const TPZVec<std::string> &mats,
                         const std::string &suffix,
                         const bool planewave)
{
  wgma::cmeshtools::PhysicalData modal_data;
  std::map<std::string, std::pair<CSTATE, CSTATE>> modal_mats;
  for(const auto &matname : mats){
    //port material names are <vol material><suffix> or <vol material>_port
    std::string name = matname.substr(0,matname.length()-suffix.size());
    if(simdata.refractive_indices.count(name) == 0){
      name = matname.substr(0,matname.length()-std::string("_port").size());
    }
    const CSTATE n = simdata.refractive_indices.at(name);
    /*
      PlaneWaveSolutions expects the refractive index,
      TPZWgma (modal analysis) expects the relative permittivity
    */
    const CSTATE er = planewave ? n : n*n;
    modal_mats[matname] = std::pair<CSTATE,CSTATE>(er,1.);
  }

  std::map<std::string, wgma::bc::type> modal_bcs;
  constexpr int modal_dim{2};
  constexpr int bcdim{1};
  const auto &custom_bcs = suffix == "_port_in" ?
    simdata.custom_periodic_bcs_port_in : simdata.custom_periodic_bcs_port_out;
  const auto found_bcs = SetupPeriodicBcs(gmshmats, bcdim, suffix, custom_bcs,
                                          modal_bcs, simdata.eigen_verbose);
  const auto pec_bnd =
    wgma::gmeshtools::CheckForBoundary(gmshmats,bcdim,"bound"+suffix, found_bcs);
  if(pec_bnd.size() > 0){
    modal_bcs[pec_bnd] = wgma::bc::type::PEC;
  }

  const auto pml_coeff = simdata.pml_coeff;
  wgma::cmeshtools::SetupGmshMaterialData(gmshmats, modal_mats, modal_bcs,
                                          {pml_coeff,pml_coeff,pml_coeff},
                                          modal_data, modal_dim);
  //we must now filter the 2D PMLs of this port
  std::vector<TPZAutoPointer<wgma::pml::data>> pmlvec;
  const auto rx = std::regex{suffix, std::regex_constants::icase};
  for(const auto &pml : modal_data.pmlvec){
    if(std::regex_search(*(pml->names.begin()), rx)){pmlvec.push_back(pml);}
  }
  modal_data.pmlvec = pmlvec;
  return modal_data;
}

TPZAutoPointer<TPZCompMesh>
CreateScattMesh(TPZAutoPointer<TPZGeoMesh> gmesh,
                const GmshMats &gmshmats,
                const std::map<int,int> &split_mats,
                std::set<int> &mats_near_wpbc,
                const SimData &simdata,
                const PeriodicEls &el_map)
{
  constexpr bool verbose{true};
  constexpr int dim{3};
  constexpr int bcdim{2};

  wgma::cmeshtools::PhysicalData scatt_data;
  std::map<std::string, std::pair<CSTATE, CSTATE>> scatt_mats;
  for(const auto &name : simdata.mats_3d){
    const CSTATE n = simdata.refractive_indices.at(name);
    scatt_mats[name] = std::pair<CSTATE,CSTATE>(n*n,1.);
  }

  std::map<std::string, wgma::bc::type> scatt_bcs;
  const auto found_bcs = SetupPeriodicBcs(gmshmats, bcdim, "",
                                          simdata.custom_periodic_bcs_3d,
                                          scatt_bcs, verbose);
  const auto pec_bnd =
    wgma::gmeshtools::CheckForBoundary(gmshmats,bcdim,"bound_vol", found_bcs);
  if(pec_bnd.size() > 0){
    scatt_bcs[pec_bnd] = wgma::bc::type::PEC;
  }

  const auto pml_coeff = simdata.pml_coeff;
  wgma::cmeshtools::SetupGmshMaterialData(gmshmats, scatt_mats, scatt_bcs,
                                          {pml_coeff,pml_coeff,pml_coeff}, scatt_data);

  /*
    probe mats are regions of the domain in which we want to be able
    to evaluate our solution. they also ensure that the computational
    elements are created, so every region used in a waveguide port bc
    must be inserted as a probe mat
  */
  {
    const auto rx_left = std::regex{"port_in", std::regex_constants::icase};
    const auto rx_right = std::regex{"port_out", std::regex_constants::icase};
    constexpr int probedim{dim-1};
    for(const auto &[name,id] : gmshmats[probedim]){
      if(std::regex_search(name, rx_left) || std::regex_search(name, rx_right)){
        scatt_data.probevec.push_back({id,probedim});
      }
    }
  }

  std::set<int> volids;
  for(auto [id,dummy1,dummy2] : scatt_data.matinfovec){volids.insert(id);}
  mats_near_wpbc =
    UpdatePhysicalDataSplittedMats(gmesh, scatt_data, split_mats, volids, dim);

  //materials that will represent our source (none: the source is the WPBC)
  std::set<int> src_ids;
  //we must not condense since we will change p order
  constexpr bool condense{false};
  return wgma::scattering::CMeshScattering3DPeriodic(gmesh, simdata.porder, scatt_data,
                                                     el_map, src_ids,
                                                     simdata.lambda, simdata.scale,
                                                     verbose, condense);
}

REAL SolveScattering(TPZAutoPointer<TPZGeoMesh> gmesh,
                     TPZAutoPointer<ModalData> &src_an,
                     TPZAutoPointer<ModalData> &match_an,
                     const GmshMats &gmshmats,
                     const std::map<int,int> &split_mats,
                     const PeriodicEls &periodic_els,
                     const SimData &simdata,
                     TPZFMatrix<CSTATE> &last_sol)
{
  TPZSimpleTimer tscatt("Scattering");

  const auto nmodes_left = src_an->cmesh_mf->Solution().Cols();
  //maybe we have dirichlet on the out boundary?
  const auto nmodes_right = match_an ? match_an->cmesh_mf->Solution().Cols() : 0;
  //the source is a linear combination of the modes of the input port
  TPZVec<CSTATE> src_coeffs(nmodes_left,0);
  for(auto [i, alpha] : simdata.source_coeffs){
    if(i >= src_coeffs.size()){
      std::cout<<"ERROR: src coefficient bigger than computed number of modes\n"
               <<"i: "<<i<<" alpha "<<alpha<<std::endl;
      DebugStop();
    }
    src_coeffs[i] = alpha;
  }

  /***********************
   * computational mesh  *
   ***********************/
  std::set<int> mats_near_wpbc;
  TPZAutoPointer<TPZCompMesh> scatt_mesh =
    CreateScattMesh(gmesh,gmshmats,split_mats,mats_near_wpbc,simdata,periodic_els);
  if(PRefineRegions(scatt_mesh, gmshmats, simdata.p_regions)){
    scatt_mesh->ComputeNodElCon();
    scatt_mesh->CleanUpUnconnectedNodes();
    scatt_mesh->ExpandSolution();
  }
  LowerOrderNearRefinedRegions(scatt_mesh, gmshmats, simdata.refine_regions);
  constexpr int blend_int_order_incr{3};
  IncreaseIntOrderBlendEls(scatt_mesh, blend_int_order_incr);
  /*
    note: the elements are condensed in RestrictDofsAndSolve,
    after the waveguide port dependencies have been created
  */

  /*****************
   * WPBC coeffs   *
   *****************/
  WpbcData src_data;
  WpbcData match_data;
  {
    TPZSimpleTimer timer("wpbc coeffs");
    src_data.cmesh = src_an->cmesh_hcurl;
    ComputeWpbcCoeffs(*src_an, src_data.wgbc_k, src_data.wgbc_f,
                      src_coeffs, simdata.n_threads);
    //only hcurl mesh is needed from now on, we can delete the analysis object
    wgma::cmeshtools::RemovePeriodicity(src_an->cmesh_h1);
    wgma::cmeshtools::RemovePeriodicity(src_an->cmesh_mf);
    src_an=nullptr;

    if(match_an){
      match_data.cmesh = match_an->cmesh_hcurl;
      ComputeWpbcCoeffs(*match_an, match_data.wgbc_k, match_data.wgbc_f,
                        {}, simdata.n_threads);
      wgma::cmeshtools::RemovePeriodicity(match_an->cmesh_h1);
      wgma::cmeshtools::RemovePeriodicity(match_an->cmesh_mf);
      match_an=nullptr;
    }
  }

  /*********
   * solve *
   *********/
  wgma::scattering::WpbcSolverOptions opts;
  //rejects solutions obtained in a single GMRES iteration
  opts.min_iterations = 2;
  opts.n_threads = simdata.n_threads;
  opts.direct_solver = simdata.direct_solver;
  opts.solver_tol = simdata.solver_tol;
  opts.filter_bnd_eqs = simdata.filter_bnd_eqs;
  //eq num for obtaining reflection and transmittivity
  int64_t refl_pos{-1},trans_pos{-1};
  const REAL computed_res =
    RestrictDofsAndSolve(scatt_mesh, src_data, match_data,
                         nmodes_left, nmodes_right, mats_near_wpbc, opts,
                         last_sol, refl_pos, trans_pos);

  /****************
   * post process *
   ****************/
  if(computed_res <= simdata.solver_tol) {
    if(simdata.export_vtk_scatt){
      //created after condensation, as it stores the elements of the mesh
      TPZVec<std::string> fvars_3d = {
        "Field_real", "Field_imag", "Field_abs", "Material", "Permittivity"};
      const std::string scatt_file = simdata.prefix+"_scattwpbc";
      auto vtk = TPZVTKGenerator(scatt_mesh, fvars_3d, scatt_file,
                                 simdata.vtk_res,3,true);
      vtk.SetNThreads(simdata.n_threads);
      vtk.Do();
    }
    ExportReflection(simdata, scatt_mesh->Solution(), src_coeffs,
                     refl_pos, trans_pos, computed_res);
  }
  if(simdata.export_sol){
    ExportSolutionAtPoints(scatt_mesh, gmshmats, simdata);
  }

  //removing restrictions
  wgma::cmeshtools::RemovePeriodicity(scatt_mesh);
  scatt_mesh->ComputeNodElCon();
  scatt_mesh->CleanUpUnconnectedNodes();
  wgma::cmeshtools::RemovePeriodicity(src_data.cmesh);
  if(match_data.cmesh){wgma::cmeshtools::RemovePeriodicity(match_data.cmesh);}
  return computed_res;
}

void ExportReflection(const SimData &simdata,
                      const TPZFMatrix<CSTATE> &sol,
                      const TPZVec<CSTATE> &src_coeffs,
                      const int64_t refl_pos, const int64_t trans_pos,
                      const REAL residual)
{
  std::ofstream ost(simdata.prefix+"_reflection.csv", std::ios_base::app);
  ost << std::setprecision(std::numeric_limits<STATE>::max_digits10);
  ost << simdata.lambda<<',';
  std::cout<<"wavelength: "<<simdata.lambda;
  //for now we assume the source modes are sequential
  const int nm = simdata.source_coeffs.size();
  //as to normalise the S-params
  CSTATE total_field{0};
  for(int i = 0; i < nm; i++){total_field+=src_coeffs[i];}
  for(int i = 0; i < nm; i++){
    const auto s11 = (sol.GetVal(refl_pos+i,0)-src_coeffs[i])/total_field;
    const CSTATE s21 = trans_pos >= 0 ? sol.GetVal(trans_pos+i,0)/total_field : CSTATE(0);
    const auto ref = std::abs(s11)*std::abs(s11);
    const auto trans = std::abs(s21)*std::abs(s21);
    std::cout<<" src "<<src_coeffs[i]
             <<" s11 "<<s11<<" ref "<<ref
             <<" s21 "<<s21<<" trans "<<trans
             <<" t + r "<<trans+ref<<std::endl;
    const char s11_sign = s11.imag() > 0 ? '+' : '-';
    const char s21_sign = s21.imag() > 0 ? '+' : '-';
    ost <<s11.real()<<s11_sign<<std::abs(s11.imag())<<'j'<<','
        <<s21.real()<<s21_sign<<std::abs(s21.imag())<<'j'<<',';
  }
  //useful for debugging weird results
  ost <<residual<<std::endl;
}

void ExportSolutionAtPoints(TPZAutoPointer<TPZCompMesh> scatt_mesh,
                            const GmshMats &gmshmats,
                            const SimData &simdata)
{
  using namespace wgma::post;
  //hcurl in 3d space
  constexpr int soldim{3};
  //if empty, we will post-process everywhere
  std::set<int> matids;
  for(auto mat : simdata.export_mats){matids.insert(gmshmats[3].at(mat));}

  auto export_sol = ExportSolution<SingleSpaceIntegrator>(scatt_mesh, matids,
                                                          simdata.n_threads);
  export_sol.StoreSolutionAtPoints(soldim);
  //!weight of a given integration point
  const auto &weightvec = export_sol.GetIntWeightAtPoints();
  //!solution vector, size = soldim*npts
  const auto &solvec= export_sol.GetSolutionAtPoints();
  //!position vector, size = 3*npts
  const auto &xvec= export_sol.GetCoordinatesAtPoints();
  if((solvec.size() % soldim) != 0 || weightvec.size() * soldim != solvec.size()){
    DebugStop();
  }
  const auto npts = weightvec.size();
  const int iwl = std::find(simdata.wl_vec.begin(), simdata.wl_vec.end(),
                            simdata.lambda) - simdata.wl_vec.begin();
  std::ofstream ost(simdata.prefix+"_sol_"+std::to_string(iwl)+".csv",
                    std::ios_base::out);
  ost << std::setprecision(std::numeric_limits<STATE>::max_digits10);
  int64_t solcount{0};
  for(auto ipt = 0; ipt < npts; ipt++){
    ost << xvec[ipt*3+0] << ',' << xvec[ipt*3+1] << ',' << xvec[ipt*3+2] << ',';
    for(int i = 0; i < soldim; i++){
      const CSTATE val = solvec[solcount++];
      const char val_sign = val.imag() > 0 ? '+' : '-';
      ost <<val.real()<<val_sign<<std::abs(val.imag())<<"j,";
    }
    ost << weightvec[ipt] << '\n';
  }
}

/*********************************************
 * candidates for the wgma library           *
 *********************************************/

TPZVec<std::string>
SetupPeriodicBcs(const GmshMats &gmshmats, const int bcdim,
                 const std::string &suffix,
                 const std::map<std::string,std::string> &custom_bcs,
                 std::map<std::string, wgma::bc::type> &bcs,
                 const bool verbose)
{
  TPZVec<std::string> found_bcs;
  auto AddPair = [&](const std::string &dep, const std::string &indep){
    bcs[dep] = wgma::bc::type::PERIODIC;
    bcs[indep] = wgma::bc::type::PERIODIC;
    found_bcs.push_back(dep);
    found_bcs.push_back(indep);
    if(verbose){std::cout<<"found periodic bcs "<<dep<<" and "<<indep<<std::endl;}
  };
  if(custom_bcs.size()){
    for(auto [dep,indep] : custom_bcs){AddPair(dep, indep);}
  }else{
    for(const auto &[pt1, pt2] : {std::pair{"xm","xp"}, std::pair{"ym","yp"}}){
      std::string depbc, indepbc;
      wgma::gmeshtools::FindPeriodicBoundaries(gmshmats, bcdim, suffix, pt1, pt2, depbc, indepbc);
      if(depbc.size()){AddPair(depbc, indepbc);}
    }
  }
  return found_bcs;
}


bool PRefineRegions(TPZAutoPointer<TPZCompMesh> cmesh, const GmshMats &gmshmats,
                    const std::map<std::string,int> &p_regions)
{
  bool changed{false};
  for(auto [name, pord] : p_regions){
    int matid{-1};
    for(auto idim = 0; idim <= 3 && matid < 0; idim++){
      if(gmshmats[idim].count(name)){matid = gmshmats[idim].at(name);}
    }
    if(matid < 0){
      PZError<<__PRETTY_FUNCTION__<<"\nCould not find region "<<name<<std::endl;
      DebugStop();
    }
    for(auto ocel : cmesh->ElementVec()){
      auto cel = dynamic_cast<TPZInterpolationSpace*>(ocel);
      if(!cel){continue;}
      auto gel = cel->Reference();
      if(!gel || gel->MaterialId() != matid){continue;}
      cel->PRefine(pord);
      //we increase the order of the neighbours as well
      for (auto is = gel->NNodes(); is < gel->NSides()-1; is++){
        auto gelside = gel->Neighbour(is);
        auto neighside = gelside.Neighbour();
        while(neighside!=gelside){
          auto neigh = neighside.Element();
          if(neigh && neigh->MaterialId() != matid){
            auto celn = dynamic_cast<TPZInterpolationSpace*>(neigh->Reference());
            if(celn){celn->PRefine(pord);}
          }
          neighside = neighside.Neighbour();
        }
      }
      changed = true;
    }
  }
  return changed;
}

void LowerOrderNearRefinedRegions(TPZAutoPointer<TPZCompMesh> cmesh,
                                  const GmshMats &gmshmats,
                                  const std::map<std::string,int> &refine_regions)
{
  auto gmesh = cmesh->Reference();
  //just to avoid iterating through the same element over and over
  std::set<int64_t> refined_els;
  for(auto [name,nref] : refine_regions){
    int matid{-1};
    for(auto idim = 0; idim < 3 && matid < 0; idim++){
      if(gmshmats[idim].count(name)){matid = gmshmats[idim].at(name);}
    }
    if(matid < 0){
      PZError<<__PRETTY_FUNCTION__<<"\nCould not find region "<<name<<std::endl;
      DebugStop();
    }
    for(auto gel : gmesh->ElementVec()){
      if(!gel || gel->MaterialId() != matid){continue;}
      //we want the most refined subelements
      if(gel->NSubElements()){continue;}
      //now we found an element that resulted from refinement,
      //we need to check its neighbouring compels
      const auto nsides = gel->NSides();
      const auto nnodes = gel->NCornerNodes();
      for(auto is = nnodes; is < nsides-1; is++){
        TPZGeoElSide gelside(gel,is);
        TPZGeoElSide neigh = gelside.Neighbour();
        while(neigh && neigh != gelside){
          const auto neigh_side = neigh.Side();
          auto neigh_gel = neigh.Element();
          if(!neigh_gel){DebugStop();}
          auto cel = neigh_gel->Reference();
          if(cel && cel->Mesh() == cmesh.operator->() &&
             refined_els.count(cel->Index()) == 0){
            //ok, now we found someone that needs their p-order reduced
            refined_els.insert(cel->Index());
            const auto neigh_nnodes = neigh_gel->NCornerNodes();
            //we need to distinguish between edge and face/interior connects
            const int nedges = neigh_gel->NSides(1);
            const int ncon = cel->NConnects();
            for(auto icon = 0; icon < ncon; icon++){
              const auto iside = icon + neigh_nnodes;
              /*
                TODO: found_side was meant to select only the connects on the
                side touching the refined region, but (as in the original
                code) it is never used: all connects of the element are
                reduced. Using it would change the results.
              */
              [[maybe_unused]] bool found_side{iside == neigh_side};
              TPZStack<TPZGeoElSide> subelstack;
              neigh_gel->GetSubElements2(iside, subelstack);
              for(auto subside : subelstack){
                if(subside.Side() == neigh_side){found_side = true; break;}
              }
              TPZConnect &c = cel->Connect(icon);
              if(c.Order()>0 && c.NShape() > 0){
                if(c.HasDependency() || c.SequenceNumber() < 0) {
                  PZError<<__PRETTY_FUNCTION__<<"\nError at connect "<<icon<<std::endl;
                  cel->Print();
                  DebugStop();
                }
                const auto cindex = cel->ConnectIndex(icon);
                const int64_t seq = c.SequenceNumber();
                c.SetOrder(0,cindex);
                //edges will have one function, faces and interior 0
                const int nshape = icon < nedges ?  1 : 0;
                c.SetNShape(nshape);
                // reset the size of the block of the connect
                cmesh->Block().Set(seq,nshape);
              }
            }//for connects
          }
          neigh = neigh.Neighbour();
        }//while neigh
      }//for sides
    }//for gel
  }//for mat
  if(refined_els.size()){
    cmesh->ComputeNodElCon();
    cmesh->CleanUpUnconnectedNodes();
    cmesh->ExpandSolution();
  }
}

void IncreaseIntOrderBlendEls(TPZAutoPointer<TPZCompMesh> cmesh, const int incr)
{
  for(auto cel : cmesh->ElementVec()){
    if(!cel){continue;}
    auto gel = cel->Reference();
    if(gel && gel->IsGeoBlendEl()){
      auto *intrule = cel->GetIntegrationRule().Clone();
      TPZManVector<int,3> ord(3,0);
      intrule->GetOrder(ord);
      for(auto &x : ord){x+=incr;}
      intrule->SetOrder(ord);
      cel->SetIntegrationRule(intrule);
    }
  }
}

void TransformModes(wgma::wganalysis::Wgma2D& an)
{
  TPZAutoPointer<TPZCompMesh> h1_mesh = an.GetH1Mesh();
  TPZAutoPointer<TPZCompMesh> hcurl_mesh = an.GetHCurlMesh();
  TPZAutoPointer<TPZCompMesh> mf_mesh = an.GetMesh();
  TPZFMatrix<CSTATE> &hcurl_sol = hcurl_mesh->Solution();
  TPZFMatrix<CSTATE> &h1_sol = h1_mesh->Solution();

  //is transformed already
  TPZVec<CSTATE> betavec = an.GetEigenvalues();
  const int nsol = hcurl_sol.Cols();
  {
    const int nrow = hcurl_sol.Rows();
    for(int isol = 0; isol < nsol; isol++){
      const auto beta = betavec[isol];
      CSTATE *sol_ptr = &hcurl_sol.g(0,isol);
      for(int irow = 0; irow < nrow; irow++){*sol_ptr++ /=beta;}
    }
  }
  {
    const int nrow = h1_sol.Rows();
    for(int isol = 0; isol < nsol; isol++){
      CSTATE *sol_ptr = &h1_sol.g(0,isol);
      for(int irow = 0; irow < nrow; irow++){*sol_ptr++ *= 1i;}
    }
  }
  TPZManVector<TPZAutoPointer<TPZCompMesh>,2> meshvec(2);
  meshvec[TPZWgma::H1Index()] = h1_mesh;
  meshvec[TPZWgma::HCurlIndex()] = hcurl_mesh;
  TPZBuildMultiphysicsMesh::TransferFromMeshes(meshvec,mf_mesh);
  //we update analysis object
  TPZFMatrix<CSTATE> &mesh_sol=mf_mesh->Solution();
  const auto neq_indep = mf_mesh->NEquations();
  TPZMatrixWindow<CSTATE> reduced_sol(mesh_sol,0,0,neq_indep,nsol);
  an.SetEigenvectors(reduced_sol);
  an.LoadAllSolutions();
}

void PostProcessModes(wgma::wganalysis::Wgma2D &an, std::string filename,
                      const int vtkres, const int nthreads)
{
  TPZSimpleTimer postProc("Post processing");
  TPZVec<std::string> fvars = {"Ez_real", "Ez_abs", "Et_real", "Et_abs", "Material"};
  auto vtk = TPZVTKGenerator(an.GetMesh(), fvars, filename, vtkres);
  vtk.SetNThreads(nthreads);
  const auto nsol = std::min((int64_t)20,an.GetEigenvectors().Cols());
  std::cout<<"Exporting "<<nsol<<" solutions"<<std::endl;
  for(auto isol = 0; isol < nsol; isol++){
    an.LoadSolution(isol);
    vtk.Do();
  }
}