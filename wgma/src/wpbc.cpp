#include "wpbc.hpp"
#include "gmeshtools.hpp"
#include "cartesian_pml.hpp"
#include "cylindrical_pml.hpp"
#include "precond.hpp"
#include "post/waveguideportbc.hpp"

#include <TPZCompMeshTools.h>
#include <TPZSimpleTimer.h>
#include <TPZSpStructMatrix.h>
#include <TPZStructMatrixOMPorTBB.h>
#include <TPZYSMPMatrix.h>
#include <TPZBndCond.h>
#include <pzelementgroup.h>
#include <pzstepsolver.h>
#include <pzgeoelside.h>
#include <pzvec_extras.h>

#include <numeric>
#include <optional>

namespace wgma::scattering{

  std::map<int,int> SplitMaterialsNearWpbc(const TPZAutoPointer<TPZCompMesh> &modal_mesh,
                                           std::set<int> &all_matids)
  {
    //auxiliary function to create a unique matid
    auto FindFreeMatId = [](const std::set<int> &mat_ids) -> int{
      //sets are sorted
      const int minval = *mat_ids.begin();
      const int maxval = *mat_ids.rbegin();
      for(int i = minval; i < maxval; i++){
        if(mat_ids.count(i)==0){return i;}
      }
      return maxval+1;
    };

    //first we get all the 2d materials from the modal analysis
    std::set<int> modalmats;
    const int modaldim = modal_mesh->Dimension();
    for(auto [id,mat] : modal_mesh->MaterialVec()){
      if(mat->Dimension() == modaldim){modalmats.insert(id);}
    }
    auto gmesh = modal_mesh->Reference();

    //original mat id -> new mat id
    std::map<int,int> matid_map;
    std::set<int> new_ids;
    for(auto gel_2d : gmesh->ElementVec()){
      if(!gel_2d || gel_2d->Dimension()!=modaldim){continue;}
      if(modalmats.find(gel_2d->MaterialId())==modalmats.end()){continue;}
      //now we know it is a modal element
      const int nsides = gel_2d->NSides();
      const int nnodes = gel_2d->NCornerNodes();
      for(int is = nnodes; is < nsides; is++){
        TPZGeoElSide gelside(gel_2d,is);
        TPZGeoElSide neigh = gelside.Neighbour();
        while(neigh!=gelside){
          auto gel_3d = neigh.Element();
          if(gel_3d && gel_3d->Dimension()==modaldim+1){
            const int matid = gel_3d->MaterialId();
            if(new_ids.find(matid) == new_ids.end()){
              if(matid_map.find(matid) == matid_map.end()){
                const int new_id = FindFreeMatId(all_matids);
                //it is no longer free
                all_matids.insert(new_id);
                new_ids.insert(new_id);
                matid_map[matid]=new_id;
              }
              gel_3d->SetMaterialId(matid_map.at(matid));
            }
          }
          neigh=neigh.Neighbour();
        }
      }
    }
    std::cout<<"new ids created: "<<std::endl;
    for(auto [orig_id,new_id] : matid_map){
      std::cout<<"\t"<<new_id<<" created from "<<orig_id <<std::endl;
    }
    return matid_map;
  }

  std::set<int>
  UpdatePhysicalDataSplittedMats(TPZAutoPointer<TPZGeoMesh> &gmesh,
                                 wgma::cmeshtools::PhysicalData& data,
                                 const std::map<int,int> &matid_map,
                                 const std::set<int> &orig_volids,
                                 const int dim)
  {
    std::set<int> mats_not_found;
    std::set<int> mats_found;
    std::set<int> volids = orig_volids;
    //first the volumetric materials
    for(auto [new_id,old_id] : matid_map){
      for(auto [vol_id,er,ur] : data.matinfovec){
        if(vol_id == old_id){
          mats_found.insert(new_id);
          volids.insert(new_id);
          data.matinfovec.push_back({new_id,er,ur});
          break;
        }
      }
    }
    //now the pmls
    for(auto [new_id,old_id] : matid_map){
      if(mats_found.find(new_id)!=mats_found.end()){continue;}
      bool found{false};
      for(auto &pmldata : data.pmlvec){
        if(pmldata->ids.find(old_id)==pmldata->ids.end()){continue;}
        const auto pml_old_ids = pmldata->ids;
        pmldata->ids.insert(new_id);
        std::optional<int> neigh_mat_res;
        auto cart_pml = TPZAutoPointerDynamicCast<wgma::pml::cart::data>(pmldata);
        if(cart_pml){
          REAL boundPosX{0}, boundPosY{0}, boundPosZ{0}, dX{0}, dY{0}, dZ{0};
          wgma::gmeshtools::FindPMLWidth(gmesh, cart_pml->ids, cart_pml->t,
                                         boundPosX, dX, boundPosY, dY,
                                         boundPosZ, dZ);
          neigh_mat_res =
            wgma::gmeshtools::FindCartPMLNeighbourMaterial(gmesh, dim, new_id, volids,
                                                           boundPosX,boundPosY,boundPosZ);
        }else{
          auto cyl_pml = TPZAutoPointerDynamicCast<wgma::pml::cyl::data>(pmldata);
          if(!cyl_pml){DebugStop();}
          REAL rMin{0}, rMax{0}, boundPosZ{0}, dZ{0};
          wgma::gmeshtools::FindPMLWidth(gmesh, cyl_pml->ids, cyl_pml->t,
                                         rMin, rMax, boundPosZ, dZ);
          neigh_mat_res =
            wgma::gmeshtools::FindCylPMLNeighbourMaterial(gmesh, dim, new_id, volids,
                                                          rMin, boundPosZ);
        }
        if(!neigh_mat_res.has_value()){
          std::cout<<"Could not find neighbour of material "<<old_id
                   <<" new id "<<new_id<<std::endl;
          DebugStop();
        }
        const int neigh_id = neigh_mat_res.value();
        pmldata->neigh[new_id] = neigh_id;
        for(auto id : pml_old_ids){pmldata->neigh[id] = neigh_id;}
        mats_found.insert(new_id);
        found=true;
        break;
      }
      if(!found){mats_not_found.insert(old_id);}
    }
    if(mats_not_found.size()){
      std::cout<<__PRETTY_FUNCTION__<<"\nCould not find the following mats:\n";
      for(auto m : mats_not_found){std::cout<<m<<' ';}
      std::cout<<"\nso they were skipped."<<std::endl;
    }
    return mats_found;
  }

  void ComputeWpbcCoeffs(TPZAutoPointer<TPZCompMesh> mf_mesh,
                         const TPZVec<CSTATE> &beta,
                         TPZFMatrix<CSTATE> &wgbc_k, TPZVec<CSTATE> &wgbc_f,
                         const TPZVec<CSTATE> &src_coeff,
                         const int nthreads,
                         const bool wgma_materials)
  {
    TPZManVector<CSTATE,1000> betavec = beta;
    auto Compute = [&](auto &wgbc){
      wgbc.SetNThreads(nthreads);
      if(src_coeff.size()){wgbc.SetSrcCoeff(src_coeff);}
      wgbc.SetBeta(betavec);
      wgbc.ComputeContribution();
      wgbc.GetContribution(wgbc_k,wgbc_f);
    };
    using wgma::post::WaveguidePortBC;
    using wgma::post::MultiphysicsIntegrator;
    if(wgma_materials){
      //permeability from TPZWgma materials
      WaveguidePortBC<MultiphysicsIntegrator,0> wgbc(mf_mesh);
      Compute(wgbc);
    }else{
      //ur = 1 (e.g. plane wave solutions)
      WaveguidePortBC<MultiphysicsIntegrator,1> wgbc(mf_mesh);
      Compute(wgbc);
    }
  }

  REAL RestrictDofsAndSolve(TPZAutoPointer<TPZCompMesh> scatt_mesh,
                            WpbcData &src_data, WpbcData &match_data,
                            const int nmodes_src, const int nmodes_match,
                            const std::set<int> &mats_near_wpbc,
                            const WpbcSolverOptions &opts,
                            TPZFMatrix<CSTATE> &sol_vec,
                            int64_t &refl_pos, int64_t &trans_pos)
  {
    auto match_mesh = match_data.cmesh;
    auto src_mesh = src_data.cmesh;

    //no dirichlet connects must be restricted!!
    std::set<int64_t> boundConnects;
    wgma::cmeshtools::FindDirichletConnects(scatt_mesh, boundConnects);

    int64_t indep_con_id_match = -1;
    if(match_mesh){
      indep_con_id_match =
        wgma::cmeshtools::RestrictDofs(scatt_mesh, match_mesh, nmodes_match, boundConnects);
    }
    const int64_t indep_con_id_src =
      wgma::cmeshtools::RestrictDofs(scatt_mesh, src_mesh, nmodes_src, boundConnects);

    /*
      the condensed elements must be created AFTER the WPBC dependencies:
      they store their list of (independent) connects when they are created
    */
    if(opts.condense){
      if(opts.condense_func){
        opts.condense_func(scatt_mesh.operator->());
      }else{
        TPZCompMeshTools::CreatedCondensedElements(scatt_mesh.operator->(), false, false);
      }
    }

    if(opts.group_near_wpbc){
      //already calls expandsolution
      CreateElementGroups(scatt_mesh.operator->(), mats_near_wpbc);
    }

    constexpr bool sym{false};
    //either we solve by iterative method or we send it to pardiso to order, so...
    constexpr bool optimize_bandwidth{false};
    auto scatt_an = Analysis(scatt_mesh, opts.n_threads, optimize_bandwidth,
                             opts.filter_bnd_eqs, sym);

    std::cout<<"nmodes on source boundary: "<<nmodes_src<<std::endl;
    std::cout<<"nmodes on outgoing boundary: "<<nmodes_match<<std::endl;

    //if there are no other sources, the rhs is just the WPBC contribution
    scatt_an.StructMatrix()->SetComputeRhs(opts.compute_rhs);
    auto strmtrx =
      TPZAutoPointerDynamicCast<TPZSpStructMatrix<CSTATE,
                                                  TPZStructMatrixOMPorTBB<CSTATE>>>(
                                                    scatt_an.StructMatrix());
    if(strmtrx){
      //540 is (roughly) the number of shape functions in a k4 hexahedron
      const int maxsz = std::max(nmodes_match,nmodes_src) + 540;
      strmtrx->BufferSizeForUserMatrix(maxsz*maxsz);
    }

    TPZSimpleTimer timer("WPBC:Assemble+solve");
    {
      TPZSimpleTimer tassemble("Assemble");
      if(sol_vec.Rows() > 0){
        std::cout<<"running with custom init vec"<<std::endl;
        const auto eqfilt = scatt_an.StructMatrix()->EquationFilter();
        const int64_t neq = eqfilt.IsActive() ?
          eqfilt.NActiveEquations() : scatt_mesh->NEquations();
        if(sol_vec.Rows() != neq){sol_vec.Redim(neq,1);}
        scatt_an.SetInitVecCustom(sol_vec);
      }
      std::cout<<"Assembling..."<<std::endl;
      scatt_an.Assemble();

      //for now we unwrap the groups as they seem to interfere with the solving stage
      if(opts.group_near_wpbc){
        const auto nel = scatt_mesh->ElementVec().NElements();
        for(auto index = 0; index < nel; index++){
          auto grp = dynamic_cast<TPZElementGroup*>(scatt_mesh->ElementVec()[index]);
          if(grp){
            //this call will delete the element groups
            grp->Unwrap();
            scatt_mesh->ElementVec()[index] = nullptr;
          }
        }

        //now that we have removed the groups we can get a new sparse matrix
        //with reduced sparsity
        TPZSimpleTimer transf_mat("New sparse matrix");
        auto sparse_old =
          TPZAutoPointerDynamicCast<TPZFYsmpMatrix<CSTATE>>(scatt_an.GetSolver().Matrix());
        auto sparse_new =
          dynamic_cast<TPZFYsmpMatrix<CSTATE>*>(scatt_an.StructMatrix()->Create());
        if(!sparse_old || !sparse_new){DebugStop();}
        int64_t *ia_old,*ja_old,*ia_new,*ja_new;
        CSTATE *aa_old,*aa_new;
        sparse_old->GetData(ia_old, ja_old, aa_old);
        sparse_new->GetData(ia_new, ja_new, aa_new);
        const auto nr = sparse_old->Rows();
        for(auto ir = 0; ir < nr; ir++){
          int64_t ij_old = ia_old[ir];
          for(auto ij = ia_new[ir]; ij < ia_new[ir+1]; ij++){
            const auto col = ja_new[ij];
            while(ja_old[ij_old] < col){ij_old++;}
#ifdef PZDEBUG
            if(ja_old[ij_old] != col){DebugStop();}
#endif
            aa_new[ij] = aa_old[ij_old];
          }
        }
        scatt_an.GetSolver().SetMatrix(sparse_new);
      }
    }

    {
      TPZSimpleTimer twpbc("AddWPBC");
      AddWaveguidePortContribution(scatt_an, indep_con_id_src,
                                   nmodes_src, src_data.wgbc_k, src_data.wgbc_f);
      if(match_mesh){
        AddWaveguidePortContribution(scatt_an, indep_con_id_match,
                                     nmodes_match, match_data.wgbc_k, match_data.wgbc_f);
      }
    }

    std::cout<<"Solving..."<<std::endl;
    if(!opts.direct_solver){
      std::set<int64_t> indices = {indep_con_id_src};
      if(match_mesh){indices.insert(indep_con_id_match);}
      const int from_current = sol_vec.Rows() > 0 ? 1 : 0;
      SetupPrecond(scatt_an, indices, opts.solver_tol, from_current,
                   opts.gmres_niter, opts.gmres_nvecs);
    }
    {
      TPZSimpleTimer tsolve("Solve");
      scatt_an.Solve();
    }
    auto sol = scatt_an.Solution();
    const auto eqfilt = scatt_an.StructMatrix()->EquationFilter();
    if(eqfilt.IsActive()){
      sol_vec.Resize(eqfilt.NActiveEquations(),1);
      eqfilt.Gather(sol, sol_vec);
    }else{
      sol_vec = sol;
    }

    const auto &block = scatt_mesh->Block();
    refl_pos =
      block.Position(scatt_mesh->ConnectVec()[indep_con_id_src].SequenceNumber());
    trans_pos = match_mesh ?
      block.Position(scatt_mesh->ConnectVec()[indep_con_id_match].SequenceNumber()) : -1;

    if(!opts.direct_solver && opts.min_iterations > 0){
      auto &solver = dynamic_cast<TPZStepSolver<CSTATE>&>(scatt_an.GetSolver());
      if(solver.NumIterations() < opts.min_iterations){
        std::cout<<"solution rejected: GMRES converged in "<<solver.NumIterations()
                 <<" iterations (minimum: "<<opts.min_iterations<<")"<<std::endl;
        return 10;
      }
    }
    return scatt_an.GetResidual();
  }

  void CreateElementGroups(TPZCompMesh *cmesh, const std::set<int> &mat_ids)
  {
    cmesh->LoadReferences();
    std::set<int64_t> already_grouped;
    int ngroups{0};
    int biggest_group{-1};
    for(auto el : cmesh->ElementVec()){
      auto grp = dynamic_cast<TPZElementGroup*>(el);
      if(!el || !el->HasMaterial(mat_ids) || grp){continue;}
      const auto gel = el->Reference();
      const auto matid = gel->MaterialId();
      const auto first_edge = gel->NCornerNodes();
      const auto last_edge = first_edge+gel->NSides(1);
      //we dont use set to avoid dynamic mem alloc,
      //so we must remove duplicates afterwards
      TPZManVector<TPZCompEl*,200> group_candidate;
      //every face neighbour is also an edge neighbour
      for(auto edge = first_edge; edge < last_edge; edge++){
        TPZGeoElSide gelside(gel,edge);
        TPZGeoElSide neighside = gelside.Neighbour();
        while(neighside!=gelside){
          auto gel_neigh = neighside.Element();
          if(gel_neigh && gel_neigh->MaterialId() == matid){
            auto neigh = gel_neigh->Reference();
            if(neigh && neigh->Mesh() == cmesh){
              const auto n_index = neigh->Index();
              if(already_grouped.find(n_index)==already_grouped.end()){
                //maybe we are dealing with condensed elements?
                group_candidate.push_back(cmesh->ElementVec()[n_index]);
              }
            }
          }
          neighside=neighside.Neighbour();
        }
      }
      group_candidate.push_back(el);
      RemoveDuplicates(group_candidate);
      const int nel_in_group = group_candidate.size();
      if(nel_in_group>1){
        auto elgroup = new TPZElementGroup(*cmesh);
        for(auto elg : group_candidate){
          elgroup->AddElement(elg);
          already_grouped.insert(elg->Index());
        }
        ngroups++;
        biggest_group = std::max(biggest_group, nel_in_group);
      }
    }
    if(ngroups){
      std::cout<<"Created "<<ngroups<<" groups, biggest one: "<<biggest_group<<std::endl;
    }
    cmesh->ExpandSolution();
  }

  void AddWaveguidePortContribution(Analysis &scatt_an,
                                    const int64_t indep_con_id, const int nm,
                                    const TPZFMatrix<CSTATE> &wgbc_k,
                                    const TPZVec<CSTATE> &wgbc_f)
  {
    auto mat = scatt_an.GetSolver().Matrix();
    TPZFMatrix<CSTATE>& fvec = scatt_an.Rhs();
    auto scatt_mesh = scatt_an.GetMesh();
    const auto &indep_con = scatt_mesh->ConnectVec()[indep_con_id];
    const auto &block = scatt_mesh->Block();
    const auto seqnum = indep_con.SequenceNumber();
    const auto pos_orig = block.Position(seqnum);
    const auto sz = block.Size(seqnum);
    if(sz!=nm){DebugStop();}

    //position in the (filtered) system. the eqs of the connect are sequential
    int64_t pos_filt{-1};
    {
      TPZManVector<int64_t,1> posvec_orig(1,pos_orig), posvec_filt(1,pos_orig);
      scatt_an.StructMatrix()->EquationFilter().Filter(posvec_orig, posvec_filt);
      pos_filt = posvec_filt[0];
    }

    TPZManVector<int64_t,600> src_index(nm,0), dest_index(nm,0);
    std::iota(src_index.begin(),src_index.end(),0);
    std::iota(dest_index.begin(),dest_index.end(),pos_orig);
    TPZFMatrix<CSTATE> dummy_rhs(nm,1,const_cast<CSTATE*>(wgbc_f.begin()),nm);
    fvec.AddFel(dummy_rhs,src_index,dest_index);

    std::iota(dest_index.begin(),dest_index.end(),pos_filt);
    mat->AddKel(const_cast<TPZFMatrix<CSTATE>&>(wgbc_k),src_index,dest_index);
  }

  void SetupPrecond(Analysis &scatt_an,
                    const std::set<int64_t> &indep_cons,
                    const REAL tol, const int from_current,
                    const int niter, const int nvecs)
  {
    TPZSimpleTimer solve("SetupPrecond");
    auto &solver = dynamic_cast<TPZStepSolver<CSTATE>&>(scatt_an.GetSolver());

    TPZAutoPointer<TPZMatrixSolver<CSTATE>> precond;
    {
      const auto &eqfilt = scatt_an.StructMatrix()->EquationFilter();
      auto scatt_cmesh = scatt_an.GetMesh();
      //we must filter out the dirichlet BCs
      std::set<int> bnd_ids;
      for(auto [id,mat] : scatt_cmesh->MaterialVec()){
        auto *bnd = dynamic_cast<TPZBndCond *>(mat);
        if(bnd && bnd->Type()==0){bnd_ids.insert(id);}
      }

      TPZVec<int64_t> eqgraph, eqgraphindex;
      wgma::precond::CreateZaglBlocks(scatt_cmesh,bnd_ids, eqfilt, eqgraph,eqgraphindex,
                                      indep_cons);
      TPZVec<int> colors(eqgraphindex.size()-1,0);
      auto mat = scatt_an.GetSolver().Matrix();
      const int numc =
        wgma::precond::ColorEqGraph(eqgraph,eqgraphindex,
                                    *mat,eqfilt.NActiveEquations(),colors);
      std::cout<<"created "<<eqgraphindex.size()-1
               <<" blocks split into "<<numc<<" colors"<<std::endl;
      TPZVec<int64_t> sparse_blocks = {0};
      precond = new wgma::precond::BlockPrecond(mat,
                                                std::move(eqgraph),
                                                std::move(eqgraphindex),
                                                colors, numc,
                                                sparse_blocks);
    }
    solver.SetGMRES(niter, nvecs, *precond, tol, from_current);
  }
};
