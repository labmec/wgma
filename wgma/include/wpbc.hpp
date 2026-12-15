#ifndef _WPBC_HPP_
#define _WPBC_HPP_

/**
   @file wpbc.hpp
   Waveguide port boundary conditions (WPBC) for scattering problems.

   The WPBC is imposed by restricting the approximation space at a port
   to a linear combination of the modes of the port (see
   wgma::cmeshtools::RestrictDofs), and by adding the corresponding
   boundary terms to the assembled system.

   Typical usage:
   1. compute the modes of each port (modal analysis or plane waves)
   2. SplitMaterialsNearWpbc (once) and UpdatePhysicalDataSplittedMats,
      when creating the scattering mesh (do NOT condense it)
   3. ComputeWpbcCoeffs for each port
   4. RestrictDofsAndSolve
*/

#include "scattering.hpp"
#include "cmeshtools.hpp"

#include <pzcmesh.h>
#include <pzgmesh.h>
#include <pzfmatrix.h>
#include <tpzautopointer.h>

#include <functional>
#include <map>
#include <set>

namespace wgma::scattering{

  //! Results of the analysis of a port (modal analysis or plane waves)
  struct ModalData{
    TPZAutoPointer<TPZCompMesh> cmesh_mf;
    TPZAutoPointer<TPZCompMesh> cmesh_hcurl;
    TPZAutoPointer<TPZCompMesh> cmesh_h1;
    //! propagation constants (beta, not -beta^2)
    TPZVec<CSTATE> eigenvalues;
  };

  //! Data of a port needed to impose a WPBC
  struct WpbcData{
    //! mesh used in the restriction of the dofs (hcurl mesh of the port)
    TPZAutoPointer<TPZCompMesh> cmesh;
    //! WPBC contribution to the stiffness matrix
    TPZFMatrix<CSTATE> wgbc_k;
    //! WPBC contribution to the rhs (source)
    TPZVec<CSTATE> wgbc_f;
  };

  //! Options for RestrictDofsAndSolve
  struct WpbcSolverOptions{
    //! number of threads (assembly, preconditioner)
    int n_threads{1};
    //! use a direct solver instead of GMRES
    bool direct_solver{false};
    //! GMRES tolerance
    REAL solver_tol{5e-5};
    //! maximum number of GMRES iterations
    int gmres_niter{300};
    //! dimension of the Krylov subspace (GMRES restart)
    int gmres_nvecs{30};
    //! remove dirichlet eqs from the global system
    bool filter_bnd_eqs{true};
    /**
       condense internal dofs. this is done AFTER restricting the dofs:
       condensed elements store their connect lists when they are created,
       so they must be created after the WPBC dependencies.
    */
    bool condense{true};
    /**
       custom condensation, used instead of
       TPZCompMeshTools::CreatedCondensedElements(cmesh,false,false)
       if condense == true (e.g. for keeping the matrices of some materials)
    */
    std::function<void(TPZCompMesh*)> condense_func{nullptr};
    //! group the elements next to the ports (see CreateElementGroups)
    bool group_near_wpbc{true};
    /**
       assemble the rhs from the materials (e.g. volumetric sources).
       if false, the rhs only contains the WPBC source
    */
    bool compute_rhs{false};
    /**
       if GMRES converges in less than min_iterations iterations, the
       solution is rejected (returned residual is 10). 0 disables the check
    */
    int min_iterations{0};
  };

  /**
     @brief Creates new material identifiers for the 3D elements next to the
     elements of a port, so that they can be grouped (see CreateElementGroups)
     @param[in] modal_mesh computational mesh of the port
     @param[in,out] all_matids all material ids in use (new ids are inserted)
     @return map original material id -> new material id
     @note the material ids of the geometric elements are changed
  */
  std::map<int,int> SplitMaterialsNearWpbc(const TPZAutoPointer<TPZCompMesh> &modal_mesh,
                                           std::set<int> &all_matids);

  /**
     @brief Inserts the materials created by SplitMaterialsNearWpbc into the
     physical data of the scattering mesh (volumetric materials and PMLs)
     @param[in] matid_map map new material id -> original material id
     @param[in] volids identifiers of volumetric materials
     @param[in] dim dimension of the scattering problem
     @return identifiers of the new materials
  */
  std::set<int>
  UpdatePhysicalDataSplittedMats(TPZAutoPointer<TPZGeoMesh> &gmesh,
                                 wgma::cmeshtools::PhysicalData& data,
                                 const std::map<int,int> &matid_map,
                                 const std::set<int> &volids,
                                 const int dim);

  /**
     @brief Computes the WPBC terms for the modes of a port
     @param[in] mf_mesh multiphysics mesh of the port, with the modes loaded
     @param[in] beta propagation constants of the modes
     @param[out] wgbc_k contribution to the stiffness matrix
     @param[out] wgbc_f contribution to the rhs
     @param[in] src_coeff coefficients of the modes in the source (empty: no source)
     @param[in] nthreads number of threads
     @param[in] wgma_materials if true, the permeability is read from the
     TPZWgma materials of the mesh. otherwise (e.g. plane waves), ur = 1
  */
  void ComputeWpbcCoeffs(TPZAutoPointer<TPZCompMesh> mf_mesh,
                         const TPZVec<CSTATE> &beta,
                         TPZFMatrix<CSTATE> &wgbc_k, TPZVec<CSTATE> &wgbc_f,
                         const TPZVec<CSTATE> &src_coeff,
                         const int nthreads,
                         const bool wgma_materials = false);

  //! Overload for ModalData (beta = modal_data.eigenvalues)
  inline void ComputeWpbcCoeffs(const ModalData &modal_data,
                                TPZFMatrix<CSTATE> &wgbc_k, TPZVec<CSTATE> &wgbc_f,
                                const TPZVec<CSTATE> &src_coeff,
                                const int nthreads,
                                const bool wgma_materials = false){
    ComputeWpbcCoeffs(modal_data.cmesh_mf, modal_data.eigenvalues,
                      wgbc_k, wgbc_f, src_coeff, nthreads, wgma_materials);
  }

  /**
     @brief Restricts the dofs at the ports, assembles and solves the
     scattering problem
     @param[in] scatt_mesh scattering mesh (not condensed)
     @param[in] src_data data of the input port
     @param[in] match_data data of the output port (cmesh == nullptr if there is none)
     @param[in] nmodes_src number of modes at the input port
     @param[in] nmodes_match number of modes at the output port
     @param[in] mats_near_wpbc materials next to the ports (see UpdatePhysicalDataSplittedMats)
     @param[in] opts solver options
     @param[in,out] sol_vec on input, initial guess for GMRES (empty: zero).
     on output, the solution (filtered equations)
     @param[out] refl_pos position of the first coefficient of the input port modes
     @param[out] trans_pos position of the first coefficient of the output port
     modes (-1 if there is no output port)
     @return residual of the solver
  */
  REAL RestrictDofsAndSolve(TPZAutoPointer<TPZCompMesh> scatt_mesh,
                            WpbcData &src_data, WpbcData &match_data,
                            const int nmodes_src, const int nmodes_match,
                            const std::set<int> &mats_near_wpbc,
                            const WpbcSolverOptions &opts,
                            TPZFMatrix<CSTATE> &sol_vec,
                            int64_t &refl_pos, int64_t &trans_pos);

  /**
     @brief Groups each element having one of the given materials with its
     edge neighbours of the same material
  */
  void CreateElementGroups(TPZCompMesh *cmesh, const std::set<int> &mat_ids);

  /**
     @brief Adds the WPBC terms to the assembled matrix and rhs
     @param[in] indep_con_id independent connect created by RestrictDofs
     @param[in] nm number of modes
  */
  void AddWaveguidePortContribution(Analysis &scatt_an,
                                    const int64_t indep_con_id, const int nm,
                                    const TPZFMatrix<CSTATE> &wgbc_k,
                                    const TPZVec<CSTATE> &wgbc_f);

  /**
     @brief Sets up GMRES with a block (Zaglmayr) preconditioner
     @param[in] indep_cons independent connects created by RestrictDofs
     @param[in] from_current whether to use the current solution as initial guess
  */
  void SetupPrecond(Analysis &scatt_an,
                    const std::set<int64_t> &indep_cons,
                    const REAL tol, const int from_current,
                    const int niter = 300, const int nvecs = 30);
};

#endif /* _WPBC_HPP_ */
