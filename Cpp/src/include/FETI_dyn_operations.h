/*
 * FETI_dyn_operations.h
 *
 *  Created on: Nov 23,2021
 *      Author: Chensheng Luo
 */

#ifndef FETI_DYN_OPERATIONS_H_
#define FETI_DYN_OPERATIONS_H_

#include "carl_headers.h"
#include "PETSC_matrix_operations.h"
#include "carl_loop_dyn_force_parser.h"
#include "newmark_param_parser.h"

namespace carl
{

/** \brief **DYN** Class containing the operations needed for the Dynamic solver.
 *
 *  This class is used by the several `CArl_dyn` programs to do operations of the Dynamic solver,
 *  including matrix and vector I/O and iteration operations. Due to the need to read vectors and 
 *  matrices and the usage of several PETSc operations for which the libMesh interface was not 
 *  implemented, direct PETSc `Vec`'s and `Mat`'s are used instead of their libMesh interfaces.
 *  libMesh's parallel communicators are still used, though.
 *
 *
 *  This class methods' implementations are separated into three different files: 
 *  - FETI_dyn_operations_setup.cpp, for setup calculations.
 *  - FETI_dyn_operations_operations.cpp, for FETI operations during the calculate, mainly for Newmark calculation and rhs preparation.
 *  - FETI_dyn_operations_IO.cpp, for result output, copy/paste and others.
 *
 */
class FETI_Dyn_Operations
{
protected:
  libMesh::Parallel::Communicator& m_comm;

  bool        m_bScratchFolderSet;
  std::string m_scratch_folder_path;      ///< Scratch folder path
  bool        m_bResultFolderSet;
  std::string m_result_folder_path;      ///< Result folder path


  bool        m_bAMovedToPrev;
  bool        m_bBMovedToPrev;
  bool        m_bForceAPrepared;
  bool        m_bForceBPrepared;

  
  /// Default constructor
  FETI_Dyn_Operations();

  // --IO
  void copy_PETSC_vector(std::string copy_path, std::string paste_path);                        ///< To easily copy a PETSC vector
  void scale_copy_PETSC_matrix(std::string copy_path, std::string paste_path,PetscScalar scale);///< To easily copy a PETSC vector by scaling
  void scale_copy_PETSC_vector(std::string copy_path, std::string paste_path,PetscScalar scale);///< To easily copy a PETSC matrix by scaling
  void set_NAN_vector(std::string& vector_path);                                                ///< To set a vector to NAN(thus void)


  // --operation
  void add_free_link_one(std::string& free_term_path,
      std::string& link_term_path,
      std::string& output_path);

  // --setup
  void prepare_force_vector_by_modal_and_constant(std::string force_path,
    carl::DynSystemVectorPath* vectors,
    double amplitude);      ///< Calculate  \f$ \text{modal} \times \text{Amplitude} \f$ for all moment, put the result in a folder

  void prepare_force_vector_by_modal_and_sinus(std::string force_path,
    carl::DynSystemVectorPath* vectors,
    double amplitude,
    double frequency,
    double initialPhase,
    double small_deltat,
    int index,
    int timestep);      ///< Calculate \f$ \text{modal} \times \text{Amplitude}\sin(2\pi\times\text{Frequency}\times t+\text{IniitalPhase}) \f$ for all moment, put the result in a folder
  
  void prepare_force_vector_by_modal_and_slope(std::string force_path,
    carl::DynSystemVectorPath* vectors,
    double slope,
    double saturation,
    double offset,
    double small_deltat,
    int index,
    int timestep);     ///< Calculate  \f$ \text{modal} \times min(\text{Slope} \times t+ \text{Offset}, \text{Saturation})\f$ for all moment, put the result in a folder

  void prepare_force_vector_by_modal_and_product(std::string force_path,
      carl::DynSystemVectorPath* vectors,
      std::string time_series_file,
      int intepolation_method,
      double small_deltat,
      int index,
      int timestep);     ///< Calculate  \f$ \text{modal} \times \text{TimeSeries}(t) \times t \f$ for all moment, put the result in a folder

public:

  struct carl::DynSystemVectorPath vector_A; ///< All scratch vectors of A
  struct carl::DynSystemVectorPath vector_B; ///< All scratch vectors of A
  std::string m_ph_mass_A; ///< [PH] true mass matrix of A, M = Mtilde - beta dt^2 K - gamma dt C
  std::string m_ph_gram_A; ///< [PH] mediator-space Gram matrix of the Arlequin coupling operator, G_A = C_A C_A^T
  std::string m_rhs_interpolation; ///< Interpolation matrix path \f% H \f$(even CG solver is applied, but of no sense)
  std::string m_coupling_vector; ///< Coupling vector \f$ \Lambda \f$ path (even CG solver is applied, but of no sense)

  /// Constructor with input parameter and libMesh communicator
  FETI_Dyn_Operations(libMesh::Parallel::Communicator& comm,
   const std::string scratch_folder_path, 
   const std::string result_folder_path):
    m_comm { comm },
    m_bScratchFolderSet{true},
    m_scratch_folder_path{scratch_folder_path},
    m_bAMovedToPrev{false},
    m_bBMovedToPrev{false},
    m_bForceAPrepared{false},
    m_bForceBPrepared{false},
    m_result_folder_path{result_folder_path},
    m_bResultFolderSet{true},
    m_rhs_interpolation{m_scratch_folder_path+"/rhs_interpolation_vec.petscvec"},
    m_coupling_vector{m_scratch_folder_path+"/coupling_interpolation_vec_sys_sol_vec.petscvec"}
  {
    vector_A.prev_acc = m_scratch_folder_path+"/prev_acc_A.petscvec";
    vector_A.prev_disp = m_scratch_folder_path+"/prev_disp_A.petscvec";
    vector_A.prev_disp_free = m_scratch_folder_path+"/prev_disp_A_free.petscvec";
    vector_A.prev_speed = m_scratch_folder_path+"/prev_speed_A.petscvec";
    vector_A.prev_speed_free = m_scratch_folder_path+"/prev_speed_A_free.petscvec";

    vector_A.rhs_free = m_scratch_folder_path+"/rhs_vec_A_free.petscvec";
    vector_A.rhs_link = m_scratch_folder_path+"/rhs_vec_A_link.petscvec";

    vector_A.this_acc = m_scratch_folder_path+"/this_acc_A.petscvec";
    vector_A.this_acc_free = m_scratch_folder_path+"/this_acc_A_free_sys_sol_vec.petscvec";
    vector_A.this_acc_link = m_scratch_folder_path+"/this_acc_A_link_sys_sol_vec.petscvec";
    vector_A.this_disp = m_scratch_folder_path+"/this_disp_A.petscvec";
    vector_A.this_disp_free = m_scratch_folder_path+"/this_disp_A_free.petscvec";
    vector_A.this_disp_link = m_scratch_folder_path+"/this_disp_A_link.petscvec";
    vector_A.this_speed = m_scratch_folder_path+"/this_speed_A.petscvec";
    vector_A.this_speed_free = m_scratch_folder_path+"/this_speed_A_free.petscvec";
    vector_A.this_speed_link = m_scratch_folder_path+"/this_speed_A_link.petscvec";

    vector_A.inter_disp_free =
    m_scratch_folder_path+"/inter_disp_A_free.petscvec";
    vector_A.coupling_sign = -1; vector_A.this_force =
    m_scratch_folder_path+"/this_force_A.petscvec"; vector_A.next_force =
    m_scratch_folder_path+"/next_force_A.petscvec";

    vector_B.prev_acc = m_scratch_folder_path+"/prev_acc_B.petscvec";
    vector_B.prev_disp = m_scratch_folder_path+"/prev_disp_B.petscvec";
    vector_B.prev_disp_free = m_scratch_folder_path+"/prev_disp_B_free.petscvec";
    vector_B.prev_speed = m_scratch_folder_path+"/prev_speed_B.petscvec";
    vector_B.prev_speed_free = m_scratch_folder_path+"/prev_speed_B_free.petscvec";

    vector_B.rhs_free = m_scratch_folder_path+"/rhs_vec_B_free.petscvec";
    vector_B.rhs_link = m_scratch_folder_path+"/rhs_vec_B_link.petscvec";

    vector_B.this_acc = m_scratch_folder_path+"/this_acc_B.petscvec";
    vector_B.this_acc_free = m_scratch_folder_path+"/this_acc_B_free_sys_sol_vec.petscvec";
    vector_B.this_acc_link = m_scratch_folder_path+"/this_acc_B_link_sys_sol_vec.petscvec";
    vector_B.this_disp = m_scratch_folder_path+"/this_disp_B.petscvec";
    vector_B.this_disp_free = m_scratch_folder_path+"/this_disp_B_free.petscvec";
    vector_B.this_disp_link = m_scratch_folder_path+"/this_disp_B_link.petscvec";
    vector_B.this_speed = m_scratch_folder_path+"/this_speed_B.petscvec";
    vector_B.this_speed_free = m_scratch_folder_path+"/this_speed_B_free.petscvec";
    vector_B.this_speed_link = m_scratch_folder_path+"/this_speed_B_link.petscvec";

    vector_B.this_force = m_scratch_folder_path+"/this_force_B.petscvec";
    vector_B.next_force = m_scratch_folder_path+"/next_force_B.petscvec";

    vector_B.inter_disp_free = "";
    vector_B.coupling_sign = 1;

    // --- [PH] Prakash & Hjelmstad 2004 ------------------------------------
    // A's interpolated free state at an intermediate sub-step (eq. 30) and the
    // unbalanced free interface reaction built from it (eq. 33)
    vector_A.ph_inter_acc      = m_scratch_folder_path+"/ph_inter_acc_A.petscvec";
    vector_A.ph_inter_disp     = m_scratch_folder_path+"/ph_inter_disp_A.petscvec";
    vector_A.ph_imbalance_base = m_scratch_folder_path+"/ph_imbalance_S";
    vector_B.ph_inter_acc      = "";
    vector_B.ph_inter_disp     = "";
    vector_B.ph_imbalance_base = vector_A.ph_imbalance_base;  // S_j lives on the mediator space
    // B's free state, kept per sub-step because the interface solve sits
    // between B's free and link sub-cycles
    vector_B.ph_free_acc_base   = m_scratch_folder_path+"/ph_Bfree_acc_";
    vector_B.ph_free_speed_base = m_scratch_folder_path+"/ph_Bfree_speed_";
    vector_B.ph_free_disp_base  = m_scratch_folder_path+"/ph_Bfree_disp_";
    vector_A.ph_free_acc_base   = "";
    vector_A.ph_free_speed_base = "";
    vector_A.ph_free_disp_base  = "";
    m_ph_mass_A = m_scratch_folder_path+"/ph_mass_A.petscmat";
    m_ph_gram_A = m_scratch_folder_path+"/ph_gram_A.petscmat";
  };

  
  /// Destructor, deallocates the PETSc 
  ~FETI_Dyn_Operations()
  {
  };

  // -- setup
    void init_prepare_force(int prepare_mode, 
      std::string& input_file, 
      int innerTimes, 
      double small_deltat,
      carl::DynSystemVectorPath* vectorsA,
      carl::DynSystemVectorPath* vectorsB);          ///< Prepare force vectors in the folders /force_*/ of scratch folder

    void set_initial_condition(carl::DynInitialVectorPath* initial_A,
      carl::DynInitialVectorPath* initial_B,
      carl::DynSystemMatrixPath* matrix_A,
      carl::DynSystemMatrixPath* matrix_B,
      carl::NewmarkParams* newmark_A,
      carl::NewmarkParams* newmark_B,
      carl::DynSystemVectorPath* vectors_A,
      carl::DynSystemVectorPath* vectors_B,
      std::string result_folder_path);   ///< Set initial displacement/speed condition
    //TODO: ADD ACCELERATION INITIAL CONDITION!


  // -- operation

    void rhs_free(carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors,
      carl::DynSystemMatrixPath* matrices);   ///< Calculate the rhs vector for free equation\f$ F-K (^{P}U) \f$
    
    void Newmark_speed_free(carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors);  ///< Calculate the free speed term with Newmark Method \f$ \dot{U}^k_{j,free}=^{P}U^k_{j-1}+\gamma^k \Delta t_k \ddot{U}^k_{j,free},(k= A, B) \f$

    void Newmark_displacement_free(carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors);   ///< Calculate the free displacement term with Newmark Method\f$ U^k_{j,free}=^{P}U^k_{j-1}+\beta^k \Delta t_k^{2} \ddot{U}^k_{j,free},(k= A, B) \f$

    void interpolate_A_disp(int jjj,int m);   ///< Calculate the interpolation  of A free speed
    
    void rhs_interpolation(std::string& coupling_matrix_A_path,
      std::string& coupling_matrix_B_path);   ///< Calculate the RHS of equation \f$H\Lambda_{j}=C^{A}\dot{U}^{A}_{j,free}-C^{B}\dot{U}^{B}_{j,free} \f$
    
    void rhs_link(carl::DynSystemVectorPath* vectors,
      std::string coupling_vector_path,
      carl::DynSystemMatrixPath* matrices);   ///< Calculate the RHS of equation \f$\ddot{U}^k_{j,link}=+-(C^k)^{T}\Lambda_{j},(k= A, B) \f$

    void Newmark_speed_link(carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors); ///< Calculate the link speed term with Newmark Method \f$ \dot{U}^k_{j,link}= \gamma^k \Delta t_k \ddot{U}^k_{j,link},(k= A, B)  \f$

    void Newmark_displacement_link(carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors); ///< Calculate the link displacement term with Newmark Method \f$ U^k_{j,link}= \beta^k  \Delta t_k^{2} \ddot{U}^k_{j,link},(k= A, B) \f

    void add_free_link(carl::DynSystemVectorPath* vectors); ///< Add up free and link term \f$ \cdot=\cdot_{free}+\cdot_{link} \f$

    // ------------------------------------------------------------------
    //  [PH] Prakash & Hjelmstad, IJNME 61:2183-2204 (2004)
    // ------------------------------------------------------------------

    /// [PH] Recover the true mass matrix from the exported Newmark matrices:
    /// M = Mtilde - beta dt^2 K - gamma dt C.  Needed because the unbalanced
    /// free interface reaction S_j (eq. 33) involves M, not Mtilde, and the
    /// dynamic assembler only writes Mtilde ("_sys_mat"), K and C.
    void ph_recover_mass_matrix(carl::DynSystemMatrixPath* matrices,
      carl::NewmarkParams* newmark_params,
      const std::string& mass_output_path);

    /// [PH] Build the mediator-space Gram matrix of the Arlequin coupling
    /// operator, \f$ G_A = C_A C_A^T \f$, once per run.
    ///
    /// Prakash & Hjelmstad premultiply A's intermediate equilibrium by \f$ C_A
    /// \f$ and use the Boolean identity \f$ C_A C_A^T = I \f$ (their eq. 36)
    /// to read off \f$ \Lambda_j \f$ directly.  CArl's \f$ C_A \f$ is the
    /// Arlequin coupling operator, not a selection matrix, so that identity
    /// fails and the projection onto the mediator space must be done through
    /// \f$ G_A \f$ instead:
    /// \f$ \Lambda_j = G_A^{-1} \tilde{S}_j + (j/m)\Lambda_m \f$,
    /// which collapses back to eq. 40 when \f$ G_A = I \f$.
    void ph_build_gram_matrix(carl::DynSystemMatrixPath* matrices_A,
      const std::string& gram_output_path);

    /// [PH] Linear interpolation of subdomain A's state between the *converged*
    /// state at t_0 and the *free* state at t_m (eq. 30):
    /// \f$ V^A_j = (1-j/m) U^A_0 + (j/m) V^A_m \f$, for the acceleration and
    /// the displacement, which is what S_j needs.
    void ph_interpolate_A_free_state(int jjj, int m);

    /// [PH] Unbalanced free interface reaction of subdomain A at sub-step j
    /// (eq. 33): \f$ S_j = C^A (P^A_j - M^A \ddot{V}^A_j - K^A V^A_j) \f$,
    /// the amount by which A is out of equilibrium under external forces alone.
    /// \f$ S_m = 0 \f$ by construction. The external force at the intermediate
    /// instant is interpolated the same way as the state.
    void ph_free_imbalance(int jjj, int m,
      const std::string& mass_A_path,
      carl::DynSystemMatrixPath* matrices_A,
      carl::DynSystemVectorPath* vectors_A);

    /// [PH] Add A's imbalance to B's free right-hand side (eq. 41/48):
    /// \f$ rhs^B_{j,free} \mathrel{-}= (C^B)^T S_j \f$, which is how B feels
    /// subdomain A during its sub-cycle without any interface solve.
    void ph_add_imbalance_to_B_rhs(int jjj, int m,
      carl::DynSystemMatrixPath* matrices_B,
      carl::DynSystemVectorPath* vectors_B);

    /// [PH] Right-hand side of the single interface problem, written on
    /// VELOCITIES at the end of the coarse step (eq. 52):
    /// \f$ H \Lambda_m = C^A \dot{V}^A_m + C^B \dot{V}^B_m \f$ (CArl's sign
    /// convention keeps the difference, the signs live in coupling_sign).
    void ph_rhs_interpolation_velocity(std::string& coupling_matrix_A_path,
      std::string& coupling_matrix_B_path);

    /// [PH] Right-hand side of B's link sub-step j, with the interface reaction
    /// ramped linearly over the coarse step (eq. 53, Y^B_j):
    /// \f$ rhs^B_{j,link} = \pm (j/m) (C^B)^T \Lambda_m \f$.
    void ph_rhs_link_ramped(int jjj, int m,
      carl::DynSystemVectorPath* vectors,
      std::string coupling_vector_path,
      carl::DynSystemMatrixPath* matrices);

    /// [PH] Accumulate subdomain B's link state over the sub-cycle.  The link
    /// problem starts from rest (eq. 49: Y comes from zero initial conditions)
    /// and is driven by the ramped reaction, so the correction has to build up:
    /// \f$ \dot{W}_j = \dot{W}_{j-1} + \gamma_B \Delta t \ddot{W}_j \f$,
    /// \f$ W_j = W_{j-1} + \Delta t \dot{W}_{j-1} + \beta_B \Delta t^2 \ddot{W}_j \f$.
    /// Summing the velocity increments gives
    /// \f$ \dot{W}_m = \gamma_B \Delta t \frac{m+1}{2} \tilde{M}_B^{-1}(-C_B^T\Lambda_m) \f$,
    /// which is exactly the B block that ph scale puts into H - the two have to
    /// agree or the interface constraint is not satisfied.
    void ph_accumulate_B_link(int jjj, int m,
      carl::NewmarkParams* newmark_params,
      carl::DynSystemVectorPath* vectors);

    /// [PH] Keep the unramped link acceleration of the fused link stage and
    /// hand out its ramped version for sub-step j: \f$ \ddot{W}_j = (j/m)
    /// \ddot{W}_{unit} \f$.  On the first call the external solver's output is
    /// stashed, since this_acc_link is overwritten in place.
    void ph_scale_unit_link(int jjj, int m, carl::DynSystemVectorPath* vectors);

    /// [PH] Within B's free sub-cycle the "previous" state is the previous FREE
    /// state, not the previous corrected one (the free problem is a plain
    /// Newmark run started from the converged state at t_0).  This copies
    /// this_*_free into prev_*, which is what rhs_free() reads.
    void ph_advance_B_free(carl::DynSystemVectorPath* vectors);

    /// [PH] Promote B's corrected state at t_m to the previous state, so that
    /// the next coarse step's free sub-cycle starts from it.
    void ph_commit_B_state(carl::DynSystemVectorPath* vectors);

    /// [PH] Store / reload subdomain B's free state of sub-step j.
    void ph_save_B_free_state(int jjj, carl::DynSystemVectorPath* vectors);
    void ph_load_B_free_state(int jjj, carl::DynSystemVectorPath* vectors);

    // ------------------------------------------------------------------
    //  [Time-PH] romain-Time-PH-clean formulation (README_Time_PH.md sec. 2)
    //  see FETI_dyn_operations_TimePH.cpp
    // ------------------------------------------------------------------
    std::string ph_lambda0_path() const;
    std::string ph_B_link_acc_prev_path() const;
    /// remove Lambda^0, the stored link acceleration and ph_gap.dat (run start)
    void ph_reset_time_ph_state();
    /// Lambda^m of this coarse step -> Lambda^0 of the next
    void ph_save_lambda0();
    /// rhs^B_{j,free} += s_B (1 - j/m) C_B^T Lambda^0
    void ph_add_lambda0_to_B_rhs(int jjj, int m,
      carl::DynSystemMatrixPath* matrices_B, carl::DynSystemVectorPath* vectors_B);
    /// rhs^B_{j,link} = s_B (j/m) C_B^T Lambda^m - K W_pred - D Wdot_pred
    void ph_B_link_rhs(int jjj, int m, carl::NewmarkParams* nm,
      carl::DynSystemMatrixPath* matrices_B, carl::DynSystemVectorPath* vectors_B);
    /// full Newmark corrector of B's linked response from this_acc_link
    void ph_B_link_correct(int jjj, int m, carl::NewmarkParams* nm,
      carl::DynSystemVectorPath* vectors_B);
    /// all m linked sub-steps of B in process (Mtilde_B on disk), superposed
    /// with the parked free states and written out
    void ph_B_link_subcycle_inprocess(int m, int outer, int result_times_B,
      carl::NewmarkParams* nm,
      carl::DynSystemMatrixPath* matrices_B, carl::DynSystemVectorPath* vectors_B);
    /// || C_A Udot_A - C_B Udot_B || after the correction, at t_m
    void ph_report_corrected_gap(int step,
      std::string& coupling_A_path, std::string& coupling_B_path);

    void init_test_coupling();
    
    void test_coupling(std::string& coupling_matrix_A_path,
      std::string& coupling_matrix_B_path,
      int index);    ///< Test if output D.O.F. vector verify the equation \f$ C^A U^A-C^B U^B=0 \f$

    void prepare_A_next_force(carl::DynSystemVectorPath* vectors,
      int index,
      int step,
      int prepare_mode,
      std::string& force_prepare_file,
      double small_deltat);  ///<prepare A force to get ready for rhs_free

    void prepare_B_next_force(carl::DynSystemVectorPath* vectors,
      int index,
      int prepare_mode,
      std::string& force_prepare_file,
      double small_deltat);  ///<prepare B force to get ready for rhs_free

  // -- IO
    void output_A_result(int index);             ///< Copy the acceleration/speed/displacement of `this_A_*.petscvec` to result folder

    void move_to_prev_A();   ///< Move all `this_A_*.petscvec` file to `prev_A_* file.petscvec`

    void delete_A_this_vector();  ///< Put all "this_A_*.petscvec" vectors to NAN

    void output_B_result(int index);            ///< Copy the acceleration/speed/displacement of `this_B_*.petscvec` to result folder

    void move_to_prev_B();    ///< Move all  `this_B_*.petscvec` file to `prev_B_*.petscvec` file
    
    void delete_B_this_vector();  ///< Put all "this_B_*.petscvec" vectors to NAN

    void delete_coupling_vector(); ///< Put all coupling vectors to NAN

    // void prepare_CG_free_result(std::string& depature_path,
    //   std::string destination_path);   ///< [DYN-CG]Move all free solution of this step to prepare CG solver

    // void prepare_CG_scaled_matrix(std::string& M_path_A,std::string& M_path_B,
    //   std::string dest_path,carl::NewmarkParams* newmark_A,carl::NewmarkParams* newmark_B);      ///< [DYN-CG]Scale mass matrix to adapt static CG solver, with \f$K^k \RightArrow \frac{1}{\beta^k(\Delta t^k)^2} \tilde{M}^k\f$

    // void prepare_CG_scaled_vector(std::string& rb_path,int nb_rb,std::string forth_path,
    //   std::string destination_path,carl::NewmarkParams* newmark); ///< [DYN-CG]Scale force and rigid body vector\f$R^B \RightArrow \beta^B(\Delta t^B)^2 R^B \f$

    void export_calculation_time(int index,std::string stage);   ///< Output current moment at the file Time_data.dat
  
};
}

#endif /* FETI_DYN_OPERATIONS_H_ */

