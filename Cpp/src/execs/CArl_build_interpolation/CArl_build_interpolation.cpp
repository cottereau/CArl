/*
 *
 *  Created on: Dec 1, 2022
 *      Author: Chensheng Luo
 */

#include "CArl_build_interpolation.h"
/** \file CArl_build_interpolation.cpp
 * \brief **DYN** Program used to calculate interpolation matrix by parallel calculation.

 Usage: `./CArl_build_interpolation -i [input file]`

The program CArl_build_interpolation will calculate the interpolation matrix \f$H=\beta^A (\Delta t^A)^2 C^A (M^A)^{-1} (C^A)^T+\beta^B (\Delta t^B)^2 C^B (M^B)^{-1} (C^B)^T \f$. 
This calculation is done in following steps:
  1. Calculate \f$(M^k)^{-1} (C^k)^T \f$ by first separating \f$ (C^i)^T \f$ into several columns \f$C^i_{ttt} \f$, then solving \f$ M^i X^i_{ttt}=C^i_{ttt} \f$ and finally putting \f$X^i_{ttt}\f$ together to form a matrix \f$G^i\f$
  1. Calculate \f$H=\beta^A (\Delta t^A)^2 C^A G^A+\beta^B (\Delta t^B)^2 C^B G^B \f$

The input file is parsed by the get_input_params(GetPot& field_parser, carl_build_interpolation_params& input_params) function. 

 */
int main(int argc, char *argv[]) 
{
  // --- Setup part
  // - Initialize libMesh
  libMesh::LibMeshInit init(argc, argv);

  // libMesh's C++ / MPI communicator wrapper
  libMesh::Parallel::Communicator& WorldComm = init.comm();

  // Number of processors and processor rank.
  int rank = WorldComm.rank();
  int nodes = WorldComm.size();

  libMesh::PerfLog perf_log("Main program");

  // -  Set up input_params
  // Command line parser
  GetPot command_line(argc, argv);

  // File parser
  GetPot field_parser;

  // If there is an input file, parse it to get the parameters. Else, parse the command line
  std::string input_filename;
  if (command_line.search(2, "--inputfile", "-i")) 
  {
    input_filename = command_line.next(input_filename);
    field_parser.parse_input_file(input_filename, "#", "\n", " \t\n");
  } 
  else
  {
    field_parser = command_line;
  }

  // Parse file content to the input_params
  carl_build_interpolation_params input_params;
  get_input_params(field_parser, input_params);

  // - Definition of matrix

  Mat coupling_matrix_A;
  Mat coupling_matrix_B;
  Mat transpose_coupling_matrix_A;
  Mat transpose_coupling_matrix_B;
  Mat mass_A;
  Mat mass_B;
  Mat mass_invert_couplingt_A,mass_invert_couplingt_B;
  Mat H_1;
  Mat H_2;
  Vec CT_column_vec_A,CT_column_vec_B;
  Vec sol_vec_A,sol_vec_B;
  //Vec columnsA, columnsB;
  PetscInt CmA,CnA,CmB,CnB;
  PetscInt i,j;
  // - Load matrix

  perf_log.push("Load PETSc Matrices");

  MatCreate(WorldComm.get(),&coupling_matrix_A);
  MatCreate(WorldComm.get(),&coupling_matrix_B);
  MatCreate(WorldComm.get(),&transpose_coupling_matrix_A);
  MatCreate(WorldComm.get(),&transpose_coupling_matrix_B);
  MatCreate(WorldComm.get(),&mass_A);
  MatCreate(WorldComm.get(),&mass_B);
  VecCreate(WorldComm.get(),&CT_column_vec_A);
  VecCreate(WorldComm.get(),&CT_column_vec_B);
  VecCreate(WorldComm.get(),&sol_vec_A);
  VecCreate(WorldComm.get(),&sol_vec_B);
  //VecCreate(WorldComm.get(),&columnsA);
  //VecCreate(WorldComm.get(),&columnsB);
  VecSetType(CT_column_vec_A, VECMPI);
  VecSetType(CT_column_vec_B, VECMPI);


  carl::read_PETSC_matrix(coupling_matrix_A, 
                input_params.path_macro_coupling_matrix, WorldComm.get());

  carl::read_PETSC_matrix(coupling_matrix_B, 
                input_params.path_micro_coupling_matrix, WorldComm.get());

  carl::read_PETSC_matrix(mass_A,
                input_params.path_tilde_matrix_A, WorldComm.get());

  carl::read_PETSC_matrix(mass_B,
                input_params.path_tilde_matrix_B, WorldComm.get());

  perf_log.pop("Load PETSc Matrices");

  // --- Transpose matrix

  perf_log.push("Transpose matrix");

  MatGetSize(coupling_matrix_A, &CnA, &CmA);
  MatGetSize(coupling_matrix_B, &CnB, &CmB);
  MatSetSizes(transpose_coupling_matrix_A, PETSC_DECIDE, PETSC_DECIDE, CmA, CnA);
  MatSetSizes(transpose_coupling_matrix_B, PETSC_DECIDE, PETSC_DECIDE, CmB, CnB);
  VecSetSizes(CT_column_vec_A, PETSC_DECIDE, CmA);
  VecSetSizes(CT_column_vec_B, PETSC_DECIDE, CmB);
  VecSetSizes(sol_vec_A, PETSC_DECIDE, CmA);
  VecSetSizes(sol_vec_B, PETSC_DECIDE, CmB);
  //VecSetSizes(columnsA, PETSC_DECIDE, CnA);
  //VecSetSizes(columnsB, PETSC_DECIDE, CnB);
  MatTranspose(coupling_matrix_A, MAT_INITIAL_MATRIX, &transpose_coupling_matrix_A);
  MatTranspose(coupling_matrix_B, MAT_INITIAL_MATRIX, &transpose_coupling_matrix_B);

  VecSetFromOptions(sol_vec_A);
  VecSetFromOptions(sol_vec_B);
  
  perf_log.pop("Transpose matrix");

  // --- Calculate M-1C A
  perf_log.push("Inverse A");
  
  //libMesh::PetscVector<libMesh::Number> sys_sol_vec(WorldComm);
  //libMesh::PetscMatrix<libMesh::Number> sys_mat_A(mass_A,WorldComm);
  
  PetscScalar *rowA;
  PetscInt low,high;
  PetscInt local_column;//local_N
  KSP kspA;


  MatCreateAIJ(WorldComm.get(), PETSC_DECIDE, PETSC_DECIDE, CmA, CnA, CmA, NULL, CnA, NULL, &mass_invert_couplingt_A);

  KSPCreate(WorldComm.get(),&kspA);
  // tight default (PETSc's rtol 1e-5 shows up in H); -ksp_rtol still overrides
  KSPSetTolerances(kspA, 1e-12, 1e-300, PETSC_DEFAULT, 10000);
  KSPSetFromOptions(kspA);
  KSPSetOperators(kspA,mass_A,mass_A);
  KSPSetUp(kspA);

  for (i = 0; i < CnA; i++){

    //VecSetValues(Vec x, PetscInt ni, const PetscInt ix[], const PetscScalar y[], InsertMode iora)
    MatGetColumnVector(transpose_coupling_matrix_A, CT_column_vec_A, i);

    // libMesh::PetscVector<libMesh::Number> sys_rhs_vec_A(CT_column_vec_A,WorldComm);

    // sys_sol_vec.init(sys_rhs_vec_A);
    
    // MatGetLocalSize(mass_A,NULL,&local_N);

    // // --- Linear solver
    // libMesh::PetscLinearSolver<libMesh::Number> KSP_solver(WorldComm);
    // KSP_solver.init("sys");

    // // Solve!
    // KSP_solver.solve(sys_mat_A,sys_sol_vec,sys_rhs_vec_A,1e-9,1000);

    KSPSolve(kspA,CT_column_vec_A,sol_vec_A);

    VecGetLocalSize(sol_vec_A, &local_column);

    VecGetOwnershipRange(sol_vec_A, &low, &high);

    VecGetArray(sol_vec_A, &rowA);

    if(local_column != 0 && high == low+local_column ){
      for(j = 0; j<local_column; j++){
        MatSetValue(mass_invert_couplingt_A,j+low,i,rowA[j],INSERT_VALUES);
      }
    }
    VecRestoreArray(sol_vec_A, &rowA);
    // sys_rhs_vec_A.clear();
    // KSP_solver.clear();

  }
  MatAssemblyBegin(mass_invert_couplingt_A, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(mass_invert_couplingt_A, MAT_FINAL_ASSEMBLY);
  
  perf_log.pop("Inverse A");

  

  perf_log.push("Inverse B");
  //libMesh::PetscMatrix<libMesh::Number> sys_mat_B(mass_B,WorldComm);
  PetscScalar *rowB;
  KSP kspB;
  MatCreateAIJ(WorldComm.get(), PETSC_DECIDE, PETSC_DECIDE, CmB, CnB, CmB, NULL, CnB, NULL, &mass_invert_couplingt_B);

  KSPCreate(WorldComm.get(),&kspB);
  // tight default (PETSc's rtol 1e-5 shows up in H); -ksp_rtol still overrides
  KSPSetTolerances(kspB, 1e-12, 1e-300, PETSC_DEFAULT, 10000);
  KSPSetFromOptions(kspB);
  KSPSetOperators(kspB,mass_B,mass_B);
  KSPSetUp(kspB);

  // [PH Exact] R_B f = terminal velocity of B started from rest and loaded by
  // the ramp (j/m) f over its m sub-steps (romain-Time-PH-clean, README sec. 2).
  // Every column of C_B^T is pushed through B's own Newmark scheme, stiffness
  // and damping included; the Impulse closed form neglects both.
  const bool ph_exact =
      input_params.coupling_scheme == carl::CouplingScheme::COUPLING_PH &&
      input_params.ph_operator == carl::PHOperatorType::PH_OP_EXACT;
  Mat stiff_B = NULL, damp_B = NULL;
  Vec uB = NULL, vB = NULL, aB = NULL, rB = NULL, tB = NULL;
  if (ph_exact)
  {
    MatCreate(WorldComm.get(), &stiff_B);
    carl::read_PETSC_matrix(stiff_B, input_params.path_stiffness_matrix_B, WorldComm.get());
    if (!input_params.path_damping_matrix_B.empty())
    {
      MatCreate(WorldComm.get(), &damp_B);
      carl::read_PETSC_matrix(damp_B, input_params.path_damping_matrix_B, WorldComm.get());
    }
    VecDuplicate(sol_vec_B, &uB);
    VecDuplicate(sol_vec_B, &vB);
    VecDuplicate(sol_vec_B, &aB);
    VecDuplicate(sol_vec_B, &rB);
    VecDuplicate(sol_vec_B, &tB);
    if (rank == 0)
      std::cout << " > PH Exact: " << input_params.inner_loop_times
                << " ramped Newmark steps of B (beta = " << input_params.newmark_B.beta
                << ", gamma = " << input_params.newmark_B.gamma
                << ", dt = " << input_params.newmark_B.deltat << ") per column of C_B^T"
                << (damp_B ? ", damped" : ", undamped") << std::endl;
  }

  for (i = 0; i < CnB; i++){
    MatGetColumnVector(transpose_coupling_matrix_B, CT_column_vec_B, i);

    // libMesh::PetscVector<libMesh::Number> sys_rhs_vec_B(CT_column_vec_B,WorldComm);
    
    // sys_sol_vec.init(sys_rhs_vec_B);
    
    // MatGetLocalSize(mass_B,NULL,&local_N);

    // // --- Linear solver
    // libMesh::PetscLinearSolver<libMesh::Number> KSP_solver(WorldComm);
    // KSP_solver.init("sys");

    // // Solve!
    // KSP_solver.solve(sys_mat_B,sys_sol_vec,sys_rhs_vec_B,1e-9,1000);
    
    if (!ph_exact)
    {
      KSPSolve(kspB,CT_column_vec_B,sol_vec_B);
    }
    else
    {
      const int    mB = input_params.inner_loop_times;
      const double dt = input_params.newmark_B.deltat;
      const double bt = input_params.newmark_B.beta;
      const double gm = input_params.newmark_B.gamma;
      VecZeroEntries(uB); VecZeroEntries(vB); VecZeroEntries(aB);
      for (int js = 1; js <= mB; ++js)
      {
        // predictors
        VecAXPY(uB, dt, vB);
        VecAXPY(uB, (0.5 - bt) * dt * dt, aB);
        VecAXPY(vB, (1.0 - gm) * dt, aB);
        // rhs = (j/m) f - K u_pred - D v_pred
        MatMult(stiff_B, uB, rB);
        VecScale(rB, -1.0);
        VecAXPY(rB, (double) js / (double) mB, CT_column_vec_B);
        if (damp_B) { MatMult(damp_B, vB, tB); VecAXPY(rB, -1.0, tB); }
        KSPSolve(kspB, rB, aB);
        // correctors
        VecAXPY(uB, bt * dt * dt, aB);
        VecAXPY(vB, gm * dt, aB);
      }
      VecCopy(vB, sol_vec_B);
    }

    VecGetLocalSize(sol_vec_B, &local_column);

    VecGetOwnershipRange(sol_vec_B, &low, &high);

    VecGetArray(sol_vec_B, &rowB);

    if(local_column != 0 && high == low+local_column ){
      for(j = 0; j<local_column; j++){
        MatSetValue(mass_invert_couplingt_B,j+low,i,rowB[j],INSERT_VALUES);
      }
    }
    VecRestoreArray(sol_vec_B, &rowB);
    // sys_rhs_vec_B.clear();
    // KSP_solver.clear();
  }
  MatAssemblyBegin(mass_invert_couplingt_B, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(mass_invert_couplingt_B, MAT_FINAL_ASSEMBLY);
  

  perf_log.pop("Inverse B");

  // --- Product coupling and mass matrix

  // Create result matrix
  MatCreateAIJ(WorldComm.get(),PETSC_DECIDE,PETSC_DECIDE,CnA,CnA,CnA,NULL,CnA,NULL,&H_1);
  MatCreateAIJ(WorldComm.get(),PETSC_DECIDE,PETSC_DECIDE,CnB,CnB,CnB,NULL,CnB,NULL,&H_2);

  // - Matrix product
  perf_log.push("Matrix product");
  //H_1=C_A*MCT_A
  MatMatMult(coupling_matrix_A,
        mass_invert_couplingt_A,
        MAT_INITIAL_MATRIX,
        PETSC_DEFAULT,
        &H_1);

  // H_2=C_B*MCT_B
  MatMatMult(coupling_matrix_B,
        mass_invert_couplingt_B,
        MAT_INITIAL_MATRIX,
        PETSC_DEFAULT,
        &H_2);
  perf_log.pop("Matrix product");
              
  // - Linear scale and addition
  perf_log.push("Linear scale and addition");
  //
  // H = s_A * C_A Mtilde_A^-1 C_A^T + s_B * C_B Mtilde_B^-1 C_B^T
  //
  // The two scale factors are what distinguishes the coupling schemes.  In both
  // cases s_k is the sensitivity, at the instant where continuity is imposed, of
  // the coupled quantity of subdomain k to a unit interface reaction.
  //
  //  GC (Gravouil & Combescure, as originally implemented here): continuity of
  //      DISPLACEMENTS at every fine sub-step, so
  //          s_k = beta_k dt_k^2        (U_link = beta dt^2 a_link)
  //      This degenerates for an explicit subdomain: beta_B = 0 wipes out the
  //      whole B block of H and U_B_link, and the constraint collapses to a
  //      one-way kinematic condition.
  //
  //  PH (Prakash & Hjelmstad 2004, eq. 50-52): continuity of VELOCITIES at the
  //      end of the coarse step only, H = C_A dot{Y}_m^A + C_B dot{Y}_m^B with
  //      Y = M^-1 C.
  //        - subdomain A advances by one single step dT, so
  //              dot{Y}_m^A = gamma_A dT Mtilde_A^-1 C_A^T
  //        - subdomain B is advanced m steps under an interface load ramped
  //          linearly to unity (paper, section 4.1.2).  Summing the m velocity
  //          increments while neglecting B's stiffness feedback over one coarse
  //          step gives the closed form
  //              dot{Y}_m^B ~ gamma_B dt (1+2+...+m)/m Mtilde_B^-1 C_B^T
  //                         = gamma_B dt (m+1)/2 Mtilde_B^-1 C_B^T
  //          which stays non-zero for beta_B = 0.  This is PHInterfaceOperator
  //          Impulse; the exact operator needs m ramped steps of B per interface
  //          dof, unaffordable when B is SEM3D (matrix-free K).  Any error left
  //          in H shows up only as a residual of the interface constraint, which
  //          can be removed by iterating on it with H as the preconditioner.
  //
  double scale_A, scale_B;
  if (input_params.coupling_scheme == carl::CouplingScheme::COUPLING_PH)
  {
    const double m = (double) input_params.inner_loop_times;
    scale_A = input_params.newmark_A.gamma * input_params.newmark_A.deltat;
    scale_B = input_params.newmark_B.gamma * input_params.newmark_B.deltat
              * 0.5 * (m + 1.0);
    // Exact: the B block already IS C_B R_B C_B^T, velocities included
    if (ph_exact) scale_B = 1.0;
    std::cout << " > PH interface operator (velocity continuity at t_m):"  << std::endl;
  }
  else
  {
    scale_A = input_params.newmark_A.beta * input_params.newmark_A.deltat
                                         * input_params.newmark_A.deltat;
    scale_B = input_params.newmark_B.beta * input_params.newmark_B.deltat
                                         * input_params.newmark_B.deltat;
    std::cout << " > GC interface operator (displacement continuity at every sub-step):" << std::endl;
  }
  std::cout << "     scale_A = " << scale_A << " , scale_B = " << scale_B << std::endl;
  if (scale_A == 0.0 && scale_B == 0.0)
    homemade_error_msg("[CArl]ERROR! Both interface operator scales are zero - H would be singular.");
  if (scale_B == 0.0)
    std::cout << "   !!! WARNING: scale_B = 0, subdomain B cannot react to the "
                 "interface force. With an explicit B (beta_B = 0) use CouplingScheme PH." << std::endl;

  MatScale(H_2, scale_B);
  MatAYPX(H_1, scale_A, H_2, SAME_NONZERO_PATTERN);
  perf_log.pop("Linear scale and addition");

  // --- Output interpolation matrix
  perf_log.push("Output matrix");
  Mat* sys_mat_PETSC_H_save;
  sys_mat_PETSC_H_save = &H_1;
  libMesh::PetscMatrix<libMesh::Number> sys_H_mat(*sys_mat_PETSC_H_save,WorldComm);

  // Print MatLab debugging output? Variable defined at "carl_headers.h"
  #ifdef PRINT_MATLAB_DEBUG
    sys_H_mat.print_matlab(input_params.output_base + ".m");
  #endif

  carl::write_PETSC_matrix(*sys_mat_PETSC_H_save, input_params.output_base+".petscmat",0,WorldComm.get(),1);
  perf_log.pop("Output matrix");


  // --- Clean up

  perf_log.push("Clean up");
  MatDestroy(&coupling_matrix_A);
  MatDestroy(&coupling_matrix_B);
  MatDestroy(&mass_A);
  MatDestroy(&mass_B);
  MatDestroy(&mass_invert_couplingt_A);
  MatDestroy(&mass_invert_couplingt_B);
  MatDestroy(&transpose_coupling_matrix_A);
  MatDestroy(&transpose_coupling_matrix_B);
  MatDestroy(&H_1);
  MatDestroy(&H_2);
  VecDestroy(&CT_column_vec_A);
  VecDestroy(&CT_column_vec_B);
  VecDestroy(&sol_vec_A);
  VecDestroy(&sol_vec_B);
  KSPDestroy(&kspA);
  KSPDestroy(&kspB);
  if (stiff_B) MatDestroy(&stiff_B);
  if (damp_B)  MatDestroy(&damp_B);
  if (uB) { VecDestroy(&uB); VecDestroy(&vB); VecDestroy(&aB); VecDestroy(&rB); VecDestroy(&tB); }

  perf_log.pop("Clean up");
  
  return 0;
}