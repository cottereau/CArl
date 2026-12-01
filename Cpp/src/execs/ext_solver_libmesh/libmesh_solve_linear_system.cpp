#include "libmesh_solve_linear_system.h"

int main(int argc, char** argv) {

  // --- Initialize libMesh
  libMesh::LibMeshInit init(argc, argv);

  // Do performance log?
  const bool MASTER_bPerfLog_libmesh_solve_linear_system = true;
  libMesh::PerfLog perf_log("Main program",MASTER_bPerfLog_libmesh_solve_linear_system);

  // libMesh's C++ / MPI communicator wrapper
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  // Fail on PETSc I/O or algebra errors instead of exporting an invalid solution.
  CHKERRABORT(WorldComm.get(), PetscPushErrorHandler(PetscAbortErrorHandler, NULL));

  // Number of processors and processor rank.
  int rank = WorldComm.rank();
  int nodes = WorldComm.size();

  // --- Set up inputs
  perf_log.push("Input parsing");
  // Command line parser
  GetPot command_line(argc, argv);

  // File parser
  GetPot field_parser;

  // If there is an input file, parse it to get the parameters. Else, parse the command line
  std::string input_filename;
  if (command_line.search(2, "--inputfile", "-i")) {
    input_filename = command_line.next(input_filename);
    field_parser.parse_input_file(input_filename, "#", "\n", " \t\n");
  } else {
    field_parser = command_line;
  }

  carl::libmesh_solve_linear_system_input_params input_params;
  carl::get_input_params(field_parser, input_params);
  perf_log.pop("Input parsing");
  
  // Check libMesh installation dimension
  const unsigned int dim = 3;

  libmesh_example_requires(dim == LIBMESH_DIM, "3D support");

  // --- Set the matrix and vectors
  perf_log.push("Set the matrix and vectors");
  // Set up the PETSC versions
  Mat sys_mat_PETSC;
  Vec sys_rhs_vec_PETSC;

  MatCreate(WorldComm.get(),&sys_mat_PETSC);
  VecCreate(WorldComm.get(),&sys_rhs_vec_PETSC);
  
  // Read
  carl::read_PETSC_matrix(sys_mat_PETSC, input_params.sys_matrix_file, WorldComm.get());
  carl::read_PETSC_vector(sys_rhs_vec_PETSC, input_params.sys_rhs_vec_file, WorldComm.get());

  // Set up the libMesh versions
  libMesh::PetscMatrix<libMesh::Number> sys_mat(sys_mat_PETSC,WorldComm);
  libMesh::PetscVector<libMesh::Number> sys_rhs_vec(sys_rhs_vec_PETSC,WorldComm);
  libMesh::PetscVector<libMesh::Number> sys_sol_vec(WorldComm);
  sys_sol_vec.init(sys_rhs_vec);

  PetscInt local_N;
  MatGetLocalSize(sys_mat_PETSC,NULL,&local_N);
  perf_log.pop("Set the matrix and vectors");

  // --- Linear solver
  perf_log.push("Solving the linear system");
  libMesh::PetscLinearSolver<libMesh::Number> KSP_solver(WorldComm);
  KSP_solver.init("sys");

  // If the nullspace vectors were given, read them
  if ( input_params.bUseRBVectors )
  {
    std::cout << " > Using the " << input_params.nb_of_rb_vectors << " RB modes vectors!" << std::endl;
    carl::attach_rigid_body_mode_vectors(sys_mat,input_params.path_to_rb_vectors,input_params.nb_of_rb_vectors,dim);
    std::cout << " > Attached the RB modes vectors!" << std::endl;
  }

  // Solve!
  KSP_solver.solve(sys_mat,sys_sol_vec,sys_rhs_vec,input_params.sys_eps,input_params.sys_iter_div);
  perf_log.pop("Solving the linear system");
  KSP_solver.print_converged_reason();
  // Generic safety check: do not publish a failed linear solve.
  KSPConvergedReason reason;
  CHKERRABORT(WorldComm.get(), KSPGetConvergedReason(KSP_solver.ksp(), &reason));
  if (reason <= 0) { PetscPrintf(WorldComm.get(), "Linear solve failed: %d\n", (int)reason); MPI_Abort(WorldComm.get(), 2); }

// Print MatLab debugging output? Variable defined at "carl_headers.h"
#ifdef PRINT_MATLAB_DEBUG
  sys_sol_vec.print_matlab(input_params.output_base + "_sys_sol_vec.m");
#endif

  // Export the solution vector
  perf_log.push("Export the solution vector");
  carl::write_PETSC_vector(sys_sol_vec, input_params.output_base + "_sys_sol_vec.petscvec");
  perf_log.pop("Export the solution vector");
  
  // --- Cleanup!
  perf_log.push("Cleanup Matrix and Vectors");
  MatDestroy(&sys_mat_PETSC);
  VecDestroy(&sys_rhs_vec_PETSC);
  perf_log.pop("Cleanup Matrix and Vectors");

  return 0;
}
