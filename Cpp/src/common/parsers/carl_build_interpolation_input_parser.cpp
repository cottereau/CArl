/*
 * carl_build_interpolation_input_parser.cpp
 *
 *
 *  Created on: Sep 26, 2021
 *      Author: Chensheng Luo
 */

#include "carl_build_interpolation_input_parser.h"
#include <algorithm>
#include <cctype>

void get_input_params(GetPot& field_parser,carl_build_interpolation_params& input_params) 
{
  //input_params.m_bParallelPossible = true;

  std::cout << " - Reading input files Begin ......" << std::endl;

  //Set mass tilde matrix for A
  if (field_parser.search(1, "TildeMatrixA")) {
    input_params.path_tilde_matrix_A = field_parser.next(input_params.path_tilde_matrix_A);
    std::cout << "- MassTildeA: "<< input_params.path_tilde_matrix_A << std::endl;
  } else {
    homemade_error_msg("[CArl Parameters]ERROR! Missing mass tilde file!");
  }

  //Set mass tilde matrix for B
  if (field_parser.search(1, "TildeMatrixB")) {
    input_params.path_tilde_matrix_B = field_parser.next(input_params.path_tilde_matrix_B);
    std::cout << "- MassTildeB: "<< input_params.path_tilde_matrix_B << std::endl;
  } else {
    homemade_error_msg("[CArl Parameters]ERROR! Missing mass tilde file!");
  }

  //Set coupling matrix
  if (field_parser.search(1, "CouplingMatricesFolder")) {
    input_params.coupling_folder_path = field_parser.next(
        input_params.coupling_folder_path);
    std::cout << "- CouplingMatricesFolder: " << input_params.coupling_folder_path << std::endl;
  } else {
    homemade_error_msg("[CArl Parameters]ERROR! Missing the coupling matrices path!");
  }

  input_params.path_macro_coupling_matrix = input_params.coupling_folder_path + "/coupling_matrix_macro.petscmat";
  input_params.path_micro_coupling_matrix = input_params.coupling_folder_path + "/coupling_matrix_micro.petscmat";

  //Set output folder
  if (field_parser.search(1, "OutputBase")) {
    input_params.output_base = field_parser.next(input_params.output_base);
    std::cout << "- OutputBase: " << input_params.output_base << std::endl;
  } else {
    homemade_error_msg("[CArl Parameters]ERROR! Missing output base!");
  }

  //
  // if (field_parser.search(1, "InterInputFile")) {
  //   input_params.interpolation_input_file = field_parser.next(input_params.interpolation_input_file);
  // } else {
  //   homemade_error_msg("[CArl Parameters]Missing interpolation input file!");
  // }


if (field_parser.search(2, "NewmarkParametersA","NewmarkParameters")){
    std::string filename;
    filename = field_parser.next(filename);
    std::cout << "- NewmarkParametersFilePathA: "<< filename << std::endl;
    GetPot newmark_parser;
    newmark_parser.parse_input_file(filename, "#", "\n", " \t\n");
    carl::get_newmark_params(newmark_parser, input_params.newmark_A);
  } else{
    homemade_error_msg("[CArl Parameters]ERROR! Missing A Newmark parameters file!");
  }

if (field_parser.search(2, "NewmarkParametersB","NewmarkParameters")){
    std::string filename;
    filename = field_parser.next(filename);
    std::cout << "- NewmarkParametersFilePathB: "<< filename << std::endl;
    GetPot newmark_parser;
    newmark_parser.parse_input_file(filename, "#", "\n", " \t\n");
    carl::get_newmark_params(newmark_parser, input_params.newmark_B);
  } else{
    homemade_error_msg("[CArl Parameters]ERROR! Missing B Newmark parameters file!");
  }

  // --- [PH] multi-time-step coupling scheme -------------------------------
  input_params.coupling_scheme = carl::CouplingScheme::COUPLING_GC;
  if (field_parser.search(1, "CouplingScheme")) {
    std::string scheme;
    scheme = field_parser.next(scheme);
    std::transform(scheme.begin(), scheme.end(), scheme.begin(),
        [](unsigned char c){ return std::toupper(c); });
    if (scheme == "GC") {
      input_params.coupling_scheme = carl::CouplingScheme::COUPLING_GC;
    } else if (scheme == "PH" || scheme == "PRAKASH") {
      input_params.coupling_scheme = carl::CouplingScheme::COUPLING_PH;
    } else {
      homemade_error_msg("[CArl Parameters]ERROR! CouplingScheme must be GC or PH!");
    }
  }
  std::cout << "- CouplingScheme: "
            << (input_params.coupling_scheme == carl::CouplingScheme::COUPLING_PH
                ? "PH (Prakash & Hjelmstad 2004)" : "GC (Gravouil & Combescure)")
            << std::endl;

  input_params.ph_operator = carl::PHOperatorType::PH_OP_IMPULSE;
  if (field_parser.search(1, "PHInterfaceOperator")) {
    std::string op;
    op = field_parser.next(op);
    std::transform(op.begin(), op.end(), op.begin(),
        [](unsigned char c){ return std::toupper(c); });
    if (op == "IMPULSE") {
      input_params.ph_operator = carl::PHOperatorType::PH_OP_IMPULSE;
    } else if (op == "EXACT") {
      // Exact Schur complement (romain-Time-PH-clean): B's block is built by
      // m ramped Newmark steps of B on every column of C_B^T, which needs K_B
      // (and D_B if B is damped).  Affordable for a libMesh B; for SEM3D the
      // same operator must be applied matrix-free (CG), never formed.
      input_params.ph_operator = carl::PHOperatorType::PH_OP_EXACT;
    } else {
      homemade_error_msg("[CArl Parameters]ERROR! PHInterfaceOperator must be Impulse or Exact!");
    }
  }

  input_params.path_stiffness_matrix_B = "";
  input_params.path_damping_matrix_B = "";
  if (field_parser.search(1, "StiffnessMatrixB"))
    input_params.path_stiffness_matrix_B = field_parser.next(input_params.path_stiffness_matrix_B);
  if (field_parser.search(1, "DampingMatrixB"))
    input_params.path_damping_matrix_B = field_parser.next(input_params.path_damping_matrix_B);
  if (input_params.ph_operator == carl::PHOperatorType::PH_OP_EXACT)
  {
    if (input_params.path_stiffness_matrix_B.empty())
      homemade_error_msg("[CArl Parameters]ERROR! PHInterfaceOperator Exact needs StiffnessMatrixB.");
    std::cout << "- PHInterfaceOperator: Exact (m ramped Newmark steps of B per mediator dof)" << std::endl;
    std::cout << "- StiffnessMatrixB: " << input_params.path_stiffness_matrix_B << std::endl;
    std::cout << "- DampingMatrixB: "
              << (input_params.path_damping_matrix_B.empty() ? "(none)" : input_params.path_damping_matrix_B)
              << std::endl;
  }

  // m = dT_A / dt_B, the same derivation as carl_loop_dyn_input_parser
  input_params.inner_loop_times = std::max(
      (int)(input_params.newmark_A.deltat / input_params.newmark_B.deltat), 1);
  std::cout << "- InnerLoopTimes (m = dT_A/dt_B): "
            << input_params.inner_loop_times << std::endl;

  // if (field_parser.search(1, "InverseNameA")) {
  //   input_params.path_inv_matrix_A = field_parser.next(input_params.path_inv_matrix_A);
  // } else {
  //   input_params.path_inv_matrix_A = "inv_dense_A";
  //   std::cout << " [CArl Parameters]WARNING! No invert mass matrix A output base!, default number is chosen as "<< input_params.path_inv_matrix_A << std::endl;
  // }

  // if (field_parser.search(1, "InverseNameB")) {
  //   input_params.path_inv_matrix_B = field_parser.next(input_params.path_inv_matrix_B);
  // } else {
  //   input_params.path_inv_matrix_B = "inv_dense_B";
  //   std::cout << " [CArl Parameters]WARNING! No invert mass matrix B output base!, default number is chosen as "<< input_params.path_inv_matrix_B << std::endl;
  // }

  // if (field_parser.search(1, "InvertThreshold")){
  //   input_params.invert_threshold = field_parser.next(input_params.invert_threshold);
  // } else {
  //   input_params.invert_threshold = + std::numeric_limits<double>::infinity(); // No threshold is set!
  //   std::cout << " [CArl Parameters]WARNING! No inversion norm residual threshold is chosen! " << std::endl;
  //   std::cout << " Please check manually result_test_inversion.txt in your output base." << std::endl;
  // }

  // if (field_parser.search(1, "ClusterSchedulerType")) {
  //   std::string cluster_scheduler_type;
  //   cluster_scheduler_type = field_parser.next(cluster_scheduler_type);
  //   if(cluster_scheduler_type == "LOCAL")
  //   {
  //     std::cout << " !!! WARNING: " << std::endl;
  //     std::cout << "        The LOCAL 'scheduler' type is only intended for small and fast test cases" << std::endl;
  //     std::cout << "     on computers without a job scheduler (PBS, SLURM). You will have to launch" << std::endl;
  //     std::cout << "     each script MANUALLY!!! Reason: MPI does not support recursive 'mpirun' calls" << std::endl;
  //     input_params.scheduler = carl::ClusterSchedulerType::LOCAL;
  //     input_params.script_filename = "";
  //   }
  //   else if(cluster_scheduler_type == "PBS") {
  //     input_params.scheduler = carl::ClusterSchedulerType::PBS;
  //     if (field_parser.search(1, "ScriptFile")) {
  //       input_params.script_filename = field_parser.next(input_params.script_filename);
  //     } else {
  //       homemade_error_msg("Missing the script file (needed for the PBS scheduler)!");
  //     }
  //   }
  //   else if(cluster_scheduler_type == "SLURM") {
  //     input_params.scheduler = carl::ClusterSchedulerType::SLURM;
  //     if (field_parser.search(1, "ScriptFile")) {
  //       input_params.script_filename = field_parser.next(input_params.script_filename);
  //     } else {
  //       homemade_error_msg("Missing the script file (needed for the SLURM scheduler)!");
  //     }
  //   }
  //   else
  //     homemade_error_msg("Invalid scheduler type!");
  // } else {
  //   input_params.scheduler = carl::ClusterSchedulerType::NONE;
  //   input_params.script_filename = "";
  //   input_params.m_bParallelPossible = false;
  //   std::cout << " [CArl Parameters]WARNING! No cluster scheduler type, parallel inversion not possible!" << std::endl;
  // }

  // if (field_parser.search(2, "ExtSolverInputA", "ExtSolverInput")) {
  //   input_params.ext_solver_A_input = field_parser.next(
  //       input_params.ext_solver_A_input);
  //   std::cout << input_params.ext_solver_A_input << std::endl;
  // } else {
  //   input_params.ext_solver_A_input = "";
  //   input_params.m_bParallelPossible = false;
  //   std::cout << " [CArl Parameters]WARNING! No external solver A input, parallel inversion not possible!" << std::endl;
  // }

  // if (field_parser.search(2, "ExtSolverInputB", "ExtSolverInput")) {
  //   input_params.ext_solver_B_input = field_parser.next(
  //       input_params.ext_solver_B_input);
  //   std::cout << input_params.ext_solver_B_input << std::endl;
  // } else {
  //   input_params.ext_solver_B_input = "";
  //   input_params.m_bParallelPossible = false;
  //   std::cout << " [CArl Parameters]WARNING! No external solver B input, parallel inversion not possible!" << std::endl;
  // }

  // if (field_parser.search(2, "ExtSolverLaunchScriptA", "ExtSolverLaunchScript")) {
  //   input_params.ext_solver_launch_script_A = field_parser.next(
  //       input_params.ext_solver_launch_script_A);
  //   std::cout << input_params.ext_solver_launch_script_A << std::endl;
  // } else {
  //   input_params.ext_solver_launch_script_A = "";
  //   input_params.m_bParallelPossible = false;
  //   std::cout << " [CArl Parameters]WARNING! No external solver A launch script, parallel inversion not possible!" << std::endl;
  // }
  

  // if (field_parser.search(2, "ExtSolverLaunchScriptB", "ExtSolverLaunchScript")) {
  //   input_params.ext_solver_launch_script_B = field_parser.next(
  //       input_params.ext_solver_launch_script_B);
  //   std::cout << input_params.ext_solver_launch_script_B << std::endl;
  // } else {
  //   input_params.ext_solver_launch_script_B = "";
  //   input_params.m_bParallelPossible = false;
  //   std::cout << " [CArl Parameters]WARNING! No external solver B launch script, parallel inversion not possible!" << std::endl;
  // }
  
  std::cout << " ...... Reading input files: FINISH!  " << std::endl;

}

/* Local Variables:                                                        */
/* mode: c                                                                 */
/* show-trailing-whitespace: t                                             */
/* coding: utf-8                                                           */
/* c-file-style: "stroustrup"                                              */
/* End:                                                                    */
/* vim: set sw=2 ts=2 et tw=80 smartindent :                               */