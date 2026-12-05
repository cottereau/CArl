/*
 *  CArl_loop_dyn_PH.cpp
 *
 *  The Prakash & Hjelmstad multi-time-step coupling driver stages.
 *
 *  A. Prakash and K. D. Hjelmstad, "A FETI-based multi-time-step coupling
 *  method for Newmark schemes in structural dynamics", IJNME 2004; 61:2183-2204.
 *
 *  Usage:  CArl_loop_dyn_PH -i <dyn input file> -stage <stage>
 *
 *  One executable with a -stage switch rather than nine almost identical ones:
 *  the per-stage work is a handful of PETSc operations and the boilerplate is
 *  what dominates.  It also keeps the GC executables untouched, so
 *  `CouplingScheme GC` behaves exactly as before.
 *
 *  Stage order over one coarse step dT (scripts/carl_dyn_driver.sh --scheme PH):
 *
 *     setup_mass                            once, recovers M_A from Mtilde,K,C
 *
 *     [ext solver A]  Mtilde_A a_A_free = rhs_A_free
 *     Afree        Newmark free update of A at t_m, then S_1..S_m (eq. 33) and
 *                  the seeding of B's free rhs with -(C_B)^T S_1
 *     for j = 1..m:
 *        [ext solver B]  Mtilde_B a_B_free = rhs_B_free
 *        Bfree     Newmark free update of B, park V_j, build rhs for j+1 with
 *                  -(C_B)^T S_{j+1}
 *     coupling     r = C_A Vdot_A_m + C_B Vdot_B_m                     (eq. 52)
 *     [ext solver H]  H Lambda_m = r                 <-- ONCE per coarse step
 *     pre_Alink    rhs_A_link = +- (C_A)^T Lambda_m
 *     [ext solver A]  Mtilde_A a_A_link = rhs_A_link
 *     Alink        A <- free + link, commit, advance the outer counter
 *     for j = 1..m:
 *        pre_Blink rhs_B_link = +- (j/m) (C_B)^T Lambda_m              (eq. 53)
 *        [ext solver B]  Mtilde_B a_B_link = rhs_B_link
 *        Blink     accumulate W_j, U_j = V_j + W_j, output
 *
 *  Compared with GC this solves the interface problem once instead of m times.
 *
 *  Time-PH (Dec 2026, aligned with romain-Time-PH-clean, README_Time_PH.md):
 *    - B's free rhs carries s_B (1 - j/m) C_B^T Lambda^0 (PHLambdaInterpolation,
 *      default ON) instead of S_j (PHImbalance, now default OFF);
 *    - B's linked sub-steps are full Newmark steps (pre_Blink builds
 *      s_B (j/m) C_B^T Lambda^m - K W_pred - D Wdot_pred; Blink corrects), or
 *      all m at once in process with -stage Blink_exact;
 *    - H should be built with PHInterfaceOperator Exact;
 *    - the corrected velocity gap at t_m is logged to <scratch>/ph_gap.dat.
 */

#include "CArl_loop_dyn.h"

namespace
{
  void print_stage(int rank, const std::string& stage, const std::string& what)
  {
    if (rank == 0)
      std::cout << "\n[PH:" << stage << "] " << what << std::endl;
  }

  /// read/write a progression file with the standard parser
  void read_progression(const std::string& path,
      carl::feti_loop_dyn_iteration_progression_params& p)
  {
    GetPot parser;
    parser.parse_input_file(path, "#", "\n", " \t\n");
    carl::get_input_params(parser, p);
  }
}

int main(int argc, char** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  libMesh::Parallel::Communicator& WorldComm = init.comm();
  const int rank = WorldComm.rank();

  GetPot command_line(argc, argv);
  GetPot field_parser;

  std::string input_filename;
  if (command_line.search(2, "--inputfile", "-i")) {
    input_filename = command_line.next(input_filename);
    field_parser.parse_input_file(input_filename, "#", "\n", " \t\n");
  } else {
    field_parser = command_line;
  }

  std::string stage = "";
  if (command_line.search(2, "--stage", "-stage")) {
    stage = command_line.next(stage);
  } else {
    homemade_error_msg("[PH]ERROR! missing -stage <setup_mass|Afree|Bfree|coupling|pre_Alink|Alink|pre_Blink|Blink>");
  }

  carl::feti_loop_dyn_params input_params;
  get_input_params(field_parser, input_params);

  if (input_params.coupling_scheme != carl::CouplingScheme::COUPLING_PH)
    homemade_error_msg("[PH]ERROR! CArl_loop_dyn_PH requires 'CouplingScheme PH' in the input file.");

  carl::FETI_Dyn_Operations Dyn_op(WorldComm,
      input_params.scratch_folder_path, input_params.result_folder_path);

  const int m = input_params.inner_loop_times;
  const std::string prog_free = input_params.scratch_folder_path + "/iteration_progression.txt";
  const std::string prog_link = input_params.scratch_folder_path + "/ph_link_progression.txt";
  const std::string mass_A    = input_params.scratch_folder_path + "/ph_mass_A.petscmat";

  // ======================================================================
  if (stage == "setup_mass")
  {
    print_stage(rank, stage, "recovering M_A; clearing Time-PH state (Lambda^0, link history)");
    Dyn_op.ph_recover_mass_matrix(&input_params.matrix_A,
        &input_params.newmark_A, mass_A);
    // G_A = C_A C_A^T is only needed by the legacy S_j predictor
    if (input_params.bPHImbalance)
      Dyn_op.ph_build_gram_matrix(&input_params.matrix_A, Dyn_op.m_ph_gram_A);
    Dyn_op.ph_reset_time_ph_state();

    // the link sub-cycle gets its own counter
    carl::feti_loop_dyn_iteration_progression_params p;
    p.inner_loop_progression = 0;
    p.outer_loop_progression = 0;
    if (rank == 0) carl::print_input_params(prog_link, p);
  }
  // ======================================================================
  else if (stage == "Afree")
  {
    print_stage(rank, stage, "free state of A at t_m, then the unbalanced free "
                             "interface reactions S_1..S_m");

    Dyn_op.Newmark_speed_free(&input_params.newmark_A, &Dyn_op.vector_A);
    Dyn_op.Newmark_displacement_free(&input_params.newmark_A, &Dyn_op.vector_A);

    // eq. 33 at every intermediate instant.  S_m must come out ~0; it is the
    // cheapest check that A's free solve, the recovered mass matrix and the
    // interpolation all agree, so it is computed even when the term is not
    // applied to B.
    if (input_params.bPHImbalance)
      for (int j = 1; j <= m; ++j)
        Dyn_op.ph_free_imbalance(j, m, mass_A, &input_params.matrix_A, &Dyn_op.vector_A);

    // B's free rhs for the first sub-step was built by the previous coarse step
    // (or by the setup) without A's contribution.  See PHImbalance in
    // carl_loop_dyn_input_parser.cpp: CArl's C_A is the Arlequin coupling
    // operator, not PH's boolean selection matrix, so C_A applied to a force
    // residual is off by orders of magnitude.  Off by default.
    if (input_params.bPHImbalance)
      Dyn_op.ph_add_imbalance_to_B_rhs(1, m, &input_params.matrix_B, &Dyn_op.vector_B);

    // reset the link counter for this coarse step
    carl::feti_loop_dyn_iteration_progression_params p;
    read_progression(prog_free, p);
    carl::feti_loop_dyn_iteration_progression_params pl;
    pl.inner_loop_progression = 0;
    pl.outer_loop_progression = p.outer_loop_progression;
    if (rank == 0) carl::print_input_params(prog_link, pl);
  }
  // ======================================================================
  else if (stage == "Bfree")
  {
    carl::feti_loop_dyn_iteration_progression_params p;
    read_progression(prog_free, p);
    const int j = p.inner_loop_progression + 1;

    print_stage(rank, stage, "free sub-step " + std::to_string(j) + "/" + std::to_string(m));

    Dyn_op.Newmark_speed_free(&input_params.newmark_B, &Dyn_op.vector_B);
    Dyn_op.Newmark_displacement_free(&input_params.newmark_B, &Dyn_op.vector_B);

    // park V_j: the interface solve sits between the free and link sub-cycles
    Dyn_op.ph_save_B_free_state(j, &Dyn_op.vector_B);

    // inside the free sub-cycle the predictor is based on the previous FREE state
    Dyn_op.ph_advance_B_free(&Dyn_op.vector_B);

    const int index = p.inner_loop_progression
                    + p.outer_loop_progression * m + 1;
    if (j < m)
    {
      Dyn_op.prepare_B_next_force(&Dyn_op.vector_B, index,
          input_params.force_prepare_method, input_params.force_prepare_params,
          input_params.newmark_B.deltat);
      Dyn_op.rhs_free(&input_params.newmark_B, &Dyn_op.vector_B, &input_params.matrix_B);
      if (input_params.bPHImbalance)
        Dyn_op.ph_add_imbalance_to_B_rhs(j + 1, m, &input_params.matrix_B, &Dyn_op.vector_B);
      if (input_params.bPHLambda0)
        Dyn_op.ph_add_lambda0_to_B_rhs(j + 1, m, &input_params.matrix_B, &Dyn_op.vector_B);
    }

    p.inner_loop_progression = j;
    if (rank == 0) carl::print_input_params(prog_free, p);
  }
  // ======================================================================
  else if (stage == "coupling")
  {
    print_stage(rank, stage, "interface right-hand side on velocities at t_m (eq. 52)");
    Dyn_op.ph_rhs_interpolation_velocity(input_params.matrix_A.coupling,
                                         input_params.matrix_B.coupling);
  }
  // ======================================================================
  else if (stage == "pre_Alink")
  {
    print_stage(rank, stage, "rhs_A_link = +- C_A^T Lambda_m");
    Dyn_op.rhs_link(&Dyn_op.vector_A, Dyn_op.m_coupling_vector, &input_params.matrix_A);
  }
  // ======================================================================
  else if (stage == "Alink")
  {
    print_stage(rank, stage, "A <- free + link, commit the coarse step");

    Dyn_op.Newmark_speed_link(&input_params.newmark_A, &Dyn_op.vector_A);
    Dyn_op.Newmark_displacement_link(&input_params.newmark_A, &Dyn_op.vector_A);
    Dyn_op.add_free_link(&Dyn_op.vector_A);

    carl::feti_loop_dyn_iteration_progression_params p;
    read_progression(prog_free, p);
    const int index = p.outer_loop_progression * m + m;

    if (index % (input_params.result_times_A * m) == 0)
      Dyn_op.output_A_result(index);
    else if (rank == 0)
      std::cout << "   (ResultTimeA: no output at index " << index << ")" << std::endl;

    Dyn_op.move_to_prev_A();
    Dyn_op.delete_A_this_vector();

    // after the last coarse step there is no next load to prepare (it would
    // ask the time series for t_end + dT_A)
    if (p.outer_loop_progression + 1 < input_params.outer_loop_times)
    {
      Dyn_op.prepare_A_next_force(&Dyn_op.vector_A, index, m,
          input_params.force_prepare_method, input_params.force_prepare_params,
          input_params.newmark_B.deltat);
      Dyn_op.rhs_free(&input_params.newmark_A, &Dyn_op.vector_A, &input_params.matrix_A);
    }
    else if (rank == 0)
      std::cout << "   last coarse step: next load of A not prepared" << std::endl;

    p.outer_loop_progression = p.outer_loop_progression + 1;
    p.inner_loop_progression = 0;
    if (rank == 0) carl::print_input_params(prog_free, p);
  }
  // ======================================================================
  //  Time-PH linked sub-cycle of B, in process.  B's m linked sub-steps are
  //  real Newmark steps (stiffness and damping in the rhs) loaded by the ramp
  //  s_B (j/m) C_B^T Lambda^m, so that the correction matches the exact H.
  //  Solves Mtilde_B itself (it is on disk for a libMesh B): 1 launch instead
  //  of 3m.  SEM3D has to go through pre_Blink / ext solver / Blink instead.
  else if (stage == "Blink_exact")
  {
    carl::feti_loop_dyn_iteration_progression_params pl;
    read_progression(prog_link, pl);
    print_stage(rank, stage, "linked sub-cycle of B, j = 1.." + std::to_string(m)
                + " (full Newmark, ramp s_B (j/m) C_B^T Lambda^m)");

    Dyn_op.ph_B_link_subcycle_inprocess(m, pl.outer_loop_progression,
        input_params.result_times_B, &input_params.newmark_B,
        &input_params.matrix_B, &Dyn_op.vector_B);

    const int index = pl.outer_loop_progression * m + m;
    Dyn_op.ph_report_corrected_gap(pl.outer_loop_progression + 1,
        input_params.matrix_A.coupling, input_params.matrix_B.coupling);
    Dyn_op.ph_save_lambda0();
    Dyn_op.ph_commit_B_state(&Dyn_op.vector_B);
    Dyn_op.delete_B_this_vector();
    Dyn_op.delete_coupling_vector();
    if (pl.outer_loop_progression + 1 < input_params.outer_loop_times)
    {
      Dyn_op.prepare_B_next_force(&Dyn_op.vector_B, index,
          input_params.force_prepare_method, input_params.force_prepare_params,
          input_params.newmark_B.deltat);
      Dyn_op.rhs_free(&input_params.newmark_B, &Dyn_op.vector_B, &input_params.matrix_B);
      if (input_params.bPHLambda0)
        Dyn_op.ph_add_lambda0_to_B_rhs(1, m, &input_params.matrix_B, &Dyn_op.vector_B);
    }

    pl.inner_loop_progression = m;
    pl.outer_loop_progression = pl.outer_loop_progression + 1;
    if (rank == 0) carl::print_input_params(prog_link, pl);
  }
  // ======================================================================
  else if (stage == "pre_Blink_unit" || stage == "Blink_all")
  {
    homemade_error_msg("[PH]ERROR! the fused link stages scaled one Mtilde_B solve by j/m, "
        "i.e. dropped B's stiffness over the sub-cycle (Impulse).  Use -stage Blink_exact "
        "(libMesh B) or pre_Blink/Blink (external B).");
  }
  // ======================================================================
  else if (stage == "pre_Blink")
  {
    carl::feti_loop_dyn_iteration_progression_params pl;
    read_progression(prog_link, pl);
    const int j = pl.inner_loop_progression + 1;

    print_stage(rank, stage, "rhs_B_link = s_B (" + std::to_string(j) + "/"
                + std::to_string(m) + ") C_B^T Lambda^m - K W_pred - D Wdot_pred");
    Dyn_op.ph_B_link_rhs(j, m, &input_params.newmark_B,
        &input_params.matrix_B, &Dyn_op.vector_B);
  }
  // ======================================================================
  else if (stage == "Blink")
  {
    carl::feti_loop_dyn_iteration_progression_params pl;
    read_progression(prog_link, pl);
    const int j = pl.inner_loop_progression + 1;

    print_stage(rank, stage, "link sub-step " + std::to_string(j) + "/" + std::to_string(m)
                + ", then U_j = V_j + W_j");

    Dyn_op.ph_B_link_correct(j, m, &input_params.newmark_B, &Dyn_op.vector_B);

    // bring V_j back and superpose
    Dyn_op.ph_load_B_free_state(j, &Dyn_op.vector_B);
    Dyn_op.add_free_link(&Dyn_op.vector_B);

    const int index = pl.outer_loop_progression * m + j;
    if (index % input_params.result_times_B == 0)
      Dyn_op.output_B_result(index);
    else if (rank == 0)
      std::cout << "   (ResultTimeB: no output at index " << index << ")" << std::endl;

    if (j == m)
    {
      // the corrected state at t_m is where the next coarse step starts from
      Dyn_op.ph_report_corrected_gap(pl.outer_loop_progression + 1,
          input_params.matrix_A.coupling, input_params.matrix_B.coupling);
      Dyn_op.ph_save_lambda0();
      Dyn_op.ph_commit_B_state(&Dyn_op.vector_B);
      Dyn_op.delete_B_this_vector();
      Dyn_op.delete_coupling_vector();
      if (pl.outer_loop_progression + 1 < input_params.outer_loop_times)
      {
        Dyn_op.prepare_B_next_force(&Dyn_op.vector_B, index,
            input_params.force_prepare_method, input_params.force_prepare_params,
            input_params.newmark_B.deltat);
        // the S_1 term of the NEXT coarse step is added by the next Afree
        Dyn_op.rhs_free(&input_params.newmark_B, &Dyn_op.vector_B, &input_params.matrix_B);
        if (input_params.bPHLambda0)
          Dyn_op.ph_add_lambda0_to_B_rhs(1, m, &input_params.matrix_B, &Dyn_op.vector_B);
      }
    }

    pl.inner_loop_progression = j;
    if (rank == 0) carl::print_input_params(prog_link, pl);
  }
  // ======================================================================
  else
  {
    homemade_error_msg("[PH]ERROR! unknown -stage '" + stage + "'");
  }

  return 0;
}
