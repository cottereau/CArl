/*
 * FETI_dyn_operations_PH.cpp
 *
 *  The Prakash & Hjelmstad multi-time-step coupling operations.
 *
 *  A. Prakash and K. D. Hjelmstad, "A FETI-based multi-time-step coupling
 *  method for Newmark schemes in structural dynamics", Int. J. Numer. Meth.
 *  Engng 2004; 61:2183-2204.  Equation numbers below refer to that paper.
 *
 *  What differs from the Gravouil & Combescure scheme already in CArl:
 *
 *   - continuity is imposed on VELOCITIES and only at the end of the coarse
 *     step (eq. 25), so the interface problem is solved ONCE per coarse step
 *     instead of m times;
 *   - during its m sub-steps, subdomain B is driven by S_j, the amount by which
 *     subdomain A is out of equilibrium under external forces alone at the
 *     interpolated intermediate instants (eq. 33, 41);
 *   - the interface reaction felt by B is ramped linearly over the coarse step,
 *     Lambda_j = S_j + (j/m) Lambda_m (eq. 40);
 *   - the scheme is energy preserving for any m, whereas GC dissipates.
 */

#include "FETI_dyn_operations.h"

namespace carl
{

// ---------------------------------------------------------------------------
//  M = Mtilde - beta dt^2 K - gamma dt C
//
//  S_j involves the true mass matrix, but CArl's dynamic assembler only writes
//  Mtilde (into "<base>_sys_mat.petscmat", despite the name), K and C.  Rather
//  than touch the assembler we recover M from the three of them, which is exact
//  because Mtilde is assembled as M + beta dt^2 K + gamma dt C.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_recover_mass_matrix(carl::DynSystemMatrixPath* matrices,
    carl::NewmarkParams* newmark_params,
    const std::string& mass_output_path)
{
  Mat mass_tilde, stiffness, damping;

  MatCreate(m_comm.get(), &mass_tilde);
  MatCreate(m_comm.get(), &stiffness);
  MatCreate(m_comm.get(), &damping);

  carl::read_PETSC_matrix(mass_tilde, matrices->mass_tilde, m_comm.get());
  carl::read_PETSC_matrix(stiffness,  matrices->stiffness,  m_comm.get());
  carl::read_PETSC_matrix(damping,    matrices->damping,    m_comm.get());

  const PetscScalar bdt2 = -newmark_params->beta  * newmark_params->deltat
                                                  * newmark_params->deltat;
  const PetscScalar gdt  = -newmark_params->gamma * newmark_params->deltat;

  // Mtilde and K/C come from the same element loop, so they share a nonzero
  // pattern; DIFFERENT_NONZERO_PATTERN is still the safe choice here because
  // the Dirichlet constraints are applied to them separately.
  MatAXPY(mass_tilde, bdt2, stiffness, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(mass_tilde, gdt,  damping,   DIFFERENT_NONZERO_PATTERN);

  carl::write_PETSC_matrix(mass_tilde, mass_output_path, 0, m_comm.get(), 1);

  if (m_comm.rank() == 0)
    std::cout << " [PH] recovered M = Mtilde - " << -bdt2 << " K - " << -gdt
              << " C  ->  " << mass_output_path << std::endl;

  MatDestroy(&mass_tilde);
  MatDestroy(&stiffness);
  MatDestroy(&damping);
}


// ---------------------------------------------------------------------------
//  G_A = C_A C_A^T, the mediator-space Gram matrix of the Arlequin coupling
//  operator.
//
//  This is the one structural difference between PH's FETI setting and CArl's
//  Arlequin setting.  PH's C^k is Boolean - it selects interface dofs - so
//  C_A C_A^T = I (their eq. 36) and premultiplying A's intermediate equilibrium
//  by C_A yields Lambda_j directly.  CArl's C^k is the coupling operator
//  kappa (e^2 int grad u : grad v + int u . v), which maps a model space onto
//  the mediator space and is emphatically not an identity on it, so the same
//  step has to go through G_A:
//
//      G_A Lambda_j = C_A ( P_j - M_A Uddot_j - K_A U_j )
//   => Lambda_j     = G_A^-1 S_j~ + (j/m) Lambda_m
//
//  with S_j~ = C_A ( P_j - M_A Vddot_j - K_A V_j ) the same expression as PH's
//  eq. 33.  Without the G_A^-1 the result is off by the square of the coupling
//  operator's scale - with kappa = 1.62e8 and e = 2.5 that is about nine orders
//  of magnitude, and B's sub-cycle gets an impulsive kick at the first
//  intermediate step of every coarse step.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_build_gram_matrix(carl::DynSystemMatrixPath* matrices_A,
    const std::string& gram_output_path)
{
  Mat coupling_A, gram;
  MatCreate(m_comm.get(), &coupling_A);
  carl::read_PETSC_matrix(coupling_A, matrices_A->coupling, m_comm.get());

  // G_A = C_A * C_A^T
  MatMatTransposeMult(coupling_A, coupling_A, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &gram);

  carl::write_PETSC_matrix(gram, gram_output_path, 0, m_comm.get(), 1);

  if (m_comm.rank() == 0)
  {
    PetscInt M_rows, N_cols;
    MatGetSize(gram, &M_rows, &N_cols);
    std::cout << " [PH] G_A = C_A C_A^T : " << M_rows << " x " << N_cols
              << "  ->  " << gram_output_path << std::endl;
  }

  MatDestroy(&coupling_A);
  MatDestroy(&gram);
}


// ---------------------------------------------------------------------------
//  eq. 30:  V^A_j = (1 - j/m) U^A_0 + (j/m) V^A_m
//
//  Note the asymmetry with GC's interpolate_A_disp(), which interpolates
//  between the PREVIOUS FREE state and this free state.  PH interpolates
//  between the previous CONVERGED state (prev_acc / prev_disp) and this FREE
//  state (this_acc_free / this_disp_free), which is what makes S_m vanish.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_interpolate_A_free_state(int jjj, int m)
{
  const double w = (double) jjj / (double) m;

  Vec prev_vec, this_vec;
  VecCreate(m_comm.get(), &prev_vec);
  VecCreate(m_comm.get(), &this_vec);

  // --- acceleration
  carl::read_PETSC_vector(this_vec, vector_A.this_acc_free, m_comm.get());
  std::FILE* fh = fopen(vector_A.prev_acc.c_str(), "r");
  if (fh != NULL)
  {
    fclose(fh);
    carl::read_PETSC_vector(prev_vec, vector_A.prev_acc, m_comm.get());
    // this = w * this + (1-w) * prev
    VecAXPBY(this_vec, 1.0 - w, w, prev_vec);
  }
  else
  {
    VecScale(this_vec, w);
  }
  carl::write_PETSC_vector(this_vec, vector_A.ph_inter_acc, 0, m_comm.get(), 1);

  // --- displacement
  carl::read_PETSC_vector(this_vec, vector_A.this_disp_free, m_comm.get());
  fh = fopen(vector_A.prev_disp.c_str(), "r");
  if (fh != NULL)
  {
    fclose(fh);
    carl::read_PETSC_vector(prev_vec, vector_A.prev_disp, m_comm.get());
    VecAXPBY(this_vec, 1.0 - w, w, prev_vec);
  }
  else
  {
    VecScale(this_vec, w);
  }
  carl::write_PETSC_vector(this_vec, vector_A.ph_inter_disp, 0, m_comm.get(), 1);

  VecDestroy(&prev_vec);
  VecDestroy(&this_vec);
}


// ---------------------------------------------------------------------------
//  eq. 33:  S_j = C^A ( P^A_j - M^A Vddot^A_j - K^A V^A_j )
//
//  S_j is a mediator-space vector (length L).  S_m = 0 by construction, since
//  at j = m the interpolated state IS the free state, which satisfies A's free
//  equation of motion exactly.
//
//  P^A_j is taken as the linear interpolation of A's external force between t_0
//  and t_m, consistently with eq. 30-32.  For a force sampled at the coarse
//  step this is the only information available; the error is second order in dT
//  and vanishes for a force that is linear over the coarse step.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_free_imbalance(int jjj, int m,
    const std::string& mass_A_path,
    carl::DynSystemMatrixPath* matrices_A,
    carl::DynSystemVectorPath* vectors_A)
{
  this->ph_interpolate_A_free_state(jjj, m);

  Mat mass, stiffness, coupling;
  Vec acc, disp, force, residual, imbalance;
  PetscInt M_rows, N_cols, Nvec;

  MatCreate(m_comm.get(), &mass);
  MatCreate(m_comm.get(), &stiffness);
  MatCreate(m_comm.get(), &coupling);
  VecCreate(m_comm.get(), &acc);
  VecCreate(m_comm.get(), &disp);
  VecCreate(m_comm.get(), &force);
  VecCreate(m_comm.get(), &residual);
  VecCreate(m_comm.get(), &imbalance);

  carl::read_PETSC_matrix(mass,      mass_A_path,            m_comm.get());
  carl::read_PETSC_matrix(stiffness, matrices_A->stiffness,  m_comm.get());
  carl::read_PETSC_matrix(coupling,  matrices_A->coupling,   m_comm.get());

  carl::read_PETSC_vector(acc,  vector_A.ph_inter_acc,  m_comm.get());
  carl::read_PETSC_vector(disp, vector_A.ph_inter_disp, m_comm.get());

  MatGetSize(stiffness, &M_rows, &N_cols);
  VecGetSize(disp, &Nvec);
  if (Nvec != N_cols)
    homemade_error_msg("[PH]Matrix dimension doesn't match in ph_free_imbalance!");

  VecSetSizes(residual, PETSC_DECIDE, M_rows);
  VecSetFromOptions(residual);

  // residual = - M Vddot_j - K V_j
  MatMult(mass, acc, residual);
  MatMultAdd(stiffness, disp, residual, residual);
  VecScale(residual, -1.0);

  // residual += P^A_j, interpolated the same way as the state
  const double w = (double) jjj / (double) m;
  std::FILE* fh = fopen((vectors_A->next_force).c_str(), "r");
  if (fh != NULL)
  {
    fclose(fh);
    carl::read_PETSC_vector(force, vectors_A->next_force, m_comm.get());
    VecAXPY(residual, w, force);
  }
  fh = fopen((vectors_A->this_force).c_str(), "r");
  if (fh != NULL)
  {
    fclose(fh);
    carl::read_PETSC_vector(force, vectors_A->this_force, m_comm.get());
    VecAXPY(residual, 1.0 - w, force);
  }

  // S_j~ = C^A residual   (mediator space, but NOT yet a multiplier)
  PetscInt Cm, Cn;
  MatGetSize(coupling, &Cm, &Cn);
  VecSetSizes(imbalance, PETSC_DECIDE, Cm);
  VecSetFromOptions(imbalance);
  MatMult(coupling, residual, imbalance);

  PetscReal nrm_raw;
  VecNorm(imbalance, NORM_2, &nrm_raw);

  // Lambda^S_j = G_A^-1 S_j~ : the Arlequin replacement for PH's eq. 36
  // identity C_A C_A^T = I.  G_A is symmetric positive definite (C_A has full
  // row rank on the mediator space), so CG with Jacobi is enough; it is the
  // same matrix at every sub-step, so one KSP serves all of them.
  Mat gram;
  Vec lambda_S;
  KSP ksp;
  MatCreate(m_comm.get(), &gram);
  carl::read_PETSC_matrix(gram, m_ph_gram_A, m_comm.get());
  VecDuplicate(imbalance, &lambda_S);

  KSPCreate(m_comm.get(), &ksp);
  KSPSetOperators(ksp, gram, gram);
  KSPSetType(ksp, KSPCG);
  KSPSetTolerances(ksp, 1e-12, PETSC_DEFAULT, PETSC_DEFAULT, 5000);
  KSPSetFromOptions(ksp);
  KSPSolve(ksp, imbalance, lambda_S);

  KSPConvergedReason reason;
  KSPGetConvergedReason(ksp, &reason);
  if (reason < 0 && m_comm.rank() == 0)
    std::cout << " [PH] WARNING: G_A solve did not converge at sub-step "
              << jjj << " (reason " << reason << ")" << std::endl;

  const std::string out = vector_A.ph_imbalance_base + "_"
                        + std::to_string(jjj) + ".petscvec";
  carl::write_PETSC_vector(lambda_S, out, 0, m_comm.get(), 1);

  // VecNorm is COLLECTIVE: every rank must enter it, so it cannot sit inside a
  // rank-0 guard - that deadlocks for np > 1 while working fine serially.
  PetscReal nrm;
  PetscInt its;
  VecNorm(lambda_S, NORM_2, &nrm);
  KSPGetIterationNumber(ksp, &its);
  if (m_comm.rank() == 0)
  {
    std::cout << " [PH] S_" << jjj << ": ||C_A r||_2 = " << nrm_raw
              << " -> ||G_A^-1 C_A r||_2 = " << nrm
              << "  (" << its << " CG its)"
              << (jjj == m ? "   <- must be ~0" : "") << std::endl;
  }

  MatDestroy(&gram);
  VecDestroy(&lambda_S);
  KSPDestroy(&ksp);

  MatDestroy(&mass);
  MatDestroy(&stiffness);
  MatDestroy(&coupling);
  VecDestroy(&acc);
  VecDestroy(&disp);
  VecDestroy(&force);
  VecDestroy(&residual);
  VecDestroy(&imbalance);
}


// ---------------------------------------------------------------------------
//  eq. 41/48:  rhs^B_{j,free} -= (C^B)^T S_j
//
//  This is the whole of PH's cleverness: B feels subdomain A during its
//  sub-cycle through a force that is already known, so no interface problem has
//  to be solved at the intermediate steps.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_add_imbalance_to_B_rhs(int jjj, int m,
    carl::DynSystemMatrixPath* matrices_B,
    carl::DynSystemVectorPath* vectors_B)
{
  const std::string S_path = vector_A.ph_imbalance_base + "_"
                           + std::to_string(jjj) + ".petscvec";

  std::FILE* fh = fopen(S_path.c_str(), "r");
  if (fh == NULL)
  {
    if (m_comm.rank() == 0)
      std::cout << " [PH] no imbalance file " << S_path
                << " - leaving B's free rhs untouched" << std::endl;
    return;
  }
  fclose(fh);

  Mat coupling_B;
  Vec imbalance, nodal, rhs;
  PetscInt Cm, Cn, Nvec;

  MatCreate(m_comm.get(), &coupling_B);
  VecCreate(m_comm.get(), &imbalance);
  VecCreate(m_comm.get(), &nodal);
  VecCreate(m_comm.get(), &rhs);

  carl::read_PETSC_matrix(coupling_B, matrices_B->coupling, m_comm.get());
  carl::read_PETSC_vector(imbalance,  S_path,               m_comm.get());
  carl::read_PETSC_vector(rhs,        vectors_B->rhs_free,  m_comm.get());

  MatGetSize(coupling_B, &Cm, &Cn);
  VecGetSize(imbalance, &Nvec);
  if (Nvec != Cm)
    homemade_error_msg("[PH]Imbalance vector does not live on the mediator space!");

  VecSetSizes(nodal, PETSC_DECIDE, Cn);
  VecSetFromOptions(nodal);
  MatMultTranspose(coupling_B, imbalance, nodal);

  // CArl carries the FETI sign of each subdomain in coupling_sign
  VecAXPY(rhs, -1.0 * vectors_B->coupling_sign, nodal);

  carl::write_PETSC_vector(rhs, vectors_B->rhs_free, 0, m_comm.get(), 1);

  MatDestroy(&coupling_B);
  VecDestroy(&imbalance);
  VecDestroy(&nodal);
  VecDestroy(&rhs);
}


// ---------------------------------------------------------------------------
//  eq. 52:  H Lambda_m = C^A Vdot^A_m + C^B Vdot^B_m
//
//  Velocities, at the end of the coarse step, and no interpolation of A: the
//  whole point of PH is that this is imposed once, at t_m.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_rhs_interpolation_velocity(
    std::string& coupling_matrix_A_path,
    std::string& coupling_matrix_B_path)
{
  Mat coupling_A, coupling_B;
  Vec speed_A, speed_B, result_A, result_B;
  PetscInt Cm, Cn, Nvec;

  MatCreate(m_comm.get(), &coupling_A);
  MatCreate(m_comm.get(), &coupling_B);
  VecCreate(m_comm.get(), &speed_A);
  VecCreate(m_comm.get(), &speed_B);
  VecCreate(m_comm.get(), &result_A);
  VecCreate(m_comm.get(), &result_B);

  carl::read_PETSC_vector(speed_A, vector_A.this_speed_free, m_comm.get());
  carl::read_PETSC_vector(speed_B, vector_B.this_speed_free, m_comm.get());
  carl::read_PETSC_matrix(coupling_A, coupling_matrix_A_path, m_comm.get());
  carl::read_PETSC_matrix(coupling_B, coupling_matrix_B_path, m_comm.get());

  MatGetSize(coupling_A, &Cm, &Cn);
  VecGetSize(speed_A, &Nvec);
  if (Nvec != Cn)
    homemade_error_msg("[PH]Matrix dimension doesn't match in ph_rhs_interpolation_velocity!");

  VecSetSizes(result_A, PETSC_DECIDE, Cm); VecSetFromOptions(result_A);
  VecSetSizes(result_B, PETSC_DECIDE, Cm); VecSetFromOptions(result_B);

  MatMult(coupling_A, speed_A, result_A);
  MatMult(coupling_B, speed_B, result_B);

  // CArl's convention: the residual is the difference, the subdomain signs are
  // carried by coupling_sign when the link right-hand sides are built.
  VecAYPX(result_B, -1.0, result_A);

  carl::write_PETSC_vector(result_B, m_rhs_interpolation, 0, m_comm.get(), 1);

  // VecNorm is COLLECTIVE - see the note above; this exact line, guarded, is
  // what deadlocked -stage coupling at np = 16 while exiting in 6 s at np = 1.
  PetscReal gap;
  VecNorm(result_B, NORM_2, &gap);
  if (m_comm.rank() == 0)
    std::cout << " [PH] interface velocity gap || C_A Vdot_A - C_B Vdot_B ||_2 = "
              << gap << std::endl;

  MatDestroy(&coupling_A);
  MatDestroy(&coupling_B);
  VecDestroy(&speed_A);
  VecDestroy(&speed_B);
  VecDestroy(&result_A);
  VecDestroy(&result_B);
}


// ---------------------------------------------------------------------------
//  eq. 53:  rhs^B_{j,link} = +- (j/m) (C^B)^T Lambda_m
//
//  The ramp is what makes the B block of H the (m+1)/2 sum rather than a single
//  impulse, and what keeps the scheme energy preserving.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_rhs_link_ramped(int jjj, int m,
    carl::DynSystemVectorPath* vectors,
    std::string coupling_vector_path,
    carl::DynSystemMatrixPath* matrices)
{
  Mat coupling_matrix;
  Vec interface_vector, result;
  PetscInt Cm, Cn, Nvec;

  MatCreate(m_comm.get(), &coupling_matrix);
  VecCreate(m_comm.get(), &interface_vector);
  VecCreate(m_comm.get(), &result);

  carl::read_PETSC_matrix(coupling_matrix, matrices->coupling, m_comm.get());
  carl::read_PETSC_vector(interface_vector, coupling_vector_path, m_comm.get());

  MatGetSize(coupling_matrix, &Cm, &Cn);
  VecGetSize(interface_vector, &Nvec);
  if (Nvec != Cm)
    homemade_error_msg("[PH]Matrix dimension doesn't match between coupling matrix and coupling vector!");

  VecSetSizes(result, PETSC_DECIDE, Cn);
  VecSetFromOptions(result);

  MatMultTranspose(coupling_matrix, interface_vector, result);
  VecScale(result, vectors->coupling_sign * ((double) jjj / (double) m));

  carl::write_PETSC_vector(result, vectors->rhs_link, 0, m_comm.get(), 1);

  MatDestroy(&coupling_matrix);
  VecDestroy(&interface_vector);
  VecDestroy(&result);
}


// ---------------------------------------------------------------------------
//  B's free state has to survive the interface solve that sits between its free
//  and its link sub-cycle, so it is parked on disk per sub-step.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_save_B_free_state(int jjj,
    carl::DynSystemVectorPath* vectors)
{
  const std::string sfx = std::to_string(jjj) + ".petscvec";
  this->copy_PETSC_vector(vectors->this_acc_free,   vectors->ph_free_acc_base   + sfx);
  this->copy_PETSC_vector(vectors->this_speed_free, vectors->ph_free_speed_base + sfx);
  this->copy_PETSC_vector(vectors->this_disp_free,  vectors->ph_free_disp_base  + sfx);
}

void FETI_Dyn_Operations::ph_load_B_free_state(int jjj,
    carl::DynSystemVectorPath* vectors)
{
  const std::string sfx = std::to_string(jjj) + ".petscvec";
  this->copy_PETSC_vector(vectors->ph_free_acc_base   + sfx, vectors->this_acc_free);
  this->copy_PETSC_vector(vectors->ph_free_speed_base + sfx, vectors->this_speed_free);
  this->copy_PETSC_vector(vectors->ph_free_disp_base  + sfx, vectors->this_disp_free);
}

}
