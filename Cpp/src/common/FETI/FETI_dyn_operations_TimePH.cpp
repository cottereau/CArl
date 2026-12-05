/*
 * FETI_dyn_operations_TimePH.cpp
 *
 *  Time-PH operations, aligned with R. Cottereau's branch romain-Time-PH-clean
 *  (README_Time_PH.md, sec. 2).  Notation:
 *
 *    signs          s_A = -1 , s_B = +1          (vector_X.coupling_sign)
 *    multiplier     Lambda^j = (1 - theta_j) Lambda^0 + theta_j Lambda^m ,
 *                   theta_j = j/m, Lambda^0 = Lambda^m of the previous step
 *    FREE   A : one step dT, physical load only
 *           B : m steps dt, physical load + s_B (1 - theta_j) C_B^T Lambda^0
 *    r      = C_A Vdot_A - C_B Vdot_B                          (at t_m)
 *    H_PH Lambda^m = r ,  H_PH = C_A R_A C_A^T + C_B R_B C_B^T  (exact Schur)
 *    LINKED from rest:
 *           A : one step, s_A C_A^T Lambda^m
 *           B : m FULL Newmark steps (stiffness and damping included),
 *               s_B theta_j C_B^T Lambda^m
 *    CORRECT  U = V + W  on (u, v, a), the sign being carried by s_X.
 *
 *  Two differences with what this driver did before (PH paper, eq. 33-53):
 *    - the S_j / G_A^-1 term is replaced by the (1 - theta_j) Lambda^0 term;
 *    - B's linked sub-cycle is a real Newmark run (predictor with the previous
 *      link acceleration, -K W_pred - D Wdot_pred in the rhs).  The old
 *      ph_accumulate_B_link() dropped both, i.e. it integrated M a = f only,
 *      which is the "Impulse" approximation and cannot match an exact H.
 */

#include "FETI_dyn_operations.h"

namespace carl
{

namespace
{
  bool file_exists(const std::string& p)
  {
    std::FILE* fh = std::fopen(p.c_str(), "r");
    if (fh == NULL) return false;
    std::fclose(fh);
    return true;
  }
}

std::string FETI_Dyn_Operations::ph_lambda0_path() const
{
  return m_scratch_folder_path + "/ph_lambda0.petscvec";
}

std::string FETI_Dyn_Operations::ph_B_link_acc_prev_path() const
{
  return m_scratch_folder_path + "/ph_Blink_acc_prev.petscvec";
}

// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_reset_time_ph_state()
{
  if (m_comm.rank() == 0)
  {
    std::remove(ph_lambda0_path().c_str());
    std::remove(ph_B_link_acc_prev_path().c_str());
    std::remove((m_scratch_folder_path + "/ph_gap.dat").c_str());
  }
  m_comm.barrier();
}

// ---------------------------------------------------------------------------
//  Lambda^m of this coarse step becomes Lambda^0 of the next one.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_save_lambda0()
{
  this->copy_PETSC_vector(m_coupling_vector, ph_lambda0_path());
}

// ---------------------------------------------------------------------------
//  rhs^B_{j,free} += s_B (1 - j/m) C_B^T Lambda^0
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_add_lambda0_to_B_rhs(int jjj, int m,
    carl::DynSystemMatrixPath* matrices_B,
    carl::DynSystemVectorPath* vectors_B)
{
  const double w = 1.0 - (double) jjj / (double) m;
  if (w == 0.0 || !file_exists(ph_lambda0_path()))
    return;

  Mat CB;
  Vec lam, nodal, rhs;
  PetscInt Cm, Cn, Nl;
  MatCreate(m_comm.get(), &CB);
  VecCreate(m_comm.get(), &lam);
  VecCreate(m_comm.get(), &nodal);
  VecCreate(m_comm.get(), &rhs);

  carl::read_PETSC_matrix(CB, matrices_B->coupling, m_comm.get());
  carl::read_PETSC_vector(lam, ph_lambda0_path(), m_comm.get());
  carl::read_PETSC_vector(rhs, vectors_B->rhs_free, m_comm.get());

  MatGetSize(CB, &Cm, &Cn);
  VecGetSize(lam, &Nl);
  if (Nl != Cm)
    homemade_error_msg("[Time-PH] Lambda^0 does not live on the mediator space!");

  VecSetSizes(nodal, PETSC_DECIDE, Cn);
  VecSetFromOptions(nodal);
  MatMultTranspose(CB, lam, nodal);
  VecAXPY(rhs, vectors_B->coupling_sign * w, nodal);

  carl::write_PETSC_vector(rhs, vectors_B->rhs_free, 0, m_comm.get(), 1);

  MatDestroy(&CB);
  VecDestroy(&lam);
  VecDestroy(&nodal);
  VecDestroy(&rhs);
}

// ---------------------------------------------------------------------------
//  rhs^B_{j,link} = s_B (j/m) C_B^T Lambda^m - K W_pred - D Wdot_pred
//
//  W_pred    = W_{j-1} + dt Wdot_{j-1} + (1/2 - beta) dt^2 Wddot_{j-1}
//  Wdot_pred = Wdot_{j-1} + (1 - gamma) dt Wddot_{j-1}
//  with the linked response at rest before j = 1.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_B_link_rhs(int jjj, int m,
    carl::NewmarkParams* nm,
    carl::DynSystemMatrixPath* matrices_B,
    carl::DynSystemVectorPath* vectors_B)
{
  Mat CB, K, D;
  Vec lam, rhs, Wp, Vp, Ap, tmp;
  PetscInt Cm, Cn;

  MatCreate(m_comm.get(), &CB);
  VecCreate(m_comm.get(), &lam);
  VecCreate(m_comm.get(), &rhs);
  carl::read_PETSC_matrix(CB, matrices_B->coupling, m_comm.get());
  carl::read_PETSC_vector(lam, m_coupling_vector, m_comm.get());
  MatGetSize(CB, &Cm, &Cn);
  VecSetSizes(rhs, PETSC_DECIDE, Cn);
  VecSetFromOptions(rhs);

  MatMultTranspose(CB, lam, rhs);
  VecScale(rhs, vectors_B->coupling_sign * ((double) jjj / (double) m));

  if (jjj > 1)
  {
    const double dt = nm->deltat;
    VecCreate(m_comm.get(), &Wp);
    VecCreate(m_comm.get(), &Vp);
    VecCreate(m_comm.get(), &Ap);
    carl::read_PETSC_vector(Wp, vectors_B->this_disp_link,  m_comm.get());
    carl::read_PETSC_vector(Vp, vectors_B->this_speed_link, m_comm.get());
    carl::read_PETSC_vector(Ap, ph_B_link_acc_prev_path(),  m_comm.get());

    VecAXPY(Wp, dt, Vp);
    VecAXPY(Wp, (0.5 - nm->beta) * dt * dt, Ap);
    VecAXPY(Vp, (1.0 - nm->gamma) * dt, Ap);

    VecDuplicate(rhs, &tmp);
    MatCreate(m_comm.get(), &K);
    carl::read_PETSC_matrix(K, matrices_B->stiffness, m_comm.get());
    MatMult(K, Wp, tmp);
    VecAXPY(rhs, -1.0, tmp);
    MatDestroy(&K);

    if (!matrices_B->damping.empty() && file_exists(matrices_B->damping))
    {
      MatCreate(m_comm.get(), &D);
      carl::read_PETSC_matrix(D, matrices_B->damping, m_comm.get());
      MatMult(D, Vp, tmp);
      VecAXPY(rhs, -1.0, tmp);
      MatDestroy(&D);
    }

    VecDestroy(&tmp);
    VecDestroy(&Wp);
    VecDestroy(&Vp);
    VecDestroy(&Ap);
  }

  carl::write_PETSC_vector(rhs, vectors_B->rhs_link, 0, m_comm.get(), 1);

  MatDestroy(&CB);
  VecDestroy(&lam);
  VecDestroy(&rhs);
}

// ---------------------------------------------------------------------------
//  Newmark corrector of B's linked response, from Wddot_j = this_acc_link:
//    W_j    = W_pred    + beta  dt^2 Wddot_j
//    Wdot_j = Wdot_pred + gamma dt   Wddot_j
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_B_link_correct(int jjj, int m,
    carl::NewmarkParams* nm,
    carl::DynSystemVectorPath* vectors_B)
{
  const double dt = nm->deltat;
  Vec A, W, V, Ap;
  VecCreate(m_comm.get(), &A);
  carl::read_PETSC_vector(A, vectors_B->this_acc_link, m_comm.get());

  if (jjj <= 1)
  {
    VecDuplicate(A, &W);  VecZeroEntries(W);
    VecDuplicate(A, &V);  VecZeroEntries(V);
  }
  else
  {
    VecCreate(m_comm.get(), &W);
    VecCreate(m_comm.get(), &V);
    VecCreate(m_comm.get(), &Ap);
    carl::read_PETSC_vector(W,  vectors_B->this_disp_link,  m_comm.get());
    carl::read_PETSC_vector(V,  vectors_B->this_speed_link, m_comm.get());
    carl::read_PETSC_vector(Ap, ph_B_link_acc_prev_path(),  m_comm.get());
    VecAXPY(W, dt, V);
    VecAXPY(W, (0.5 - nm->beta) * dt * dt, Ap);
    VecAXPY(V, (1.0 - nm->gamma) * dt, Ap);
    VecDestroy(&Ap);
  }
  VecAXPY(W, nm->beta * dt * dt, A);
  VecAXPY(V, nm->gamma * dt, A);

  carl::write_PETSC_vector(W, vectors_B->this_disp_link,  0, m_comm.get(), 1);
  carl::write_PETSC_vector(V, vectors_B->this_speed_link, 0, m_comm.get(), 1);
  carl::write_PETSC_vector(A, ph_B_link_acc_prev_path(),  0, m_comm.get(), 1);

  PetscReal nv;
  VecNorm(V, NORM_2, &nv);
  if (m_comm.rank() == 0)
    std::cout << " [Time-PH] B linked sub-step " << jjj << "/" << m
              << " : ||Wdot|| = " << nv << std::endl;

  VecDestroy(&A);
  VecDestroy(&W);
  VecDestroy(&V);
}

// ---------------------------------------------------------------------------
//  The whole linked sub-cycle of B in one process: rhs, Mtilde_B solve,
//  corrector, superposition with the parked free state, output.  For a
//  libMesh B whose Mtilde_B is on disk; SEM3D goes through pre_Blink/Blink.
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_B_link_subcycle_inprocess(int m, int outer,
    int result_times_B,
    carl::NewmarkParams* nm,
    carl::DynSystemMatrixPath* matrices_B,
    carl::DynSystemVectorPath* vectors_B)
{
  Mat Mt;
  KSP ksp;
  Vec rhs, a;
  MatCreate(m_comm.get(), &Mt);
  carl::read_PETSC_matrix(Mt, matrices_B->mass_tilde, m_comm.get());
  KSPCreate(m_comm.get(), &ksp);
  KSPSetOperators(ksp, Mt, Mt);
  KSPSetType(ksp, KSPCG);
  KSPSetTolerances(ksp, 1e-12, 1e-300, PETSC_DEFAULT, 10000);
  KSPSetFromOptions(ksp);

  for (int j = 1; j <= m; ++j)
  {
    this->ph_B_link_rhs(j, m, nm, matrices_B, vectors_B);

    VecCreate(m_comm.get(), &rhs);
    carl::read_PETSC_vector(rhs, vectors_B->rhs_link, m_comm.get());
    VecDuplicate(rhs, &a);
    KSPSolve(ksp, rhs, a);
    KSPConvergedReason reason;
    KSPGetConvergedReason(ksp, &reason);
    if (reason < 0)
      homemade_error_msg("[Time-PH] Mtilde_B solve diverged in the linked sub-cycle");
    carl::write_PETSC_vector(a, vectors_B->this_acc_link, 0, m_comm.get(), 1);
    VecDestroy(&rhs);
    VecDestroy(&a);

    this->ph_B_link_correct(j, m, nm, vectors_B);

    this->ph_load_B_free_state(j, vectors_B);
    this->add_free_link(vectors_B);

    const int index = outer * m + j;
    if (index % result_times_B == 0)
      this->output_B_result(index);
  }

  KSPDestroy(&ksp);
  MatDestroy(&Mt);
}

// ---------------------------------------------------------------------------
//  Velocity continuity AFTER the correction, at t_m:
//    || C_A Udot_A - C_B Udot_B ||  against  || C_A Udot_A ||
//  A's corrected state has already been moved to prev_* by Alink.  Appended
//  to <scratch>/ph_gap.dat as "step gap ref".
// ---------------------------------------------------------------------------
void FETI_Dyn_Operations::ph_report_corrected_gap(int step,
    std::string& coupling_A_path, std::string& coupling_B_path)
{
  Mat CA, CB;
  Vec vA, vB, rA, rB;
  PetscInt Cm, Cn;
  MatCreate(m_comm.get(), &CA);
  MatCreate(m_comm.get(), &CB);
  VecCreate(m_comm.get(), &vA);
  VecCreate(m_comm.get(), &vB);
  VecCreate(m_comm.get(), &rA);
  VecCreate(m_comm.get(), &rB);
  carl::read_PETSC_matrix(CA, coupling_A_path, m_comm.get());
  carl::read_PETSC_matrix(CB, coupling_B_path, m_comm.get());
  carl::read_PETSC_vector(vA, vector_A.prev_speed, m_comm.get());
  carl::read_PETSC_vector(vB, vector_B.this_speed, m_comm.get());
  MatGetSize(CA, &Cm, &Cn);
  VecSetSizes(rA, PETSC_DECIDE, Cm); VecSetFromOptions(rA);
  VecSetSizes(rB, PETSC_DECIDE, Cm); VecSetFromOptions(rB);
  MatMult(CA, vA, rA);
  MatMult(CB, vB, rB);
  PetscReal ref, gap;
  VecNorm(rA, NORM_2, &ref);
  VecAYPX(rB, -1.0, rA);
  VecNorm(rB, NORM_2, &gap);
  if (m_comm.rank() == 0)
  {
    std::cout << " [Time-PH] corrected gap at t_m : ||C_A v_A - C_B v_B|| = " << gap
              << " , ||C_A v_A|| = " << ref
              << " , ratio = " << (ref > 0 ? gap / ref : 0.0) << std::endl;
    std::ofstream f(m_scratch_folder_path + "/ph_gap.dat", std::ofstream::app);
    f.precision(10);
    f << step << " " << gap << " " << ref << std::endl;
  }
  MatDestroy(&CA);
  MatDestroy(&CB);
  VecDestroy(&vA);
  VecDestroy(&vB);
  VecDestroy(&rA);
  VecDestroy(&rB);
}

}
