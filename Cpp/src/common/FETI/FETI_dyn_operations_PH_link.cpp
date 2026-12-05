/*
 * FETI_dyn_operations_PH_link.cpp
 *
 *  Accumulation of subdomain B's link state over the Prakash & Hjelmstad
 *  sub-cycle.  Split out of FETI_dyn_operations_PH.cpp only to keep the files
 *  readable.
 */

#include "FETI_dyn_operations.h"

namespace carl
{

void FETI_Dyn_Operations::ph_accumulate_B_link(int jjj, int m,
    carl::NewmarkParams* newmark_params,
    carl::DynSystemVectorPath* vectors)
{
  Vec acc_link, speed_link, disp_link, speed_prev;
  VecCreate(m_comm.get(), &acc_link);
  VecCreate(m_comm.get(), &speed_link);
  VecCreate(m_comm.get(), &disp_link);
  VecCreate(m_comm.get(), &speed_prev);

  // this_acc_link is what the external solver just produced:
  //   Mtilde_B a_link,j = -+ (j/m) C_B^T Lambda_m
  carl::read_PETSC_vector(acc_link, vectors->this_acc_link, m_comm.get());

  const double gdt  = newmark_params->gamma * newmark_params->deltat;
  const double bdt2 = newmark_params->beta  * newmark_params->deltat
                                            * newmark_params->deltat;
  const double dt   = newmark_params->deltat;

  if (jjj <= 1)
  {
    // first sub-step: the link problem starts from rest
    VecDuplicate(acc_link, &speed_link);
    VecZeroEntries(speed_link);
    VecDuplicate(acc_link, &disp_link);
    VecZeroEntries(disp_link);
    VecDuplicate(acc_link, &speed_prev);
    VecZeroEntries(speed_prev);
  }
  else
  {
    carl::read_PETSC_vector(speed_link, vectors->this_speed_link, m_comm.get());
    carl::read_PETSC_vector(disp_link,  vectors->this_disp_link,  m_comm.get());
    VecDuplicate(speed_link, &speed_prev);
    VecCopy(speed_link, speed_prev);
  }

  // Wdot_j = Wdot_{j-1} + gamma dt Wddot_j
  VecAXPY(speed_link, gdt, acc_link);
  // W_j = W_{j-1} + dt Wdot_{j-1} + beta dt^2 Wddot_j
  VecAXPY(disp_link, dt, speed_prev);
  VecAXPY(disp_link, bdt2, acc_link);

  carl::write_PETSC_vector(speed_link, vectors->this_speed_link, 0, m_comm.get(), 1);
  carl::write_PETSC_vector(disp_link,  vectors->this_disp_link,  0, m_comm.get(), 1);

  // VecNorm is COLLECTIVE: hoisted out of the rank-0 guard, which would
  // deadlock every rank but 0 for np > 1.
  PetscReal nv, nd;
  VecNorm(speed_link, NORM_2, &nv);
  VecNorm(disp_link,  NORM_2, &nd);
  if (m_comm.rank() == 0)
  {
    std::cout << " [PH] link accumulation B, sub-step " << jjj << "/" << m
              << " : ||Wdot|| = " << nv << " , ||W|| = " << nd << std::endl;
  }

  VecDestroy(&acc_link);
  VecDestroy(&speed_link);
  VecDestroy(&disp_link);
  VecDestroy(&speed_prev);
}

}

namespace carl
{

void FETI_Dyn_Operations::ph_advance_B_free(carl::DynSystemVectorPath* vectors)
{
  this->copy_PETSC_vector(vectors->this_acc_free,   vectors->prev_acc);
  this->copy_PETSC_vector(vectors->this_speed_free, vectors->prev_speed);
  this->copy_PETSC_vector(vectors->this_disp_free,  vectors->prev_disp);
}

void FETI_Dyn_Operations::ph_commit_B_state(carl::DynSystemVectorPath* vectors)
{
  this->copy_PETSC_vector(vectors->this_acc,   vectors->prev_acc);
  this->copy_PETSC_vector(vectors->this_speed, vectors->prev_speed);
  this->copy_PETSC_vector(vectors->this_disp,  vectors->prev_disp);
}

}

namespace carl
{

void FETI_Dyn_Operations::ph_scale_unit_link(int jjj, int m,
    carl::DynSystemVectorPath* vectors)
{
  const std::string unit_path = m_scratch_folder_path + "/ph_Blink_acc_unit.petscvec";

  if (jjj <= 1)
  {
    // stash the external solver's unramped answer before it gets overwritten
    this->copy_PETSC_vector(vectors->this_acc_link, unit_path);
  }

  Vec acc;
  VecCreate(m_comm.get(), &acc);
  carl::read_PETSC_vector(acc, unit_path, m_comm.get());
  VecScale(acc, (double) jjj / (double) m);
  carl::write_PETSC_vector(acc, vectors->this_acc_link, 0, m_comm.get(), 1);
  VecDestroy(&acc);
}

}
