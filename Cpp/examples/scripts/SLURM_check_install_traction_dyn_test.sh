#!/bin/bash
# NOTE : remember to set the modules and any other SLURM options before launching

# - Build the intersections
job_inter=`sbatch --parsable ../examples/scripts/SLURM_Time_Mono_test_inter_traction_dyn_test.slurm`

# - Prepare the external solver
job_ext=`sbatch --parsable ../examples/scripts/SLURM_Time_Mono_test_init_ext_solver_traction_dyn_test.slurm`

# - Build the coupling matrices AFTER finishing $job_inter
job_coupl=`sbatch --parsable --dependency=afterok:$job_inter ../examples/scripts/SLURM_Time_Mono_test_assemble_coupling_matrices_traction_dyn_test.slurm`

# - Solve the coupled system AFTER finishing both $job_ext and $job_coupl
job_solve=`sbatch --parsable --dependency=afterok:$job_ext:$job_coupl ../examples/scripts/SLURM_Time_Mono_FETI_launch_coupled_solver.slurm`
