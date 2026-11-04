#!/bin/bash
# NOTE : remember to set the modules and any other SLURM options before launching

# - Build the intersections
job_inter=`sbatch --parsable ../examples/scripts/SLURM_FETI_test_inter_traction_test_1k.slurm`

# - Prepare the external solver
job_ext=`sbatch --parsable ../examples/scripts/SLURM_FETI_test_assemble_ext_solver_traction_test_1k.slurm`

# - Build the coupling matrices AFTER finishing $job_inter
job_coupl=`sbatch --parsable --dependency=afterok:$job_inter ../examples/scripts/SLURM_FETI_test_assemble_coupling_matrices_traction_test_1k.slurm`

# - Solve the coupled system AFTER finishing both $job_ext and $job_coupl
job_solve=`sbatch --parsable --dependency=afterok:$job_ext:$job_coupl ../examples/scripts/SLURM_FETI_launch_coupled_solver.slurm`

# - Set the coupled solution mesh AFTER finishing $job_solve
echo " ---> After all the solver jobs are finished, execute:"
echo "      sbatch --parsable ../examples/scripts/SLURM_FETI_apply_solution_traction_test_1k.slurm"
