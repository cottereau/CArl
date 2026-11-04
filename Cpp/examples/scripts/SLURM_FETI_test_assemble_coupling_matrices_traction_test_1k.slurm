#!/bin/bash

#SBATCH --job-name=test_ac_1k
#SBATCH --time=03:59:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1

# "fusion" SLURM options
# #SBATCH --account=[PROJECT NAME]

# Charge the modules here
# "fusion" cluster modules
# module purge
# module load intel-compilers/17.0.4
# module load intel-mpi/2017.0.3
# module load intel-mkl/2017.0.3
# module load libgmp/6.1.2
# module load libmpfr/3.1.5

# On se place dans le repertoire depuis lequel le job a ete soumis
cd ${SLURM_SUBMIT_DIR}

echo " --- Assemble coupling matrices ..."
srun -n 4 ./CArl_assemble_coupling -i ../examples/coupled_static_traction_test/FETI_solver/brick_traction_1k/assemble_coupling_1k.txt
