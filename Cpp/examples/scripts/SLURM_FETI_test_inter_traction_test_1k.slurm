#!/bin/bash

#SBATCH --job-name=test_i_1k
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

mkdir -p ../examples/coupled_static_traction_test/intersection/output/inter_1k

srun -n 4 ./CArl_build_intersections -i ../examples/coupled_static_traction_test/intersection/inter_traction_test_1k.txt
