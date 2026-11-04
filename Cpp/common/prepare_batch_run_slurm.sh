#!/bin/bash
# Run example named "test" on 2 nodes - 24 MPI processes (12 MPI processes per node):
#
#   ./prepare_batch_run_slurm.sh test 2 12
#
nodes=$2
ncpus=$3
mpiprocs=$3
ntasks=$((nodes*mpiprocs))
mpistring="srun -n 4"
newmpistring="srun -n ${ntasks}"

mkdir -p run
sed -e "s/\${select}/${nodes}/" -e "s/\${ncpus}/${ncpus}/" -e "s/\${mpiprocs}/${mpiprocs}/" template.slurm > slurm_header.slurm

for f in ./scripts/*.slurm; do
    nf=$(echo $f | rev | cut -d'/' -f-1 | rev)
    sed -e '1r slurm_header.slurm' -e'/^#/d' $f > ./run/$nf
    sed -i '3i#SBATCH --job-name='"$1"'' ./run/$nf
    sed -i '4i#SBATCH --ntasks='"$ntasks"'' ./run/$nf
    sed -i 's/'"$mpistring"'/'"$newmpistring"'/g' ./run/$nf
done

cp ./scripts/SLURM_run*.sh ./run/
