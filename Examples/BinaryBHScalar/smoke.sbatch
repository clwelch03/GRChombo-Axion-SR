#!/bin/bash
#SBATCH --job-name=bbhscalar_smoke
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_debug
#SBATCH --nodes=1
#SBATCH --ntasks=16          # 16 MPI ranks on one node
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00      # under the lr_debug cap; smoke test is max_steps=6
#SBATCH --output=smoke_%j.out
#SBATCH --error=smoke_%j.err

# Re-load the build environment ON the compute node.
source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar

mkdir -p hdf5 pout data      # output subdirs (defensive; usually auto-created)

export OMP_NUM_THREADS=1     # pure MPI for this test

mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_smoke.txt
