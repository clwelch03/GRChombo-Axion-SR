#!/bin/bash
#SBATCH --job-name=bbhs_bench_l8
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=4
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --time=00:40:00
#SBATCH --output=bench_l8_%j.out
#SBATCH --error=bench_l8_%j.err

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh
cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar
mkdir -p hdf5_bench_l8 pout_bench_l8 data_bench_l8
export OMP_NUM_THREADS=1
mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_bench_l8.txt
