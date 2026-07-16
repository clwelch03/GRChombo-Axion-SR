#!/bin/bash
#SBATCH --job-name=bbhscalar_insp
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=2
#SBATCH --ntasks=64          # 2 x 32-core lr6 nodes
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=insp_%j.out
#SBATCH --error=insp_%j.err

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar

mkdir -p hdf5_insp pout_insp data_insp

export OMP_NUM_THREADS=1

mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_inspiral.txt
