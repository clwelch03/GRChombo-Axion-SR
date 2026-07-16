#!/bin/bash
#SBATCH --job-name=bbhscalar_cloud
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_debug
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --output=cloud_%j.out
#SBATCH --error=cloud_%j.err

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar

mkdir -p hdf5_cloud pout_cloud data_cloud

export OMP_NUM_THREADS=1

mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_cloud.txt
