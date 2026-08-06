#!/bin/bash
#SBATCH --job-name=axion_eiglong
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=wReiglong_%j.out
#SBATCH --error=wReiglong_%j.err

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh
cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance
export OMP_NUM_THREADS=1
mkdir -p hdf5_wReiglong pout_wReiglong data_wReiglong
mpirun ./Main_AxionSuperradiance3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_wR_eiglong.txt
