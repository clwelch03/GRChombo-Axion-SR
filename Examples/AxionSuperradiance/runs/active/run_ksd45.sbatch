#!/bin/bash
#SBATCH --job-name=ksd45
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=16:00:00
#SBATCH --output=/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance/_logs/ksd45_%j.out
#SBATCH --error=/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance/_logs/ksd45_%j.err
source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh
cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance/runs/active/ksd45
export OMP_NUM_THREADS=1
mkdir -p data hdf5 pout
mpirun /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance/Main_AxionSuperradiance3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/AxionSuperradiance/runs/active/params_ksd45.txt
