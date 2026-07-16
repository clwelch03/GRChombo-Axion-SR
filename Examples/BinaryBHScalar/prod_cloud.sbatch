#!/bin/bash
#SBATCH --job-name=bbhs_prodcloud
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=4
#SBATCH --ntasks=128         # 4 x 32-core lr6 nodes
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=prodcloud_%j.out
#SBATCH --error=prodcloud_%j.err

# Milestone-4 production cloud run. Long run: on wall-time timeout, uncomment
# restart_file in params_prod_cloud.txt (latest BBHScalarProdCloudChk_*) and resubmit.

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar

mkdir -p hdf5_prodcloud pout_prodcloud data_prodcloud

export OMP_NUM_THREADS=1

mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_prod_cloud.txt
