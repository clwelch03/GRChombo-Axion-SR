#!/bin/bash
#SBATCH --job-name=bbhs_prodvac
#SBATCH --account=pc_heptheory
#SBATCH --partition=lr6
#SBATCH --qos=lr_normal
#SBATCH --nodes=4
#SBATCH --ntasks=128         # 4 x 32-core lr6 nodes
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=prodvac_%j.out
#SBATCH --error=prodvac_%j.err

# Milestone-4 production vacuum twin. Long run: on wall-time timeout, uncomment
# restart_file in params_prod_vac.txt (latest BBHScalarProdVacChk_*) and resubmit.

source /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/env/lawrencium.sh

cd /global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR/Examples/BinaryBHScalar

mkdir -p hdf5_prodvac pout_prodvac data_prodvac

export OMP_NUM_THREADS=1

mpirun ./Main_BinaryBHScalar_TP.3d.Linux.64.mpicxx.gfortran.OPTHIGH.MPI.ex params_prod_vac.txt
