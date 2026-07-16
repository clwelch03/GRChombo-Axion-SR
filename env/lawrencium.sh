#!/usr/bin/env bash
# Environment for building and running GRChombo on Lawrencium.
# Usage: source env/lawrencium.sh

module purge
module load gcc/11.4.0
module load openmpi/4.1.6
module load hdf5/1.14.3
module load intel-oneapi-mkl/2023.2.0
module load gsl/2.7.1          # needed by TwoPunctures initial-data solver

export CHOMBO_HOME=/global/scratch/projects/pc_heptheory/clwelch/software/Chombo/lib
export GRCHOMBO_SOURCE=/global/scratch/projects/pc_heptheory/clwelch/software/GRChombo-Axion-SR

# TwoPunctures (constraint-solved BBH initial data, as used in arXiv:2510.17967).
# Cloned from github.com/GRTLCollaboration/TwoPunctures. The BinaryBH-family
# GNUmakefiles switch on TwoPunctures when TWOPUNCTURES_SOURCE points at its
# Source dir; CPATH/LIBRARY_PATH let the compiler/linker find GSL headers+libs.
export TWOPUNCTURES_SOURCE=/global/scratch/projects/pc_heptheory/clwelch/software/TwoPunctures/Source
export CPATH=$GSL_ROOT_DIR/include:$CPATH
export LIBRARY_PATH=$GSL_ROOT_DIR/lib:$LIBRARY_PATH

echo "GRChombo environment loaded."
echo "  CHOMBO_HOME=$CHOMBO_HOME"
echo "  GRCHOMBO_SOURCE=$GRCHOMBO_SOURCE"
echo "  TWOPUNCTURES_SOURCE=$TWOPUNCTURES_SOURCE"
