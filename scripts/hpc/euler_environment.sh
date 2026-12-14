#!/usr/bin/env bash
# Shared compiler/runtime environment for the Euler build and physics jobs.
# Source this from a login Bash shell so Euler's module command is available.
module purge
module load stack/2024-06 gcc/12.2.0 cmake/3.27.7 eigen/3.4.0

# The simulation uses independent particle loops, not MPI. Match the OpenMP team
# to the allocated physical CPUs and retain deterministic per-particle sums.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OMP_DYNAMIC=FALSE
export OMP_PLACES=cores
export OMP_PROC_BIND=close
