#!/bin/bash
#SBATCH --job-name=dtti_r_job
#SBATCH --output=r_output_%j.log
#SBATCH --error=r_error_%j.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00
#SBATCH --chdir=/home/bhattacharjee.sa/dtti
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bhattacharjee.sa@ufl.edu

# Use 30 parallel R workers. Each simulation script distributes its
# independent Monte Carlo repetitions across these workers.
export SIM_CORES=30

# Prevent every R worker from starting an additional multithreaded BLAS pool.
export OMP_NUM_THREADS=1
export R_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

module load R

Rscript --vanilla spd_log_cholesky_intrinsic_rigorous_final.R
Rscript --vanilla compositional_sphere_intrinsic_rigorous_final.R
