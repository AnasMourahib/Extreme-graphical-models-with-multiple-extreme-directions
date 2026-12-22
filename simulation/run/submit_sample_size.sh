#!/bin/bash
# SLURM array job for the sample_size study: one repetition (seed) per array task.
# Run from the ROOT of the repository (after bash simulation/run/install_packages.sh):
#   sbatch simulation/run/submit_sample_size.sh
# Quick test with one seed, written to simulation/results_test/ (the stored results are not overwritten):
#   SIM_RESULTS_DIR=simulation/results_test sbatch --array=1 simulation/run/submit_sample_size.sh
# WARNING: the full array (300 seeds) is a long computation.
#SBATCH --job-name=sim_sample_size
#SBATCH --array=1-300
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your.email@example.org
#SBATCH --output=simulation/logs/sim_sample_size_%A_%a.out
#SBATCH --error=simulation/logs/sim_sample_size_%A_%a.err

source simulation/run/modules_nic5.sh
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

srun Rscript simulation/run/sim_sample_size.R $SLURM_ARRAY_TASK_ID
