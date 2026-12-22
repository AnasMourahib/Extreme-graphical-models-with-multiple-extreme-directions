#!/bin/bash
# Bootstrap refits of the mixture HR model without graph (penalized least squares), 10 samples per array task,
# with the penalty and the number of columns fixed from the training fit.
# Run from the ROOT of the repository (after bash case_study/run/install_packages.sh):
#   sbatch case_study/run/submit_pls.sh
# Quick test with bootstrap sample 1 only, written to case_study/results_test/:
#   CASE_RESULTS_DIR=case_study/results_test sbatch --array=1 --export=ALL,B_PER_TASK=1 case_study/run/submit_pls.sh
# The training fit itself (CV over the penalty and the number of columns): Rscript case_study/run/fit_bootstrap_pls.R fit
# WARNING: long computation.
#SBATCH --job-name=case_pls
#SBATCH --array=1-10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your.email@example.org
#SBATCH --output=case_study/logs/pls_%A_%a.out
#SBATCH --error=case_study/logs/pls_%A_%a.err

source simulation/run/modules_nic5.sh
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B_PER_TASK=${B_PER_TASK:-10}
B_START=$(( (SLURM_ARRAY_TASK_ID - 1) * B_PER_TASK + 1 )); B_END=$(( SLURM_ARRAY_TASK_ID * B_PER_TASK ))
srun Rscript case_study/run/fit_bootstrap_pls.R boot $B_START $B_END fixed
