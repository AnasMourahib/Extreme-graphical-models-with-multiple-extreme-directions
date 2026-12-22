#!/bin/bash
# Bootstrap refits of the mixture HR forest and the HR tree for one tree, 10 samples per array task.
# Run from the ROOT of the repository (after bash case_study/run/install_packages.sh):
#   sbatch --export=ALL,TREE=MST,KN=0.15  case_study/run/submit_forest.sh    # tree T_0.15 (main text)
#   sbatch --export=ALL,TREE=MST,KN=0.015 case_study/run/submit_forest.sh    # tree T_0.015
#   sbatch --export=ALL,TREE=GICS,KN=0    case_study/run/submit_forest.sh    # tree T_GICS
# Quick test with bootstrap sample 1 only, written to case_study/results_test/:
#   CASE_RESULTS_DIR=case_study/results_test sbatch --array=1 --export=ALL,TREE=MST,KN=0.15,B_PER_TASK=1 case_study/run/submit_forest.sh
# WARNING: long computation (100 samples per tree).
#SBATCH --job-name=case_forest
#SBATCH --array=1-10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your.email@example.org
#SBATCH --output=case_study/logs/forest_%A_%a.out
#SBATCH --error=case_study/logs/forest_%A_%a.err

source simulation/run/modules_nic5.sh
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TREE=${TREE:-MST}; KN=${KN:-0.15}; B_PER_TASK=${B_PER_TASK:-10}
B_START=$(( (SLURM_ARRAY_TASK_ID - 1) * B_PER_TASK + 1 )); B_END=$(( SLURM_ARRAY_TASK_ID * B_PER_TASK ))
srun Rscript case_study/run/fit_bootstrap_forest.R $TREE $KN $B_START $B_END
