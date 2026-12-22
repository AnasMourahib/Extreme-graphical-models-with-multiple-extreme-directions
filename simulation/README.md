# Simulation study

Code and results for the simulation study in the supplementary material (Appendix "Simulation study"). All commands are run from the root of the repository.

## Quick reproduction of the figures (a few seconds)

```
Rscript simulation/plots/make_figures.R
```

This reads the stored results in `simulation/results/` and writes to `simulation/figures/`:

| Output file | In the paper |
|---|---|
| `scoreSHD_tail_fraction.pdf`, `scoreEDS_tail_fraction.pdf` | Figure on the effect of the tail fraction k_pair/n (left and right panels) |
| `score_sample_size.pdf` | Figure on the effect of the sample size n |
| `scores_dimension.pdf` | Figure on the effect of the dimension d (left) |
| `computation_time_dimension.csv` | Table of computation times next to that figure (right) |

## Full reproduction of the results (long; cluster recommended)

**Warning: these computations take a long time.** Each repetition runs Algorithm 1 with a 10-fold cross-validation over 30 values of the penalization parameter for every edge of the spanning tree, and the paper uses 300 repetitions per setting (297 for the dimension study). The results in the paper were computed on a SLURM cluster (one repetition per array task, 10 CPUs per task). For the dimension study alone, the estimation takes about 15 minutes per repetition (sum of the times in the table above).

| Study | Script | Arguments | Output |
|---|---|---|---|
| Tail fraction k_pair/n, d = 10 | `run/sim_tail_fraction.R` | `<seed> <N>`, seed = 1..300, N = 500, 1000, 5000 | `results/tail_fraction/N<N>/result_<seed>.rds` |
| Sample size n, d = 10 | `run/sim_sample_size.R` | `<seed>`, seed = 1..300 | `results/sample_size/result_<seed>.rds` |
| Dimension d, n = 5000 | `run/sim_dimension.R` | `<seed>`, 297 seeds between 1 and 327 (see the notes on the stored results) | `results/dimension/result_<seed>.rds` |

### Running on the NIC5 cluster

All commands from the root of the repository, on the login node:

1. Install the R packages once: `bash simulation/run/install_packages.sh` (prints the installed versions at the end). The modules are set in `run/modules_nic5.sh`; change them there if the cluster modules change.
2. Quick test with one seed, written to `simulation/results_test/` so that the stored results are not overwritten:
   ```
   SIM_RESULTS_DIR=simulation/results_test sbatch --array=1 --export=ALL,N=5000 simulation/run/submit_tail_fraction.sh
   ```
   then compare with the stored result: `Rscript simulation/run/compare_seed.R tail_fraction 1 5000`.
3. Full runs (seeds 1..300; for the 297 seeds of the dimension study, see the notes on the stored results): `sbatch --export=ALL,N=500 simulation/run/submit_tail_fraction.sh` (and `N=1000`, `N=5000`), `sbatch simulation/run/submit_sample_size.sh`, `sbatch simulation/run/submit_dimension.sh`.

Logs are written to `simulation/logs/`. Without a cluster, one repetition can be run directly, e.g. `Rscript simulation/run/sim_sample_size.R 1`. After all repetitions have finished, run `plots/make_figures.R`.

Each repetition sets its own seed (`set.seed(seed)`), so results are reproducible for a given seed and software version. The computation times depend on the machine.

## Files

- `R/helper_functions.R`: simulation of the mixture Hüsler-Reiss forest and of the noise, the estimation procedure (Algorithm 1: spanning tree, bivariate penalized estimation with cross-validation, removal of edges), and the performance measures (SHD, extreme directions recovery distance, initial tree recovery error).
- `run/common.R`: settings shared by the three studies (packages, penalization exponent 0.2, q = 50 grid points, grid of penalization parameters centred at 0.1/sqrt(k_pair), parallel cluster, simulation of one data set, fit and scores).
- `run/sim_*.R`, `run/submit_*.sh`: one repetition per call, and the SLURM array jobs.
- `run/modules_nic5.sh`, `run/install_packages.sh`, `run/compare_seed.R`: cluster modules, package installation, and comparison of a re-run seed with the stored result.
- `results/`: one `result_<seed>.rds` per repetition, with the scores `SHD`, `EDS` (extreme directions recovery distance), `MST_recovery` (initial tree recovery error) and, for the dimension study, `time` (seconds). For the tail fraction and sample size studies, the files also contain the true forest and edge coefficients.
- `plots/make_figures.R`: figures and table from `results/`.

Notes on the stored results:
- Tail fraction, n = 500: the smallest tail fraction 0.01 (k_pair = 5) is not used, so these curves have no point at 0.01.
- Dimension: 297 repetitions, 274 with seeds in 1..300 and 23 with seeds in 301..327. The seeds without a stored result are 9, 22, 23, 24, 26, 34, 41, 47, 57, 95, 135, 155, 157, 160, 181, 184, 187, 194, 215, 229, 234, 271, 274, 289, 297, 299, 304, 309, 318 and 323.

## Software

R 4.4.1 (NIC5 modules in `run/modules_nic5.sh`) with the packages:

| Package | Version |
|---|---|
| graphicalExtremes | 0.3.5 |
| mev | 1.17 |
| tailDepFun | 1.0.1 |
| igraph | 2.1.4 |
| mvtnorm | 1.3.3 |
| copula | 1.1.7 |
| matrixcalc | 1.0.6 |

`parallel` is part of base R. Seed 1 of the tail-fraction study (n = 5000) was rerun with these versions and reproduced the stored result exactly.
