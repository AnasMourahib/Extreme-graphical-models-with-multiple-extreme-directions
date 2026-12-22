# Case study: US financial markets

Code, data and results for the case study (Section 6 of the paper and the appendix "Details of the case study"). All commands are run from the root of the repository.

## Quick reproduction of the figures and tables (a few minutes)

```
bash case_study/plots/make_figures.sh
```

This reads the stored results in `case_study/results/` and writes to `case_study/figures/`:

| Script (`plots/`) | Output file | In the paper |
|---|---|---|
| `forest_bootstrap.R` | `forest_GICS.pdf`, `forest_MST_15.pdf`, `forest_MST_015.pdf`, `a_per_edge_*.csv/.tex` | Figure 2, forest figure and table of edge coefficients in the appendix |
| `extreme_directions.R` | `extreme_directions_common.pdf`, `extreme_directions_counts.pdf` | Figure 3, extreme-directions figure in the appendix |
| `footprints.R` | `failure_patterns_99_95_conditional_unstructured_R.pdf`, `failure_patterns_99_95_logscore_unstructured_R.pdf` | Figure 4 (top, bottom) |
| `footprints_other_trees.R` | `failure_patterns_99_95_*_unstructured_GICS_R.pdf`, `..._MST_015_R.pdf` | Footprint figures for the other two trees (appendix) |
| `trees.R` | `tree_GICS.pdf`, `tree_MST_015.pdf`, `tree_MST_040.pdf`, `tree_MST_150.pdf` | Trees (appendix) |
| `choice_ktree.R` | `chi_error_tree2.pdf` | Choice of k_tree (appendix) |
| `choice_kpair.R` | `kpair_scores.pdf` | Choice of k_pair (appendix) |
| `chi_pairs.R` | `chi_pairs_2021.pdf` | Extremal correlations of pairs (appendix) |

The plotting scripts need R with graphicalExtremes, igraph, xts and zoo. `footprints*.R` need a UTF-8 locale to draw "Hüsler" (set by `make_figures.sh`).

## Full reproduction of the results (long; cluster recommended)

**Warning: the bootstrap computations take a long time** (100 bootstrap samples per tree, each with a cross-validated fit of every edge; the model without graph is slower). The results in the paper were computed on the NIC5 cluster.

1. **Data** (optional; the GARCH residuals used in the paper are stored in `data/`):
   `Rscript case_study/run/download_data.R` (daily prices from Yahoo Finance with quantmod, July 2006 to September 2026), then `Rscript case_study/run/prepare_data.R` (GARCH filtering: training residuals 2006-2021 and test residuals 2022-2026). Yahoo Finance revises adjusted prices over time, so a new download can differ slightly from the data of the paper.
2. **Packages** (once, on the login node): `bash case_study/run/install_packages.sh`. It also compiles the C code of the penalized least-squares estimator.
3. **Mixture HR forest and HR tree** (choice of k_pair, fit, 100 bootstrap refits), for each tree:
   `sbatch --export=ALL,TREE=MST,KN=0.15 case_study/run/submit_forest.sh`, then `TREE=MST,KN=0.015` and `TREE=GICS,KN=0`. One sample directly: `Rscript case_study/run/fit_bootstrap_forest.R MST 0.15 1 1`. The selection of k_pair is loaded from the stored `choice_kpair_stdf.rds`; set `RUN_KPAIR <- TRUE` in the script to rerun it.
4. **Mixture HR model without graph** (penalized least squares, 100 bootstrap refits with the penalty and the number of columns fixed from the training fit): `sbatch case_study/run/submit_pls.sh`. The training fit: `Rscript case_study/run/fit_bootstrap_pls.R fit`.
5. **Footprint probabilities and log scores** (Python 3 with numpy, about 45 minutes): `bash case_study/run/footprints.sh`.
6. **Figures**: `bash case_study/plots/make_figures.sh`.

**Quick test** of one bootstrap sample without overwriting the stored results:
```
CASE_RESULTS_DIR=case_study/results_test sbatch --array=1 --export=ALL,TREE=MST,KN=0.15,B_PER_TASK=1 case_study/run/submit_forest.sh
```
The result `case_study/results_test/MST_tree_kn0.15/bootstrap/boot_001.rds` can be compared with `case_study/results/MST_tree_kn0.15/bootstrap/boot_001.rds`. Bootstrap sample b uses the seed 7 + b.

## Files

- `data/`: `garch_2021.rds` (training residuals 2006-2021 and GARCH fits), `Agnostic_Garch_2022_26.rds` (test residuals 2022-2026), `economic_tree.csv` (edges of the tree T_GICS).
- `R/`: helper functions of the estimation, GARCH filtering, empirical extremal correlations, embedding of the fonts in the figures.
- `pls/`: penalized least-squares estimator (R and C code), copied from the authors' public implementation of the penalized least-squares estimator (link withheld for anonymous review).
- `run/`: data download and preparation, fits and bootstrap (R), footprint probabilities (Python), SLURM scripts.
- `results/`: one folder per model: `MST_tree_kn0.15` (tree T_0.15), `MST_tree_kn0.015` (T_0.015), `GICS_tree` (T_GICS) and `mix_HR_unstructure` (model without graph). Each has `bootstrap/boot_<b>.rds` (fitted parameters of sample b), the tree and the selection of k_pair (`tree.rds`, `choice_kpair_stdf.rds`), and the footprint results (`failure_patterns_99_95_observed.csv`, `_patterns.csv`, `_scores.csv`, `_summary.csv`).
- `plots/`, `figures/`: figure scripts and the figures and tables of the paper.

## Software

R 4.4.1 (NIC5 modules `releases/2023b`, `R/4.4.1-gfbf-2023b`, `R-bundle-CRAN/2024.06-foss-2023b`) with the packages:

| Package | Version |
|---|---|
| quantmod | 0.4.26 |
| xts | 0.14.0 |
| zoo | 1.8.12 |
| rugarch | 1.5.6 |
| extRemes | 2.1.4 |
| graphicalExtremes | 0.3.5 |
| mev | 1.17 |
| tailDepFun | 1.0.1 |
| igraph | 2.1.4 |
| mvtnorm | 1.3.3 |
| matrixcalc | 1.0.6 |

The bootstrap fits of the model without graph (`results/mix_HR_unstructure/bootstrap/`) were computed with R 4.1.2; this model uses tailDepFun and zoo.

Python 3.13 with numpy 2.5.3.
