# Reproducibility materials

Code, data and results for the paper "Not everything breaks at once: graphical models for multivariate tails with multiple extreme directions".

The materials are in two folders, each with its own README:

- `simulation/`: the simulation study (supplementary material, appendix "Simulation study").
- `case_study/`: the case study on US financial markets (Section 6 and the appendix with the details of the case study).

**All commands are run from this top-level folder**, which contains `simulation/` and `case_study/`.

## Software

- R 4.4.1 with the packages listed in `simulation/README.md` and `case_study/README.md` (versions included). The bootstrap fits of the model without graph in the case study were computed with R 4.1.2.
- A C compiler, for the C code of the penalized least-squares estimator (`case_study/pls/src/main.c`, compiled by `case_study/run/install_packages.sh`).
- Python 3.13 with numpy 2.5.3, for the footprint probabilities and log scores of the case study.
- Ghostscript, to embed the fonts in the PDF figures (optional: without it, the figures are made with a warning and without embedded fonts).

The long computations (simulation study, bootstrap fits) were run on a SLURM cluster; the SLURM scripts are included.

## Quick reproduction of all figures and tables from the stored results

```
Rscript simulation/plots/make_figures.R      # a few seconds
bash case_study/plots/make_figures.sh        # a few minutes
```

The figures and tables are written to `simulation/figures/` and `case_study/figures/`.

| In the paper | Script | Output |
|---|---|---|
| Figure 2 (forests of the mixture HR model) | `case_study/plots/forest_bootstrap.R` | `forest_GICS.pdf`, `forest_MST_15.pdf` |
| Figure 3 (common extreme directions) | `case_study/plots/extreme_directions.R` | `extreme_directions_common.pdf` |
| Figure 4 (footprints, top and bottom) | `case_study/plots/footprints.R` | `failure_patterns_99_95_conditional_unstructured_R.pdf`, `failure_patterns_99_95_logscore_unstructured_R.pdf` |
| Log scores in Section 6.3 | `case_study/run/footprints.sh` | `case_study/results/*/failure_patterns_99_95_scores.csv` |
| Supplement, simulation: effect of the tail fraction | `simulation/plots/make_figures.R` | `scoreSHD_tail_fraction.pdf`, `scoreEDS_tail_fraction.pdf` |
| Supplement, simulation: effect of the sample size | `simulation/plots/make_figures.R` | `score_sample_size.pdf` |
| Supplement, simulation: effect of the dimension and computation times | `simulation/plots/make_figures.R` | `scores_dimension.pdf`, `computation_time_dimension.csv` |
| Supplement, case study: choice of k_tree | `case_study/plots/choice_ktree.R` | `chi_error_tree2.pdf` |
| Supplement, case study: choice of k_pair | `case_study/plots/choice_kpair.R` | `kpair_scores.pdf` |
| Supplement, case study: the four trees | `case_study/plots/trees.R` | `tree_GICS.pdf`, `tree_MST_015.pdf`, `tree_MST_040.pdf`, `tree_MST_150.pdf` |
| Supplement, case study: extremal correlations of pairs | `case_study/plots/chi_pairs.R` | `chi_pairs_2021.pdf` |
| Supplement, case study: table of edge coefficients | `case_study/plots/forest_bootstrap.R` | `a_per_edge_*.csv`, `a_per_edge_*.tex` |
| Supplement, case study: stability of the extreme directions | `case_study/plots/extreme_directions.R` | `extreme_directions_counts.pdf` |
| Supplement, case study: forest for the third tree | `case_study/plots/forest_bootstrap.R` | `forest_MST_015.pdf` |
| Supplement, case study: footprints for the other two trees | `case_study/plots/footprints_other_trees.R` | `failure_patterns_99_95_*_unstructured_GICS_R.pdf`, `..._MST_015_R.pdf` |
| Supplement, case study: GARCH models selected by BIC | none (values typed from the stored fits) | elements `selected` and `bic_table` of `case_study/data/garch_2021.rds` |

## Full reproduction of the results

The stored results in `simulation/results/` and `case_study/results/` can be recomputed with the scripts in `simulation/run/` and `case_study/run/`. The steps, commands and running times are given in `simulation/README.md` and `case_study/README.md`. These computations take a long time; a cluster is recommended.

## Data

The case study uses daily prices of 15 series from Yahoo Finance (July 2006 to September 2026). The raw prices are not included, because of the redistribution terms of Yahoo Finance. The GARCH residuals computed from them, which are the input of all further computations, are included in `case_study/data/`. The raw prices can be downloaded again with `case_study/run/download_data.R` and filtered with `case_study/run/prepare_data.R`; since Yahoo Finance revises adjusted prices over time, a new download can differ slightly from the data used in the paper.
