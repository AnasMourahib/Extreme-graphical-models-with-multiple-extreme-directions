#!/bin/bash
# Install the R packages needed by the case study (once, on the LOGIN node; compute nodes may have no internet).
# Run from the root of the repository:  bash case_study/run/install_packages.sh
source simulation/run/modules_nic5.sh
Rscript -e '
pkgs <- c("quantmod", "xts", "zoo", "rugarch", "extRemes", "graphicalExtremes", "mev", "tailDepFun", "igraph", "mvtnorm", "matrixcalc")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
for (p in pkgs) cat(sprintf("%-18s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
'
# C code of the penalized least-squares estimator (model without graph)
R CMD SHLIB -o case_study/pls/src/main.so case_study/pls/src/main.c
