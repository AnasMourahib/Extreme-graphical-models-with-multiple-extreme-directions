#!/bin/bash
# Install the R packages needed by the simulation study (once, on the LOGIN node, not with sbatch:
# compute nodes may have no internet access). Run from the root of the repository:
#   bash simulation/run/install_packages.sh
source simulation/run/modules_nic5.sh
Rscript -e '
pkgs <- c("graphicalExtremes", "copula", "mev", "tailDepFun", "igraph", "mvtnorm", "matrixcalc")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
for (p in pkgs) cat(sprintf("%-18s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
'
