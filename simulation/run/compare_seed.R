# ==============================================================================
# Compare one re-run seed (in simulation/results_test/) with the stored result
# (in simulation/results/). Run from the root of the repository:
#   Rscript simulation/run/compare_seed.R tail_fraction 1 5000
#   Rscript simulation/run/compare_seed.R sample_size 1
#   Rscript simulation/run/compare_seed.R dimension 1
# Small differences can come from other R or package versions.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
study <- args[1]
seed <- as.integer(args[2])
sub <- if (study == "tail_fraction") file.path(study, paste0("N", args[3])) else study
file <- paste0("result_", seed, ".rds")

old <- readRDS(file.path("simulation", "results", sub, file))
new <- readRDS(file.path("simulation", "results_test", sub, file))

for (score in c("SHD", "EDS", "MST_recovery")) {
  cat(sprintf("%-13s identical: %s\n", score, isTRUE(all.equal(old[[score]], new[[score]]))))
}
if (!is.null(old$result)) {
  same <- mapply(function(a, b) isTRUE(all.equal(a$`estimated parameters`, b$`estimated parameters`)),
                 old$result, new$result)
  cat(sprintf("estimated parameters identical for %d of %d settings\n", sum(same), length(same)))
}
