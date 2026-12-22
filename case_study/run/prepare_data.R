# ==============================================================================
# GARCH filtering of the daily prices (Appendix "Data and preprocessing").
#   training: GARCH(1,1) models fitted on July 2006 - December 2021 (smallest BIC, see R/garch_filter.R)
#   test:     the same models with fixed coefficients applied to January 2022 - September 2026
# Run from the root of the repository, after run/download_data.R:
#   Rscript case_study/run/prepare_data.R
# Output: case_study/data/garch_2021.rds (training residuals and fits) and
#         case_study/data/Agnostic_Garch_2022_26.rds (test residuals and losses).
# The files used in the paper are stored in case_study/data/; running this script overwrites them.
# ==============================================================================

source(file.path("case_study", "R", "garch_filter.R"))

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")

prices <- readRDS(file.path("case_study", "data", "financial_market_data.rds"))

garch_2021 <- garch_filter(prices, end_date = "2021-12-31")
saveRDS(garch_2021, file.path("case_study", "data", "garch_2021.rds"))

test   <- filter_with_fixed(garch_2021$fits, prices, from = "2022-01-01")
Z_test <- list(Z      = test$Z["/2026-09-30", indices],
               losses = test$losses["/2026-09-30", indices])
saveRDS(Z_test, file.path("case_study", "data", "Agnostic_Garch_2022_26.rds"))
