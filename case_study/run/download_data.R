# ============================================================
# Download daily prices for the 15-node tree from Yahoo Finance
# Tree: Market -> 5 equity sectors + Treasury bonds
#       -> stocks / gold / gold miner
#
#                                  SP500
#     +-----------+---------+----------+----------+------------+
# Technology    Energy   Financials   Health    Staples     Treasury
#   (XLK)       (XLE)     (XLF)      (XLV)      (XLP)        (TLT)
#     |        +--+--+      |       +--+--+                    |
#    MSFT     XOM   HAL    KRE     JNJ   BIIB                 Gold
#                                                             (GLD)
#                                                               |
#                                                              NEM
#
# Expected a:
#   ~ 1      : XLK-MSFT, XLE-XOM (dominant company), SP500-XLK (high)
#   moderate : XLE-HAL, XLF-KRE, XLV-JNJ, SP500-XLE/XLF/XLV/XLP, TLT-GLD
#   low      : XLV-BIIB
#   ~ 0      : SP500-TLT (bonds gain on stock crash days)
#   high/mod : GLD-NEM
#
# Sample starts July 2006 because KRE (regional banks) starts June 2006
# (TLT: 2002, GLD: Nov 2004)
# ============================================================

# Run from the root of the repository:  Rscript case_study/run/download_data.R
# Output: case_study/data/financial_market_data.rds (daily adjusted prices, July 2006 to September 2026).
# Note: Yahoo Finance revises adjusted prices over time (dividends, splits), so a new download can differ
# slightly from the data used in the paper; the GARCH residuals used in the paper are stored in case_study/data/.
# install.packages(c("quantmod", "xts", "zoo"))   # run once
library(quantmod)

out_dir <- file.path("case_study", "data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Nodes: column name = Yahoo ticker -----------------
nodes <- c(
  # market
  SP500      = "^GSPC",
  # equity sectors (SPDR sector ETFs)
  Technology = "XLK",
  Energy     = "XLE",
  Financials = "XLF",
  Health     = "XLV",
  Staples    = "XLP",
  # safe-haven block
  Treasury   = "TLT",    # iShares 20+ Year Treasury Bond ETF
  Gold       = "GLD",    # SPDR Gold Shares
  # stocks / sub-sector
  MSFT = "MSFT",   # Microsoft: dominant weight in XLK          (a ~ 1)
  XOM  = "XOM",    # Exxon Mobil: dominant weight in XLE         (a ~ 1)
  HAL  = "HAL",    # Halliburton: oilfield services, own shocks  (moderate)
  KRE  = "KRE",    # SPDR S&P Regional Banking ETF (SVB 2023)    (moderate)
  JNJ  = "JNJ",    # Johnson & Johnson: large, own litigation    (moderate)
  BIIB = "BIIB",   # Biogen: biotech, trial-driven shocks        (low)
  NEM  = "NEM"     # Newmont: gold miner, driven by gold         (high/moderate)
)

# ---- 2. Tree as an edge list (parent -> child) ------------
tree_edges <- data.frame(
  parent = c(rep("SP500", 6),
             "Technology", "Energy", "Energy", "Financials",
             "Health", "Health", "Treasury", "Gold"),
  child  = c("Technology", "Energy", "Financials", "Health", "Staples", "Treasury",
             "MSFT", "XOM", "HAL", "KRE",
             "JNJ", "BIIB", "Gold", "NEM")
)
stopifnot(nrow(tree_edges) == length(nodes) - 1)               # 14 edges for 15 nodes
stopifnot(all(unlist(tree_edges) %in% names(nodes)))            # all names match

# ---- 3. Download adjusted closing prices ------------------
# Adjusted = corrected for dividends and stock splits
start_date <- "2006-07-01"
end_date   <- "2026-10-01"   # last day used in the paper: September 30, 2026

prices_list <- list()
for (nm in names(nodes)) {
  cat("Downloading", nm, "(", nodes[nm], ")\n")
  x <- getSymbols(nodes[nm], src = "yahoo",
                  from = start_date, to = end_date,
                  auto.assign = FALSE)
  prices_list[[nm]] <- Ad(x)
  Sys.sleep(1)   # be gentle with Yahoo to avoid being blocked
}

prices <- do.call(merge, prices_list)
colnames(prices) <- names(nodes)

# keep only days where all 15 series are available
prices <- na.omit(prices)

# ---- 4. Quick checks ---------------------------------------
cat("\nNumber of days:", nrow(prices), "\n")
cat("From", format(start(prices)), "to", format(end(prices)), "\n")
print(head(prices))

# ---- 5. Save ----------------------------------------------
saveRDS(prices, file.path(out_dir, "financial_market_data.rds"))
cat("\nSaved", file.path(out_dir, "financial_market_data.rds"), "\n")
