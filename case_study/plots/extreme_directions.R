# ==============================================================================
# Extreme directions over the bootstrap samples, for each tree
# (GICS, MST at k_tree/n = 0.015, MST at k_tree/n = 0.15)
#   1. counts: number of extreme directions that appear in exactly m bootstrap samples, m = 1, ..., B
#   2. the 10 extreme directions that appear most often: which components they contain
# ==============================================================================

source("case_study/R/embed_fonts.R")   # embed_fonts(): fonts stored in the PDF
BASE_DIR <- "case_study/results"   # folder with the three result folders
FIG_DIR  <- "case_study/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

TREES <- c(GICS    = "GICS_tree",
           MST_015 = "MST_tree_kn0.015",
           MST_15  = "MST_tree_kn0.15")

indices <- c("SP500", "Technology", "Energy", "Financials", "Health", "Staples",
             "Treasury", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")
labels  <- c("S&P500", "Tech", "Energy", "Fin", "Health", "Staples",
             "TLT", "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM")   # as in the forest figures

N_TOP   <- 10          # number of directions printed in the console
MIN_SAMPLES <- 90      # figure 2 shows the directions that appear in at least MIN_SAMPLES bootstrap samples
COL_IN  <- "#0072B2"   # component belongs to the direction
COL_OUT <- "grey95"


##### Load: extreme directions of every bootstrap sample ------------------------------
# a direction is identified by its components in the order of 'indices', e.g. "Gold,NEM"
dir_key <- function(J) paste(indices[sort(match(J, indices))], collapse = ",")

load_directions <- function(folder) {
  files <- list.files(file.path(BASE_DIR, folder, "bootstrap"), pattern = "^boot_.*\\.rds$", full.names = TRUE)
  keys  <- lapply(files, function(f) unique(vapply(readRDS(f)$extreme_directions, dir_key, character(1))))
  list(B = length(files),
       n_per_sample = lengths(keys),                                       # number of directions in each sample
       counts = sort(table(unlist(keys)), decreasing = TRUE))              # number of samples each direction appears in
}
dirs <- lapply(TREES, load_directions)

for (nm in names(dirs)) {
  d <- dirs[[nm]]
  cat(sprintf("\n== %s ==  B = %d | distinct directions: %d | directions per sample: median %g, range %d-%d | in all %d samples: %d\n",
              nm, d$B, length(d$counts), median(d$n_per_sample), min(d$n_per_sample), max(d$n_per_sample),
              d$B, sum(d$counts == d$B)))
  top <- head(d$counts, N_TOP)
  print(data.frame(direction = names(top), samples = as.integer(top)), row.names = FALSE)
}


##### 1. Counts: number of directions appearing in exactly m samples ------------------
plot_counts <- function(d, show_ylab) {
  freq <- table(factor(as.integer(d$counts), levels = seq_len(d$B)))
  barplot(as.integer(freq), names.arg = seq_len(d$B), col = "grey40", border = NA, space = 0.2,
          las = 1, xlab = "number of bootstrap samples", ylab = if (show_ylab) "number of extreme directions" else "",
          axisnames = FALSE)
  at <- c(1, seq(10, d$B, by = 10))
  axis(1, at = (at - 0.5) * 1.2 + 0.2, labels = at)                  # bar centres for space = 0.2
}

draw_counts <- function() {
  par(mfrow = c(1, 3), mar = c(5.5, 7, 1, 1), mgp = c(4, 0.9, 0), las = 1, cex.lab = 2.3, cex.axis = 1.4)
  for (k in seq_along(dirs)) plot_counts(dirs[[k]], show_ylab = (k == 1))
}
draw_counts()
pdf(file.path(FIG_DIR, "extreme_directions_counts.pdf"), width = 15, height = 4.8, useDingbats = FALSE)
draw_counts(); dev.off()
embed_fonts(file.path(FIG_DIR, "extreme_directions_counts.pdf"))


##### 2. 10 directions appearing in at least MIN_SAMPLES samples for ALL three trees ------
MIN_SAMPLES <- 90
N_SHOW      <- 10

# counts per tree for every direction (0 if it never appears for that tree)
all_keys <- unique(unlist(lapply(dirs, function(d) names(d$counts))))
cnt <- sapply(dirs, function(d) { v <- as.integer(d$counts[all_keys]); v[is.na(v)] <- 0L; v })
rownames(cnt) <- all_keys                                     # directions x trees

common <- cnt[apply(cnt, 1, min) >= MIN_SAMPLES, , drop = FALSE]
cat("Directions in at least", MIN_SAMPLES, "samples for all three trees:", nrow(common), "\n")

size   <- lengths(strsplit(rownames(common), ","))
common <- common[order(-apply(common, 1, min), size), , drop = FALSE]   # most stable first, then smallest
show   <- head(common, N_SHOW)
print(show)

# figure: one row per direction, blue = component in the direction; counts per tree on the right
draw_common <- function() {
  memb <- t(sapply(rownames(show), function(key) indices %in% strsplit(key, ",")[[1]]))
  nr <- nrow(memb); nc <- ncol(memb)
  par(mar = c(7, 1, 2.5, 13), xpd = TRUE)
  plot.new(); plot.window(xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5))
  for (i in seq_len(nr)) for (j in seq_len(nc))
    rect(j - 0.45, nr - i + 0.55, j + 0.45, nr - i + 1.45, col = if (memb[i, j]) COL_IN else COL_OUT, border = NA)
  axis(1, at = seq_len(nc), labels = labels, las = 2, tick = FALSE, line = -0.8, cex.axis = 1.2)
  # counts per tree
  xs <- nc + 1.3 + c(0, 1.8, 3.6)
  text(xs, nr + 1.1, expression(italic(T)[GICS], hat(italic(T))[0.015], hat(italic(T))[0.15]), cex = 1.2)
  for (k in 1:3) text(xs[k], nr:1, show[, k], cex = 1.1)
}
draw_common()
pdf(file.path(FIG_DIR, "extreme_directions_common.pdf"), width = 11, height = 5.5, useDingbats = FALSE)
draw_common(); dev.off()
embed_fonts(file.path(FIG_DIR, "extreme_directions_common.pdf"))
