#!/bin/bash
#SBATCH --job-name=CE_regression
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/CE_regression.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/CE_regression.err
#SBATCH --partition=day
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Simple per-tissue regression: does CE junction usage (%) go up with pTDP-43 grade?
# No cross-validation, no model selection. One ordinal regression (MASS::polr) per tissue,
# per pathology type (neuronal, glial), per model:
#   - each CE on its own:  grade ~ CE_%
#   - all CEs together:    grade ~ UNC13A_% + STMN2_% + SYNJ2_% + PHF2_%
# Inputs (written by run_cryptic_splicing_events_for_tdp43.sh, PREP_TABLES block):
#   ce_usage_matrix.tsv  sample_id + CE usage % (NA = too few junction reads)
#   samplesheet.tsv      sample_id, subject_id, tissue, pTDP-43 grades, pathology_match
#   CE.bed               which CEs to model (name column, e.g. STMN2_CE) and their coordinates
# Override at submission, e.g.: sbatch --export=ALL,MIN_SUBJECTS=30 CE_regression.sh

set -euo pipefail
module purge
module load R

export TARGET_ROOT="${TARGET_ROOT:-$HOME/donglab/data/target_ALS}"
export INPUTS="${INPUTS:-$TARGET_ROOT/QTL/tdp43_cryptic_splicing_events/regression_inputs}"
export RESULTS="${RESULTS:-$TARGET_ROOT/QTL/tdp43_cryptic_splicing_events/CE_regression}"
export PATHOLOGY_MATCHES="${PATHOLOGY_MATCHES:-exact_sample,subject_tissue_different_specimen}"
# Filters are OFF for now. To turn them back on, uncomment these 2 lines and the 2 marked lines in the R code.
# export MIN_SUBJECTS="${MIN_SUBJECTS:-20}"     # fewest subjects (with a value) needed to fit a model
# export MIN_NONZERO="${MIN_NONZERO:-5}"        # fewest subjects with usage > 0 needed to use a CE

for f in ce_usage_matrix.tsv samplesheet.tsv CE.bed; do
  [[ -r "$INPUTS/$f" ]] || { echo "Missing input: $INPUTS/$f (run run_cryptic_splicing_events_for_tdp43.sh first)" >&2; exit 1; }
done
mkdir -p "$RESULTS"
echo "Inputs: $INPUTS"
echo "Results: $RESULTS"

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages(library(MASS))
IN  <- Sys.getenv("INPUTS"); OUT <- Sys.getenv("RESULTS")
MATCHES <- strsplit(Sys.getenv("PATHOLOGY_MATCHES"), ",")[[1]]
# MIN_N <- as.integer(Sys.getenv("MIN_SUBJECTS")); MIN_NZ <- as.integer(Sys.getenv("MIN_NONZERO"))   # filters off
grades <- c("Absent", "Sparse", "Moderate", "Frequent")

# ---- read the 3 input files
usage <- read.delim(file.path(IN, "ce_usage_matrix.tsv"), check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
sheet <- read.delim(file.path(IN, "samplesheet.tsv"), check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
bed   <- read.delim(file.path(IN, "CE.bed"), header = FALSE, comment.char = "", stringsAsFactors = FALSE,
                    col.names = c("chrom", "start", "end", "name", "score", "strand"))
bed   <- bed[!grepl("^(track|browser|#)", bed$chrom), ]

# CEs to model = genes named in CE.bed (UNC13A_CE_128 and UNC13A_CE_178 are one column, UNC13A, in the matrix).
bed$gene <- sub("_CE.*$", "", bed$name)
ces <- unique(bed$gene)
miss <- setdiff(ces, names(usage)); if (length(miss)) stop("CE.bed genes missing from ce_usage_matrix.tsv: ", paste(miss, collapse = ", "))
coords <- tapply(paste0(bed$chrom, ":", bed$start, "-", bed$end), bed$gene, paste, collapse = ";")

x <- merge(sheet, usage[c("sample_id", ces)], by = "sample_id")
x <- x[x$pathology_match %in% MATCHES & !is.na(x$subject_id), ]
message(nrow(x), " samples with usable pathology (", paste(MATCHES, collapse = ", "), ")")

# ---- fit one ordinal model and return one row per CE term
fit_one <- function(d, terms, tissue, cell, model) {
  f <- as.formula(paste("grade ~", paste(terms, collapse = " + ")))
  # 3+ grades present: ordinal (polr). Only 2 grades present: plain logistic regression (glm).
  two <- nlevels(d$grade) == 2
  m <- tryCatch(if (two) glm(f, data = transform(d, grade = as.integer(grade) - 1L), family = binomial) else polr(f, data = d, Hess = TRUE),
                error = function(e) NULL)
  if (is.null(m)) return(data.frame(tissue = tissue, pathology = cell, model = model, ce = terms, n_subjects = nrow(d), regression = NA,
                                    odds_ratio_per_pct = NA, ci_low = NA, ci_high = NA, p_value = NA, status = "fit_failed"))
  co <- coef(summary(m))[terms, , drop = FALSE]
  b <- co[, 1]; se <- co[, 2]
  data.frame(tissue = tissue, pathology = cell, model = model, ce = terms, n_subjects = nrow(d),
             regression = if (two) paste0("logistic: ", paste(levels(d$grade), collapse = " vs ")) else "ordinal",
             odds_ratio_per_pct = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
             p_value = 2 * pnorm(-abs(b / se)), status = "ok")
}

res <- list(); counts <- list(); dsets <- list()
for (cell in c("neuronal", "glial")) {
  gcol <- paste0("ptdp43_grade_", cell)
  for (tissue in sort(unique(x$tissue))) {
    d <- x[x$tissue == tissue & x[[gcol]] %in% grades, ]
    if (!nrow(d)) next
    # One sample per subject: drop subjects whose samples disagree on grade; else keep the sample with most CEs measured.
    bad <- tapply(d[[gcol]], d$subject_id, function(v) length(unique(v)) > 1)
    d <- d[!bad[d$subject_id], ]
    d <- d[order(d$subject_id, -rowSums(!is.na(d[ces])), d$sample_id), ]
    d <- d[!duplicated(d$subject_id), ]
    d$grade <- factor(d[[gcol]], levels = grades, ordered = TRUE)
    d$grade <- droplevels(d$grade)
    dsets[[paste(tissue, cell)]] <- d
    counts[[length(counts) + 1]] <- data.frame(tissue = tissue, pathology = cell, t(as.matrix(table(factor(d[[gcol]], levels = grades)))))

    # FILTER (off): usable <- ces[sapply(ces, function(g) sum(!is.na(d[[g]])) >= MIN_N && sum(d[[g]] > 0, na.rm = TRUE) >= MIN_NZ)]
    usable <- ces[sapply(ces, function(g) sum(!is.na(d[[g]])) > 0)]   # no filter: any CE with at least one value
    if (nlevels(d$grade) < 2) next
    for (g in ces) {   # each CE alone
      dd <- d[!is.na(d[[g]]), ]
      if (!(g %in% usable) || nlevels(droplevels(dd$grade)) < 2) {
        res[[length(res) + 1]] <- data.frame(tissue = tissue, pathology = cell, model = "single", ce = g, n_subjects = nrow(dd), regression = NA,
          odds_ratio_per_pct = NA, ci_low = NA, ci_high = NA, p_value = NA, status = "no_values_or_one_grade")
        next }
      dd$grade <- droplevels(dd$grade)
      res[[length(res) + 1]] <- fit_one(dd, g, tissue, cell, "single")
    }
    if (length(usable) >= 2) {   # all usable CEs together, complete cases only
      dd <- d[complete.cases(d[usable]), ]; dd$grade <- droplevels(dd$grade)
      # FILTER (off): if (nrow(dd) >= MIN_N && nlevels(dd$grade) >= 2) res[[length(res) + 1]] <- fit_one(dd, usable, tissue, cell, "all_together")
      if (nrow(dd) > 0 && nlevels(dd$grade) >= 2) res[[length(res) + 1]] <- fit_one(dd, usable, tissue, cell, "all_together")
    }
  }
}
res <- do.call(rbind, res); res$ce_coordinates <- coords[res$ce]
counts <- do.call(rbind, counts)
wt <- function(df, f) write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
wt(res, file.path(OUT, "CE_regression_results_all_tissues.tsv"))
wt(counts, file.path(OUT, "CE_regression_subject_counts_all_tissues.tsv"))

# ---- one folder per tissue: its tables + plots
fmt <- function(r) if (nrow(r) && r$status[1] == "ok") sprintf("OR %.2f, p = %.2g, n = %d", r$odds_ratio_per_pct[1], r$p_value[1], r$n_subjects[1]) else "not fit"
for (tissue in sort(unique(c(res$tissue, counts$tissue)))) {
  tdir <- file.path(OUT, tissue); dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
  wt(res[res$tissue == tissue, ], file.path(tdir, "CE_regression_results.tsv"))
  wt(counts[counts$tissue == tissue, ], file.path(tdir, "CE_regression_subject_counts.tsv"))
  for (cell in c("neuronal", "glial")) {
    d <- dsets[[paste(tissue, cell)]]; if (is.null(d)) next
    # Plot 1: CE usage % by pTDP-43 grade, one panel per CE (box + each person as a dot), single-CE model stats in the title.
    png(file.path(tdir, paste0("CE_usage_by_grade_", cell, ".png")), width = 1000 * length(ces) / 2, height = 1000, res = 150)
    par(mfrow = c(2, ceiling(length(ces) / 2)), mar = c(4, 4, 4, 1), oma = c(0, 0, 2, 0))
    for (g in ces) {
      v <- d[[g]]   # CE usage %
      grp <- factor(d[[paste0("ptdp43_grade_", cell)]], levels = grades)
      r <- res[res$tissue == tissue & res$pathology == cell & res$model == "single" & res$ce == g, ]
      if (all(is.na(v))) { plot.new(); title(main = paste0(g, "\nno values")); next }
      boxplot(v ~ grp, outline = FALSE, col = "grey90", border = "grey40", xlab = paste(cell, "pTDP-43"), ylab = "CE usage (%)",
              ylim = range(v, na.rm = TRUE), main = paste0(g, "\n", fmt(r)), cex.main = 0.9)
      ok <- !is.na(v); stripchart(v[ok] ~ grp[ok], vertical = TRUE, method = "jitter", jitter = 0.15, pch = 16,
                                  col = adjustcolor("#2a6fdb", 0.6), add = TRUE, cex = 0.7)
    }
    mtext(paste(tissue, "|", cell, "pTDP-43 | one dot = one person"), outer = TRUE, font = 2)
    dev.off()
    # Plot 2: odds ratio per 1% usage with 95% CI, single vs all-together models.
    r <- res[res$tissue == tissue & res$pathology == cell & res$status == "ok" & is.finite(res$ci_low) & is.finite(res$ci_high), ]
    if (!nrow(r)) next
    r <- r[order(r$ce, r$model), ]; yy <- rev(seq_len(nrow(r)))
    png(file.path(tdir, paste0("odds_ratios_", cell, ".png")), width = 1200, height = 250 + 90 * nrow(r), res = 150)
    par(mar = c(4, 12, 3, 1))
    xl <- range(c(r$ci_low, r$ci_high, 1)); 
    plot(r$odds_ratio_per_pct, yy, log = "x", xlim = xl, ylim = c(0.5, nrow(r) + 0.5), yaxt = "n", pch = ifelse(r$model == "single", 16, 17),
         col = ifelse(r$p_value < 0.05, "#c0392b", "grey30"), xlab = "Odds ratio per +1% CE usage (log scale)", ylab = "",
         main = paste(tissue, "|", cell, "pTDP-43"))
    segments(r$ci_low, yy, r$ci_high, yy, col = ifelse(r$p_value < 0.05, "#c0392b", "grey30"))
    abline(v = 1, lty = 2)
    axis(2, at = yy, labels = paste0(r$ce, ifelse(r$model == "single", " (alone)", " (together)")), las = 1, cex.axis = 0.8)
    legend("bottomright", c("alone", "together", "p < 0.05"), pch = c(16, 17, 15), col = c("grey30", "grey30", "#c0392b"), bty = "n", cex = 0.7)
    dev.off()
  }
}
message("Wrote results to ", OUT, " (one folder per tissue)")
print(res[c("tissue", "pathology", "model", "ce", "n_subjects", "odds_ratio_per_pct", "p_value", "status")], digits = 3, row.names = FALSE)
RSCRIPT
