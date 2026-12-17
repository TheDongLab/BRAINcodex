#!/bin/bash
#SBATCH --job-name=CE_combination_regression
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/CE_combination_regression.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/CE_combination_regression.err
#SBATCH --partition=day
#SBATCH --time=2:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G

# Which combination of TDP-43 cryptic exons best explains ordinal pTDP-43 pathology?
# Run after run_cryptic_splicing_events_for_tdp43.sh (needs regression_inputs/ce_usage_matrix.tsv and samplesheet.tsv).
# Override any default at submission, e.g.:  sbatch --export=ALL,OUTCOME=ordinal3 CE_combination_regression.sh

set -euo pipefail
module purge
module load R

export TARGET_ROOT="${TARGET_ROOT:-$HOME/donglab/data/target_ALS}"
export OUTDIR="${OUTDIR:-$TARGET_ROOT/QTL/tdp43_cryptic_splicing_events}"
export USAGE_MATRIX="${USAGE_MATRIX:-$OUTDIR/regression_inputs/ce_usage_matrix.tsv}"   # CE usage % per sample (NA = < MIN_JUNCTION_READS)
export SAMPLESHEET="${SAMPLESHEET:-$OUTDIR/regression_inputs/samplesheet.tsv}"
export CE_MODEL_OUTDIR="${CE_MODEL_OUTDIR:-$OUTDIR/ce_combination_model}"
export PATHOLOGY="${PATHOLOGY:-neuronal}"              # neuronal | glial
export OUTCOME="${OUTCOME:-ordinal4}"                  # ordinal4 | ordinal3 | binary (Absent vs any) | binary_high (Absent+Sparse vs Moderate+Frequent)
export FEATURE="${FEATURE:-fraction}"                 # fraction | asinsqrt | detected
export MIN_NONZERO="${MIN_NONZERO:-10}"                # subjects with a nonzero fraction a CE needs to be modeled (10 excludes UNC13A)
export MIN_JUNCTION_READS="${MIN_JUNCTION_READS:-5}"
export PATHOLOGY_MATCHES="${PATHOLOGY_MATCHES:-exact_sample,subject_tissue_different_specimen}"
export CV_FOLDS="${CV_FOLDS:-5}"
export CV_REPEATS="${CV_REPEATS:-100}"
export INNER_FOLDS="${INNER_FOLDS:-5}"
export SEED="${SEED:-43}"
export MIN_SUBJECTS="${MIN_SUBJECTS:-20}"
export ALS_ONLY="${ALS_ONLY:-no}"                      # yes = keep only subjects whose subject_group indicates ALS
export SUBJECT_GROUP_FILE="${SUBJECT_GROUP_FILE:-$TARGET_ROOT/QTL/covariates.tsv}"   # externalsampleid + subject_group
export COVARIATE_FILE="${COVARIATE_FILE:-}"            # TSV: subject_id + covariate columns
export COVARIATES="${COVARIATES:-}"                    # comma-separated column names, e.g. age,sex

for f in "$USAGE_MATRIX" "$SAMPLESHEET"; do [[ -r "$f" ]] || { echo "Missing input: $f (run run_cryptic_splicing_events_for_tdp43.sh first)" >&2; exit 1; }; done
mkdir -p "$CE_MODEL_OUTDIR"
echo "Input: $USAGE_MATRIX + $SAMPLESHEET"
echo "Output: $CE_MODEL_OUTDIR | pathology=$PATHOLOGY outcome=$OUTCOME als_only=$ALS_ONLY feature=$FEATURE folds=$CV_FOLDS repeats=$CV_REPEATS"

Rscript - <<'RSCRIPT'
# Which combination of TDP-43 cryptic exons (UNC13A, STMN2, SYNJ2, PHF2) best
# explains ordinal pTDP-43 pathology?
#
# Model:   pTDP-43 (Absent < Sparse < Moderate < Frequent)
#            ~ b1*z_unc13a + b2*z_stmn2 + b3*z_synj2 + b4*z_phf2 [+ covariates]
#          proportional-odds logistic regression (MASS::polr); for a binary outcome, glm(binomial).
#          z = the cryptic junction fraction, standardized across the tissue's analysis subjects
#          (1 unit = 1 SD). The pipeline's pTDP-43-absent z-scores are not used: in most tissues
#          every Absent subject has fraction 0, so their SD is 0 and those z-scores are undefined.
# Input:   tdp43_lof_zscores.tsv from tdp43_cryptic_splicing_events.sh (its *_cryptic_fraction columns)
# Protocol (per tissue, one sample per subject):
#   1. Panel = CEs with a nonzero fraction in at least MIN_NONZERO subjects in that tissue;
#      a CE that is almost never detected cannot be estimated and is left out.
#      Analysis set = subjects with valid pathology AND every panel CE measurable
#      (depth >= MIN_JUNCTION_READS). All subsets of the panel use the same subjects and folds.
#   2. Repeated stratified K-fold CV: out-of-fold predictions for every subset
#      plus a null model, scored by ordinal C-index, Spearman, accuracy,
#      balanced accuracy, log loss and Absent-vs-any AUC.
#   3. Nested CV: inner CV chooses the subset, outer fold scores it. This gives an
#      unbiased estimate of the selected model's accuracy, plus how often each
#      subset is chosen.
#   4. Refit every subset on all subjects: betas, SE, OR, AIC/BIC. Score each
#      subject with sum(beta_j * z_j) from the best subset.
#   5. Closed-form check: beta* = solve(R_xx, r_xy) from Pearson correlations, with VIFs.
#
# Standardizing is a linear transform. An unpenalized model with an intercept gives the same
# predictions after such a transform, so standardizing on all subjects does not leak into CV.
#
# Environment options (defaults in parentheses):
#   OUTDIR, ZSCORES (OUTDIR/tdp43_lof_zscores.tsv), CE_MODEL_OUTDIR (OUTDIR/ce_combination_model)
#   PATHOLOGY neuronal|glial (neuronal); OUTCOME ordinal4|ordinal3|binary|binary_high (ordinal4)
#   FEATURE fraction|asinsqrt|detected (fraction): raw fraction, arcsine-square-root fraction,
#     or 0/1 cryptic junction detected
#   MIN_NONZERO (10): subjects with a nonzero fraction a CE needs to enter a tissue's panel
#   MIN_JUNCTION_READS (5); PATHOLOGY_MATCHES (exact_sample,subject_tissue_different_specimen)
#   CV_FOLDS (5); CV_REPEATS (100); INNER_FOLDS (5); SEED (43); MIN_SUBJECTS (20)
#   COVARIATE_FILE: TSV with subject_id + columns; COVARIATES: comma-separated column names

suppressPackageStartupMessages(library(MASS))

env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
OUTDIR    <- env("OUTDIR", file.path(Sys.getenv("HOME"), "donglab/data/target_ALS/QTL/tdp43_cryptic_splicing_events"))
USAGE     <- env("USAGE_MATRIX", file.path(OUTDIR, "regression_inputs", "ce_usage_matrix.tsv"))
SHEET     <- env("SAMPLESHEET", file.path(OUTDIR, "regression_inputs", "samplesheet.tsv"))
RESDIR    <- env("CE_MODEL_OUTDIR", file.path(OUTDIR, "ce_combination_model"))
CELL      <- env("PATHOLOGY", "neuronal")
OUTCOME   <- env("OUTCOME", "ordinal4")
IS_BIN    <- OUTCOME %in% c("binary", "binary_high")
OUT_LAB   <- switch(OUTCOME, binary = "Absent vs any", binary_high = "Absent/Sparse vs Moderate/Frequent", OUTCOME)   # plot label
MIN_DEPTH <- as.integer(env("MIN_JUNCTION_READS", "5"))
MATCHES   <- strsplit(env("PATHOLOGY_MATCHES", "exact_sample,subject_tissue_different_specimen"), ",")[[1]]
K         <- as.integer(env("CV_FOLDS", "5"))
REPEATS   <- as.integer(env("CV_REPEATS", "100"))
INNER_K   <- as.integer(env("INNER_FOLDS", "5"))
SEED      <- as.integer(env("SEED", "43"))
MIN_N     <- as.integer(env("MIN_SUBJECTS", "20"))
FEATURE   <- env("FEATURE", "fraction")
MIN_NZ    <- as.integer(env("MIN_NONZERO", "10"))
ALS_ONLY  <- tolower(env("ALS_ONLY", "no")) %in% c("yes", "true", "1")
GROUP_FILE <- env("SUBJECT_GROUP_FILE", file.path(dirname(OUTDIR), "covariates.tsv"))
COVFILE   <- env("COVARIATE_FILE", "")
COVS      <- Filter(nzchar, trimws(strsplit(env("COVARIATES", ""), ",")[[1]]))
dir.create(RESDIR, showWarnings = FALSE, recursive = TRUE)

genes <- c("unc13a", "stmn2", "synj2", "phf2")
if (!CELL %in% c("neuronal", "glial")) stop("PATHOLOGY must be neuronal or glial")
if (!FEATURE %in% c("fraction", "asinsqrt", "detected")) stop("FEATURE must be fraction, asinsqrt or detected")

# ---------------------------------------------------------------- data
# CE values come from ce_usage_matrix.tsv, the same table as the usage % file:
# usage % = 100 * cryptic / (cryptic + canonical) junction reads, NA below MIN_JUNCTION_READS (applied in the prep step).
# Pathology grades, subject IDs and pathology_match come from samplesheet.tsv.
u <- read.delim(USAGE, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
s <- read.delim(SHEET, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
names(u) <- tolower(names(u))
need_u <- c("sample_id", genes); need_s <- c("sample_id", "subject_id", "tissue", "pathology_match", paste0("ptdp43_grade_", CELL))
miss <- c(setdiff(need_u, names(u)), setdiff(need_s, names(s))); if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
if (anyDuplicated(u$sample_id) || anyDuplicated(s$sample_id)) stop("Duplicate sample_id in regression inputs")
x <- merge(s[need_s], u[need_u], by = "sample_id")
names(x)[names(x) == "sample_id"] <- "sample"
x$path <- x[[paste0("ptdp43_grade_", CELL)]]
x <- x[!is.na(x$path) & !is.na(x$subject_id) & x$pathology_match %in% MATCHES, , drop = FALSE]
for (g in genes) {
  f <- x[[g]] / 100
  x[[paste0(g, "_fraction")]] <- f
  x[[g]] <- switch(FEATURE, fraction = f, asinsqrt = asin(sqrt(f)), detected = as.numeric(f > 0))
}
x$complete <- rowSums(is.na(x[genes])) == 0
x$n_measured <- rowSums(!is.na(x[genes]))

# One sample per subject per tissue. Subjects whose samples disagree on pathology are dropped.
# Otherwise keep a complete sample if there is one, then the most measured CEs, then sample ID.
key <- paste(x$tissue, x$subject_id, sep = "\t")
conflict <- tapply(x$path, key, function(v) length(unique(v)) > 1)
dropped_conflict <- sum(conflict)
x <- x[!conflict[key], , drop = FALSE]
key <- paste(x$tissue, x$subject_id, sep = "\t")
o <- order(key, -x$complete, -x$n_measured, x$sample)
x <- x[o, , drop = FALSE]; x <- x[!duplicated(key[o]), , drop = FALSE]

# Optional ALS-only analysis. ALS = subject_group mentioning "ALS" as a word or "Amyotrophic Lateral Sclerosis",
# any capitalization. Controls, other neurological disorders and presymptomatic carriers ("Pre-fALS") are dropped.
if (ALS_ONLY) {
  sg <- read.delim(GROUP_FILE, stringsAsFactors = FALSE, check.names = FALSE)   # default quoting: some fields hold quoted line breaks
  if (!all(c("externalsampleid", "subject_group") %in% names(sg))) stop("SUBJECT_GROUP_FILE needs externalsampleid and subject_group columns")
  normk <- function(v) gsub("_", "-", toupper(trimws(as.character(v))))
  als <- grepl("(^|[^a-z])als([^a-z]|$)|amyotrophic lateral sclerosis", tolower(sg$subject_group))
  lab <- tapply(als, normk(sg$externalsampleid), function(v) if (length(unique(v)) == 1) v[1] else NA)
  x$is_als <- unname(lab[normk(x$sample)])
  message("ALS_ONLY: keeping ", sum(x$is_als %in% TRUE), " ALS subjects; dropping ", sum(x$is_als %in% FALSE),
          " non-ALS and ", sum(is.na(x$is_als)), " with no or conflicting subject_group")
  x <- x[x$is_als %in% TRUE, , drop = FALSE]
}

lev4 <- c("Absent", "Sparse", "Moderate", "Frequent")
recode <- switch(OUTCOME,
  ordinal4 = setNames(lev4, lev4),
  ordinal3 = c(Absent = "Absent", Sparse = "Sparse", Moderate = "Moderate+Frequent", Frequent = "Moderate+Frequent"),
  binary   = c(Absent = "Absent", Sparse = "Present", Moderate = "Present", Frequent = "Present"),
  binary_high = c(Absent = "Absent+Sparse", Sparse = "Absent+Sparse", Moderate = "Moderate+Frequent", Frequent = "Moderate+Frequent"),
  stop("OUTCOME must be ordinal4, ordinal3, binary or binary_high"))
bad <- setdiff(unique(x$path), names(recode)); if (length(bad)) stop("Unexpected pathology labels: ", paste(bad, collapse = ", "))
levs_all <- unique(unname(recode))
x$y <- factor(recode[x$path], levels = levs_all, ordered = TRUE)

if (nzchar(COVFILE)) {
  # Matched per RNA sample (externalsampleid) when the file has it, otherwise per subject (subject_id).
  cv <- read.delim(COVFILE, stringsAsFactors = FALSE, check.names = FALSE,   # default quoting: quote = "" splits quoted multi-line fields into junk rows
                   na.strings = c("", "NA", "NaN", "Unknown", "unknown", "Not Applicable/NaN"))
  miss <- setdiff(COVS, names(cv)); if (length(miss)) stop("Covariates not in COVARIATE_FILE: ", paste(miss, collapse = ", "))
  # A numeric covariate read as text would become a factor with one level per value, and prediction fails on unseen levels.
  for (cc in COVS) if (is.character(cv[[cc]])) { num <- suppressWarnings(as.numeric(cv[[cc]]))
    if (mean(!is.na(num[!is.na(cv[[cc]])])) >= 0.9) { message("Covariate ", cc, ": read as numeric; ", sum(is.na(num) & !is.na(cv[[cc]])), " non-numeric values set to NA"); cv[[cc]] <- num } }
  # age_at_death 0 is a missing-value placeholder in covariates.tsv, not a real age.
  if ("age_at_death" %in% COVS && is.numeric(cv$age_at_death)) { z <- which(cv$age_at_death <= 0)
    if (length(z)) { message("Covariate age_at_death: ", length(z), " rows with age 0 set to NA"); cv$age_at_death[z] <- NA } }
  key_col <- if ("externalsampleid" %in% names(cv)) "externalsampleid" else if ("subject_id" %in% names(cv)) "subject_id" else
    stop("COVARIATE_FILE needs an externalsampleid or subject_id column")
  norm <- function(v) gsub("_", "-", toupper(trimws(as.character(v))))
  cv$.key <- norm(cv[[key_col]]); cv <- unique(cv[c(".key", COVS)])
  # Duplicate rows that disagree: numeric values are averaged, categorical values become NA.
  dupk <- unique(cv$.key[duplicated(cv$.key)])
  if (length(dupk)) message("COVARIATE_FILE: ", length(dupk), " ", key_col, " values have conflicting rows; numeric averaged, categorical set to NA")
  cv <- do.call(rbind, lapply(split(cv, cv$.key), function(g) {
    if (nrow(g) == 1) return(g)
    out <- g[1, , drop = FALSE]
    for (cc in COVS) { v <- unique(na.omit(g[[cc]]))
      out[[cc]] <- if (length(v) <= 1) (if (length(v)) v else NA) else if (is.numeric(v)) mean(v) else NA }
    out }))
  for (cc in COVS) if (is.character(cv[[cc]])) cv[[cc]] <- factor(cv[[cc]])
  x$.key <- norm(if (key_col == "externalsampleid") x$sample else x$subject_id)
  x <- merge(x, cv, by = ".key", all.x = TRUE)
  for (cc in COVS) message("Covariate ", cc, ": missing for ", sum(is.na(x[[cc]])), " of ", nrow(x), " subjects")
} else if (length(COVS)) stop("COVARIATES given without COVARIATE_FILE")
x$covs_ok <- if (length(COVS)) complete.cases(x[COVS]) else TRUE

write_tsv <- function(df, name) write.table(df, file.path(RESDIR, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---------------------------------------------------------------- models
make_subsets <- function(panel) c(list(character(0)), unlist(lapply(seq_along(panel), function(k) combn(panel, k, simplify = FALSE)), recursive = FALSE))
subset_name <- function(s) if (length(s)) paste(toupper(s), collapse = "+") else if (length(COVS)) "null(covariates)" else "null"

fit_model <- function(train, feats, hess = FALSE) {
  train$y <- droplevels(train$y)
  if (nlevels(train$y) < 2) return(NULL)
  # A sparse CE can be all zero in a training split; it carries no information there, so drop it.
  feats <- feats[vapply(feats, function(g) length(unique(train[[g]])) > 1, logical(1))]
  rhs <- c(feats, COVS)
  if (!length(rhs)) {
    p <- prop.table(table(train$y)); return(structure(list(p = setNames(as.numeric(p), names(p))), class = "freq"))
  }
  f <- as.formula(paste("y ~", paste(rhs, collapse = " + ")))
  tryCatch(suppressWarnings(
    if (nlevels(train$y) == 2) {
      train$yb <- as.integer(train$y) - 1L
      m <- glm(update(f, yb ~ .), data = train, family = binomial); m$ylevels <- levels(train$y); m
    } else polr(f, data = train, Hess = hess, method = "logistic")
  ), error = function(e) NULL)
}

predict_probs <- function(m, newdata, levs) {
  P <- matrix(NA_real_, nrow(newdata), length(levs), dimnames = list(NULL, levs))
  if (is.null(m)) return(P)
  P[] <- 0
  if (inherits(m, "freq")) { P[, names(m$p)] <- matrix(rep(m$p, each = nrow(newdata)), nrow(newdata)); return(P) }
  out <- tryCatch({
    if (inherits(m, "polr")) {
      p <- predict(m, newdata, type = "probs")
      if (is.null(dim(p))) p <- matrix(p, nrow = 1, dimnames = list(NULL, names(p)))
      P[, colnames(p)] <- p
    } else {
      p1 <- predict(m, newdata, type = "response"); P[, m$ylevels[1]] <- 1 - p1; P[, m$ylevels[2]] <- p1
    }
    P
  }, error = function(e) { P[] <- NA_real_; P })
  out
}

cindex <- function(s, y) {               # ordinal concordance; ties in score count 1/2
  d <- outer(y, y, "<"); if (!any(d)) return(NA_real_)
  cmp <- outer(s, s, "<") + 0.5 * outer(s, s, "=="); sum(cmp[d]) / sum(d)
}
metrics <- function(y, P) {
  ok <- complete.cases(P); n_fail <- sum(!ok)
  yi <- as.integer(y)[ok]; P <- P[ok, , drop = FALSE]; k <- ncol(P)
  if (!length(yi)) return(c(c_index = NA, spearman = NA, accuracy = NA, balanced_accuracy = NA, mae = NA, log_loss = NA, auc_absent_vs_any = NA, n_failed = n_fail))
  ex <- as.vector(P %*% seq_len(k)); pred <- max.col(P, ties.method = "first")
  rec <- sapply(unique(yi), function(l) mean(pred[yi == l] == l))
  c(c_index = cindex(ex, yi),
    spearman = suppressWarnings(cor(ex, yi, method = "spearman")),
    accuracy = mean(pred == yi), balanced_accuracy = mean(rec),
    mae = mean(abs(pred - yi)),
    log_loss = -mean(log(pmax(P[cbind(seq_along(yi), yi)], 1e-15))),
    auc_absent_vs_any = cindex(1 - P[, 1], as.integer(yi > 1)),
    n_failed = n_fail)
}
strat_folds <- function(y, k) {
  f <- integer(length(y))
  for (l in unique(as.character(y))) {
    i <- which(as.character(y) == l); i <- i[sample.int(length(i))]
    f[i] <- ((seq_along(i) + sample.int(k, 1)) %% k) + 1L
  }
  f
}
oof <- function(d, feats, folds) {
  P <- matrix(NA_real_, nrow(d), nlevels(d$y), dimnames = list(NULL, levels(d$y)))
  for (f in sort(unique(folds))) {
    te <- folds == f
    P[te, ] <- predict_probs(fit_model(d[!te, , drop = FALSE], feats), d[te, , drop = FALSE], levels(d$y))
  }
  P
}

# ---------------------------------------------------------------- per tissue
availability <- list(); folds_used <- integer(0); kin_used <- integer(0); cv_rows <- list(); nested_rows <- list(); choice_rows <- list()
fit_rows <- list(); closed_rows <- list(); score_rows <- list(); summary_rows <- list(); analysis_sets <- list()

for (tissue in sort(unique(x$tissue))) {
  t_all <- x[x$tissue == tissue & x$covs_ok, , drop = FALSE]
  n_meas <- sapply(genes, function(g) sum(!is.na(t_all[[paste0(g, "_fraction")]])))
  n_nz <- sapply(genes, function(g) sum(t_all[[paste0(g, "_fraction")]] > 0, na.rm = TRUE))
  panel <- genes[n_nz >= MIN_NZ]
  d <- if (length(panel)) t_all[rowSums(is.na(t_all[, panel, drop = FALSE])) == 0, , drop = FALSE] else t_all[0, ]
  for (g in panel) { s <- sd(d[[g]]); d[[g]] <- if (is.finite(s) && s > 0) (d[[g]] - mean(d[[g]])) / s else 0 }
  panel <- panel[vapply(panel, function(g) length(unique(d[[g]])) > 1, logical(1))]
  d$y <- factor(as.character(d$y), levels = levs_all[levs_all %in% as.character(d$y)], ordered = TRUE)
  counts <- table(d$y)
  p <- if (nrow(d)) as.numeric(counts) / nrow(d) else 0
  n_eff <- nrow(d) * (1 - sum(p^3))     # effective sample size for an ordinal outcome
  n_par <- max(1, length(panel) + length(COVS))
  availability[[tissue]] <- data.frame(tissue = tissue, pathology = CELL, outcome = OUTCOME, feature = FEATURE,
    subjects_with_pathology = nrow(t_all),
    setNames(as.data.frame(t(n_meas)), paste0("n_measured_", genes)),
    setNames(as.data.frame(t(n_nz)), paste0("n_nonzero_", genes)),
    panel = if (length(panel)) paste(toupper(panel), collapse = "+") else "none",
    excluded_rare = paste(toupper(setdiff(genes, panel)), collapse = "+"),
    complete_panel = nrow(d),
    categories = paste(names(counts), as.integer(counts), sep = ":", collapse = ", "),
    smallest_category = if (length(counts)) min(counts) else 0,
    effective_n = round(n_eff, 1), predictors_full_model = n_par,
    effective_n_per_predictor = round(n_eff / n_par, 1),
    status = if (!length(panel)) "skipped_no_detectable_CE"
             else if (nrow(d) < MIN_N || nlevels(d$y) < 2) "skipped_insufficient"
             else if (n_eff / n_par < 10 || min(counts) < 5) "run_low_power" else "run",
    check.names = FALSE)
  if (startsWith(availability[[tissue]]$status, "skipped")) { message("Skipping ", tissue, ": ", availability[[tissue]]$status, " (n=", nrow(d), ")"); next }
  message(tissue, ": n=", nrow(d), " panel=", availability[[tissue]]$panel, " (", availability[[tissue]]$categories, ")")
  subsets <- make_subsets(panel); analysis_sets[[tissue]] <- d

  kk <- min(K, min(counts)); kin <- min(INNER_K, max(2, floor(min(counts) * (kk - 1) / kk))); folds_used[tissue] <- kk; kin_used[tissue] <- kin
  set.seed(SEED)
  for (r in seq_len(REPEATS)) {
    folds <- strat_folds(d$y, kk)
    for (s in subsets) {
      m <- metrics(d$y, oof(d, s, folds))
      cv_rows[[length(cv_rows) + 1]] <- data.frame(tissue = tissue, repeat_id = r, subset = subset_name(s), n_ce = length(s), t(m))
    }
    # Nested CV: choose the subset inside each outer training split, then score it on the held-out fold.
    Pn <- matrix(NA_real_, nrow(d), nlevels(d$y), dimnames = list(NULL, levels(d$y)))
    for (f in sort(unique(folds))) {
      te <- folds == f; tr <- d[!te, , drop = FALSE]
      tr$y <- factor(as.character(tr$y), levels = levels(d$y), ordered = TRUE)
      inner <- strat_folds(tr$y, kin)
      inner_c <- sapply(subsets[-1], function(s) metrics(tr$y, oof(tr, s, inner))[["c_index"]])
      best <- subsets[-1][[which.max(replace(inner_c, is.na(inner_c), -Inf))]]
      choice_rows[[length(choice_rows) + 1]] <- data.frame(tissue = tissue, repeat_id = r, outer_fold = f, chosen = subset_name(best))
      Pn[te, ] <- predict_probs(fit_model(tr, best), d[te, , drop = FALSE], levels(d$y))
    }
    nested_rows[[length(nested_rows) + 1]] <- data.frame(tissue = tissue, repeat_id = r, subset = "nested_selection", t(metrics(d$y, Pn)))
  }

  # Full-data fits for every subset: betas, AIC/BIC
  for (s in subsets[-1]) {
    m <- fit_model(d, s, hess = TRUE)
    if (is.null(m)) { fit_rows[[length(fit_rows) + 1]] <- data.frame(tissue = tissue, subset = subset_name(s), term = NA, beta = NA, se = NA, odds_ratio = NA, p_value = NA, aic = NA, bic = NA, n = nrow(d)); next }
    co <- if (inherits(m, "polr")) coef(summary(m))[names(coef(m)), , drop = FALSE] else coef(summary(m))[-1, , drop = FALSE]
    fit_rows[[length(fit_rows) + 1]] <- data.frame(tissue = tissue, subset = subset_name(s), term = rownames(co),
      beta = co[, 1], se = co[, 2], odds_ratio = exp(co[, 1]), p_value = 2 * pnorm(-abs(co[, 1] / co[, 2])),
      aic = AIC(m), bic = BIC(m), n = nrow(d))
  }

  # Closed-form standardized betas from Pearson correlations (whiteboard version: beta* = R_xx^-1 r_xy)
  Z <- as.matrix(d[panel]); yi <- as.integer(d$y)
  Rxx <- cor(Z); rxy <- cor(Z, yi)[, 1]
  bstar <- tryCatch(solve(Rxx, rxy), error = function(e) rep(NA_real_, length(panel)))
  vif <- tryCatch(diag(solve(Rxx)), error = function(e) rep(NA_real_, length(panel)))
  R2 <- sum(rxy * bstar); dfree <- nrow(d) - length(panel) - 1
  se <- sqrt(pmax(0, (1 - R2) / dfree * vif))
  Rfull <- matrix(NA_real_, length(panel), length(genes), dimnames = list(panel, genes)); Rfull[, panel] <- Rxx
  closed_rows[[tissue]] <- data.frame(tissue = tissue, gene = toupper(panel), r_with_pathology = rxy, beta_std = bstar,
    se = se, p_value = 2 * pt(-abs(bstar / se), dfree), vif = vif, model_r2 = R2, n = nrow(d),
    setNames(as.data.frame(Rfull), paste0("r_", genes)), check.names = FALSE)
}

bind <- function(l) if (length(l)) do.call(rbind, l) else data.frame()
availability <- bind(availability); write_tsv(availability, "sample_size_by_tissue.tsv")
if (!length(cv_rows)) { message("No tissue had enough complete subjects; see sample_size_by_tissue.tsv"); quit(status = 0) }
cv <- bind(cv_rows); nested <- bind(nested_rows); choices <- bind(choice_rows)
write_tsv(cv, "cv_metrics_by_repeat.tsv"); write_tsv(nested, "nested_cv_metrics_by_repeat.tsv")

metric_cols <- c("c_index", "spearman", "accuracy", "balanced_accuracy", "mae", "log_loss", "auc_absent_vs_any")
summ <- do.call(rbind, lapply(split(cv, list(cv$tissue, cv$subset), drop = TRUE), function(g) {
  data.frame(tissue = g$tissue[1], subset = g$subset[1], n_ce = g$n_ce[1], repeats = nrow(g),
    setNames(as.data.frame(t(colMeans(g[metric_cols], na.rm = TRUE))), paste0(metric_cols, "_mean")),
    setNames(as.data.frame(t(apply(g[metric_cols], 2, sd, na.rm = TRUE))), paste0(metric_cols, "_sd")),
    failed_predictions = sum(g$n_failed))
}))
# Paired comparison with the best subset (same folds in each repeat)
summ$delta_c_vs_best <- NA_real_; summ$frac_repeats_ge_best <- NA_real_; summ$rank <- NA_integer_
for (t in unique(summ$tissue)) {
  i <- which(summ$tissue == t & summ$n_ce > 0); best <- summ$subset[i][which.max(summ$c_index_mean[i])]
  b <- cv[cv$tissue == t & cv$subset == best, c("repeat_id", "c_index")]
  for (j in which(summ$tissue == t)) {
    s <- merge(cv[cv$tissue == t & cv$subset == summ$subset[j], c("repeat_id", "c_index")], b, by = "repeat_id")
    summ$delta_c_vs_best[j] <- mean(s$c_index.x - s$c_index.y, na.rm = TRUE)
    summ$frac_repeats_ge_best[j] <- mean(s$c_index.x >= s$c_index.y, na.rm = TRUE)
  }
  summ$rank[i] <- rank(-summ$c_index_mean[i], ties.method = "min")
}
summ <- summ[order(summ$tissue, is.na(summ$rank), summ$rank), ]
write_tsv(summ, "cv_summary_by_subset.tsv")
fail_frac <- summ$failed_predictions / (summ$repeats * availability$complete_panel[match(summ$tissue, availability$tissue)])
for (i in which(fail_frac > 0.05)) message("WARNING: ", summ$tissue[i], " ", summ$subset[i], ": ", round(100 * fail_frac[i]), "% of out-of-fold predictions failed; its scores are unreliable")

nsum <- do.call(rbind, lapply(split(nested, nested$tissue), function(g)
  data.frame(tissue = g$tissue[1], setNames(as.data.frame(t(colMeans(g[metric_cols], na.rm = TRUE))), paste0(metric_cols, "_mean")),
             setNames(as.data.frame(t(apply(g[metric_cols], 2, sd, na.rm = TRUE))), paste0(metric_cols, "_sd")))))
write_tsv(nsum, "nested_cv_summary.tsv")
freq <- as.data.frame(table(tissue = choices$tissue, chosen = choices$chosen))
freq <- freq[freq$Freq > 0, ]; freq$fraction <- freq$Freq / ave(freq$Freq, freq$tissue, FUN = sum)
write_tsv(freq[order(freq$tissue, -freq$fraction), ], "nested_cv_selection_frequency.tsv")

fits <- bind(fit_rows); write_tsv(fits, "full_data_fits_all_subsets.tsv")
write_tsv(bind(closed_rows), "closed_form_betas_from_correlations.tsv")

# Weighted burden for the best subset in each tissue: score = sum(beta_j * z_j),
# z_j = the tissue-standardized feature used in the model
for (t in unique(summ$tissue)) {
  best <- summ$subset[summ$tissue == t & summ$rank %in% 1][1]
  b <- fits[fits$tissue == t & fits$subset == best & tolower(fits$term) %in% genes, ]
  d <- analysis_sets[[t]]
  sc <- as.vector(as.matrix(d[tolower(b$term)]) %*% b$beta)
  score_rows[[t]] <- data.frame(tissue = t, subject_id = d$subject_id, sample = d$sample, pathology = d$path,
    best_subset = best, weights = paste(paste0(b$term, "=", signif(b$beta, 4)), collapse = ";"),
    d[paste0(genes, "_fraction")], weighted_ce_score = sc)
  summary_rows[[t]] <- data.frame(tissue = t, best_subset = best,
    cv_c_index = summ$c_index_mean[summ$tissue == t & summ$subset == best],
    null_c_index = summ$c_index_mean[summ$tissue == t & summ$n_ce == 0],
    nested_cv_c_index = nsum$c_index_mean[nsum$tissue == t],
    most_chosen_in_nested = with(freq[freq$tissue == t, ], as.character(chosen[which.max(fraction)])),
    weights = score_rows[[t]]$weights[1])
}
write_tsv(bind(score_rows), "weighted_ce_scores.tsv")
write_tsv(bind(summary_rows), "best_subset_summary.tsv")

wrap_text <- function(x, cex, frac = .93) unlist(lapply(x, function(s) {   # wrap text to the open device's width
  ind0 <- sub("^( *).*$", "\\1", s); ind <- ind0; words <- strsplit(sub("^ +", "", s), " +")[[1]]
  out <- character(0); cur <- ""; maxw <- par("din")[1] * frac
  for (w in words) { cand <- if (nzchar(cur)) paste(cur, w) else w
    if (nzchar(cur) && strwidth(paste0(ind, cand), units = "inches", cex = cex) > maxw) {
      out <- c(out, paste0(ind, cur)); cur <- w; ind <- paste0(ind0, "  ") } else cur <- cand }
  c(out, paste0(ind, cur)) }))

# Figure: CV C-index per subset, with nested-CV estimate, a methods subtitle and a footnote explaining the axes and lines
draw_note <- function(s, line, cex, col) {   # one footnote line; "Red dotted line = x.xxx" is drawn in bold red
  m <- regexpr("Red dotted line = [0-9.]+", s); x0 <- 0.03
  w <- function(z) strwidth(z, units = "inches", cex = cex) / par("din")[1]
  if (m < 0) { mtext(s, side = 1, outer = TRUE, line = line, at = x0, adj = 0, cex = cex, col = col); return(invisible()) }
  pre <- substr(s, 1, m - 1); bold <- regmatches(s, m); post <- substr(s, m + attr(m, "match.length"), nchar(s))
  mtext(pre, side = 1, outer = TRUE, line = line, at = x0, adj = 0, cex = cex, col = col)
  mtext(bold, side = 1, outer = TRUE, line = line, at = x0 + w(pre), adj = 0, cex = cex, col = "#a32d2d", font = 2)
  mtext(post, side = 1, outer = TRUE, line = line, at = x0 + w(pre) + strwidth(bold, units = "inches", cex = cex, font = 2) / par("din")[1],
        adj = 0, cex = cex, col = col)
}
chips <- function(labels, fills, borders, y_line, cex) {   # a centered row of labelled boxes in the top margin
  usr <- par("usr"); wid <- strwidth(labels, cex = cex) * 1.25; gap <- diff(usr[1:2]) * .012
  x <- grconvertX(.5, "ndc", "user") - (sum(wid) + gap * (length(wid) - 1)) / 2
  yc <- usr[4] + (y_line + .5) * diff(grconvertY(c(0, 1), "lines", "user"))
  h <- strheight("Ag", cex = cex) * .9
  for (i in seq_along(labels)) {
    rect(x, yc - h, x + wid[i], yc + h, col = fills[i], border = borders[i], xpd = NA)
    text(x + wid[i] / 2, yc, labels[i], cex = cex, col = borders[i], xpd = NA)
    x <- x + wid[i] + gap
  }
}
for (t in unique(summ$tissue)) {
  s <- summ[summ$tissue == t, ]; s <- s[order(s$c_index_mean), ]
  nest <- nsum$c_index_mean[nsum$tissue == t]; nest_sd <- nsum$c_index_sd[nsum$tissue == t]
  fq <- freq[freq$tissue == t, ]; fq <- fq[order(-fq$fraction), ]
  av <- availability[availability$tissue == t, ]
  null_c <- s$c_index_mean[s$n_ce == 0]; top_c <- max(s$c_index_mean[s$n_ce > 0])
  rare <- toupper(genes[unlist(av[paste0("n_nonzero_", genes)]) < MIN_NZ])
  n_pred <- REPEATS * av$complete_panel
  png(file.path(RESDIR, paste0(t, "_", CELL, "_cv_c_index.png")), width = 1500, height = 1400, res = 170)
  sub1 <- paste0(if (IS_BIN) "Binary logistic regression" else "Proportional-odds logistic regression",
                 " | predictor = cryptic junction ", switch(FEATURE, fraction = "fraction", asinsqrt = "fraction (arcsine-sqrt)", detected = "detected yes/no"),
                 " (>=", MIN_DEPTH, " reads), z-scored within tissue | ", if (ALS_ONLY) "ALS subjects only" else "all subjects", " | ",
                 if (length(COVS)) paste0("covariates: ", paste(c(age_at_death = "age", post_mortem_interval_in_hours = "PMI")[COVS] |> (\(a) ifelse(is.na(a), COVS, a))(), collapse = ", ")) else "no covariates")
  sub2 <- paste0("Stratified ", folds_used[[t]], "-fold CV x ", REPEATS, " repeats | nested CV (inner ", kin_used[[t]], "-fold) for subset selection",
                 if (length(rare)) paste0(" | ", paste(rare, collapse = ", "), " excluded (nonzero in <", MIN_NZ, " subjects)") else "")
  cats <- strsplit(av$categories, ", ")[[1]]
  low <- av$status == "run_low_power"
  power_lab <- paste0("effective n ", sprintf("%.1f", av$effective_n), " / ", av$predictors_full_model, " params = ",
                      sprintf("%.1f", av$effective_n_per_predictor), " | ",
                      if (!low) "adequate" else if (av$smallest_category < 5) "low power (a grade has <5 subjects)" else "low power (<10 per param)")
  notes <- c(
    paste0("Y axis: each cryptic-exon combination tested; ",
           if (length(COVS)) paste0("every model also includes ", paste(COVS, collapse = ", "), "; 'null(covariates)' = covariates only, no cryptic exons.")
           else "'null' = intercept-only (no cryptic exons; predicts from training-fold grade frequencies)."),
    if (IS_BIN) paste0("X axis: C-index = ROC AUC on out-of-fold predictions. Each (", sub(" vs ", ", ", OUT_LAB), ") subject pair is ranked by predicted probability:")
    else "X axis: ordinal C-index on out-of-fold predictions. Each pair with different observed grades is ranked by expected grade sum_k k*P(k):",
    paste0("  correct order = 1, wrong order = 0, tied prediction = 1/2", if (IS_BIN) "" else "; same-grade pairs excluded",
           ". C = mean over pairs (0.5 = chance, 1 = perfect)."),
    paste0("Dot = mean over ", REPEATS, " repeats (each repeat pools all subjects' out-of-fold predictions into one C-index); bar = +/- 1 SD across repeats (partition variability, not a CI)."),
    paste0("Black dashed line = 0.5, chance. Red dotted line = ", sprintf("%.3f", nest),
           ", nested-CV estimate of the full 'choose the best combination' procedure; shaded band = +/- 1 SD across repeats.",
           if (length(COVS)) " Judge each combination against the null(covariates) row." else ""),
    paste0("Nested CV selection frequency over ", REPEATS * folds_used[[t]], " outer folds (bold = most often): ",
           paste0(head(fq$chosen[fq$fraction >= .01], 5), " ", round(100 * head(fq$fraction[fq$fraction >= .01], 5)), "%", collapse = ", "), "."),
    paste0("Delta vs null = row mean C-index minus ", if (length(COVS)) "null(covariates)" else "null", " mean C-index (same folds in every repeat). Failed predictions: ",
           max(s$failed_predictions), " / ", format(n_pred, big.mark = ","), " per row (worst row)."),
    paste0("Estimated selection optimism (top dot - nested) = ", sprintf("%.3f", top_c), " - ", sprintf("%.3f", nest), " = ", sprintf("%.3f", top_c - nest), "."))
  notes <- wrap_text(notes, cex = .55)   # wrapped to the image width; the bottom margin grows to fit
  par(mar = c(4.5, 11, 7.2, 4.5), oma = c(length(notes) + .5, 0, 0, 0))
  y <- seq_len(nrow(s)); pc <- ifelse(s$n_ce == 0, "grey50", if (IS_BIN) "#7b4ea3" else "#487895")
  plot(s$c_index_mean, y, xlim = range(c(0.4, 1, s$c_index_mean - s$c_index_sd, s$c_index_mean + s$c_index_sd), na.rm = TRUE),
       yaxt = "n", type = "n", xlab = paste0("Out-of-fold C-index", if (IS_BIN) " (= ROC AUC)" else " (ordinal)", ", mean +/- SD across repeats"), ylab = "")
  if (length(nest_sd) && is.finite(nest_sd)) rect(nest - nest_sd, par("usr")[3], nest + nest_sd, par("usr")[4], col = adjustcolor("#c44e52", .13), border = NA)
  abline(v = .5, lty = 2); abline(v = nest, col = "#c44e52", lty = 3)
  segments(s$c_index_mean - s$c_index_sd, y, s$c_index_mean + s$c_index_sd, y, col = pc)
  points(s$c_index_mean, y, pch = 19, col = pc)
  top <- fq$chosen[fq$fraction == max(c(fq$fraction, 0))]   # most-picked combination(s) in nested CV, ties all bold
  axis(2, at = y, labels = FALSE)
  mtext(s$subset, side = 2, at = y, line = 1, las = 1, adj = 1, cex = .8, font = ifelse(s$subset %in% top, 2, 1))
  mtext(ifelse(s$n_ce == 0, "-", sprintf("%+.2f", s$c_index_mean - null_c)), side = 4, at = y, line = .6, las = 1, adj = 0, cex = .7, col = "grey20")
  mtext(expression(bold(Delta ~ "vs null")), side = 4, at = par("usr")[4], line = .4, las = 1, adj = 0, padj = -.6, cex = .65)
  mtext(paste0(t, " | ", CELL, " pTDP-43 (", OUT_LAB, ") | n=", av$complete_panel, " subjects"), side = 3, line = 5.6, font = 2, cex = .9, at = grconvertX(.5, "ndc", "user"))
  mtext(sub1, side = 3, line = 4.3, cex = .55, col = "grey20", at = grconvertX(.5, "ndc", "user"))
  mtext(sub2, side = 3, line = 3.4, cex = .55, col = "grey20", at = grconvertX(.5, "ndc", "user"))
  shades <- c("#f2f2f2", "#e3eef8", "#cfe0f1", "#b4cde6"); edges <- c("#555555", "#2c5d8a", "#1f4e79", "#163a5c")
  k <- length(cats); idx <- if (k <= 4) round(seq(1, 4, length.out = k)) else rep(4, k)
  chips(c(sub(":", " ", cats), power_lab), c(shades[idx], if (low) "#faeeda" else "#eaf5ec"),
        c(edges[idx], if (low) "#854f0b" else "#2e7d4f"), y_line = 1.1, cex = .55)
  for (i in seq_along(notes)) draw_note(notes[i], line = i - .8, cex = .55, col = "grey25")
  dev.off()
}
message("Results: ", RESDIR)
RSCRIPT
echo "Done: $CE_MODEL_OUTDIR"
