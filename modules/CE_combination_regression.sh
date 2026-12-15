#!/bin/bash
#SBATCH --job-name=CE_combination_regression
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/CE_combination_regression.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/CE_combination_regression.err
#SBATCH --partition=day
#SBATCH --time=9:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G

# Which combination of TDP-43 cryptic exons best explains ordinal pTDP-43 pathology?
# Run after tdp43_cryptic_splicing_events.sh (needs its tdp43_lof_zscores.tsv).
# Override any default at submission, e.g.:  sbatch --export=ALL,OUTCOME=ordinal3 CE_combination_regression.sh

set -euo pipefail
module purge
module load R

export TARGET_ROOT="${TARGET_ROOT:-$HOME/donglab/data/target_ALS}"
export OUTDIR="${OUTDIR:-$TARGET_ROOT/QTL/tdp43_cryptic_splicing_events}"
export ZSCORES="${ZSCORES:-$OUTDIR/tdp43_lof_zscores.tsv}"
export CE_MODEL_OUTDIR="${CE_MODEL_OUTDIR:-$OUTDIR/ce_combination_model}"
export PATHOLOGY="${PATHOLOGY:-neuronal}"              # neuronal | glial
export OUTCOME="${OUTCOME:-ordinal4}"                  # ordinal4 | ordinal3 | binary
export MIN_JUNCTION_READS="${MIN_JUNCTION_READS:-5}"
export PATHOLOGY_MATCHES="${PATHOLOGY_MATCHES:-exact_sample,subject_tissue_different_specimen}"
export CV_FOLDS="${CV_FOLDS:-5}"
export CV_REPEATS="${CV_REPEATS:-20}"
export INNER_FOLDS="${INNER_FOLDS:-5}"
export SEED="${SEED:-43}"
export MIN_SUBJECTS="${MIN_SUBJECTS:-20}"
export COVARIATE_FILE="${COVARIATE_FILE:-}"            # TSV: subject_id + covariate columns
export COVARIATES="${COVARIATES:-}"                    # comma-separated column names, e.g. age,sex

[[ -r "$ZSCORES" ]] || { echo "Missing input: $ZSCORES (run tdp43_cryptic_splicing_events.sh first)" >&2; exit 1; }
mkdir -p "$CE_MODEL_OUTDIR"
echo "Input: $ZSCORES"
echo "Output: $CE_MODEL_OUTDIR | pathology=$PATHOLOGY outcome=$OUTCOME folds=$CV_FOLDS repeats=$CV_REPEATS"

Rscript - <<'RSCRIPT'
# Which combination of TDP-43 cryptic exons (UNC13A, STMN2, SYNJ2, PHF2) best
# explains ordinal pTDP-43 pathology?
#
# Model:   pTDP-43 (Absent < Sparse < Moderate < Frequent)
#            ~ b1*z_unc13a + b2*z_stmn2 + b3*z_synj2 + b4*z_phf2 [+ covariates]
#          proportional-odds logistic regression (MASS::polr); for a binary outcome, glm(binomial).
# Input:   tdp43_lof_zscores.tsv from tdp43_cryptic_splicing_events.sh
# Protocol (per tissue, one sample per subject):
#   1. Analysis set = subjects with valid pathology AND all four CEs measurable
#      (depth >= MIN_JUNCTION_READS). All 15 subsets use the same subjects and folds.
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
# The z-scores are a linear transform of the cryptic fractions (Absent-reference mean/SD).
# An unpenalized model with an intercept gives the same predictions after such a transform,
# so reusing the cohort-level z inside CV does not leak outcome information.
#
# Environment options (defaults in parentheses):
#   OUTDIR, ZSCORES (OUTDIR/tdp43_lof_zscores.tsv), CE_MODEL_OUTDIR (OUTDIR/ce_combination_model)
#   PATHOLOGY neuronal|glial (neuronal); OUTCOME ordinal4|ordinal3|binary (ordinal4)
#   MIN_JUNCTION_READS (5); PATHOLOGY_MATCHES (exact_sample,subject_tissue_different_specimen)
#   CV_FOLDS (5); CV_REPEATS (20); INNER_FOLDS (5); SEED (43); MIN_SUBJECTS (20)
#   COVARIATE_FILE: TSV with subject_id + columns; COVARIATES: comma-separated column names

suppressPackageStartupMessages(library(MASS))

env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
OUTDIR    <- env("OUTDIR", file.path(Sys.getenv("HOME"), "donglab/data/target_ALS/QTL/tdp43_cryptic_splicing_events"))
INFILE    <- env("ZSCORES", file.path(OUTDIR, "tdp43_lof_zscores.tsv"))
RESDIR    <- env("CE_MODEL_OUTDIR", file.path(OUTDIR, "ce_combination_model"))
CELL      <- env("PATHOLOGY", "neuronal")
OUTCOME   <- env("OUTCOME", "ordinal4")
MIN_DEPTH <- as.integer(env("MIN_JUNCTION_READS", "5"))
MATCHES   <- strsplit(env("PATHOLOGY_MATCHES", "exact_sample,subject_tissue_different_specimen"), ",")[[1]]
K         <- as.integer(env("CV_FOLDS", "5"))
REPEATS   <- as.integer(env("CV_REPEATS", "20"))
INNER_K   <- as.integer(env("INNER_FOLDS", "5"))
SEED      <- as.integer(env("SEED", "43"))
MIN_N     <- as.integer(env("MIN_SUBJECTS", "20"))
COVFILE   <- env("COVARIATE_FILE", "")
COVS      <- Filter(nzchar, trimws(strsplit(env("COVARIATES", ""), ",")[[1]]))
dir.create(RESDIR, showWarnings = FALSE, recursive = TRUE)

genes <- c("unc13a", "stmn2", "synj2", "phf2")
if (!CELL %in% c("neuronal", "glial")) stop("PATHOLOGY must be neuronal or glial")

# ---------------------------------------------------------------- data
x <- read.delim(INFILE, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
need <- c("dataset", "tissue", "sample", "subject_id", "pathology_match", paste0("tdp43_", CELL),
          paste0(genes, "_junction_depth"), paste0(genes, "_z"))
miss <- setdiff(need, names(x)); if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
x <- x[x$dataset == "target_ALS", , drop = FALSE]
x$path <- x[[paste0("tdp43_", CELL)]]
x <- x[!is.na(x$path) & !is.na(x$subject_id) & x$pathology_match %in% MATCHES, , drop = FALSE]
for (g in genes) {
  d <- x[[paste0(g, "_junction_depth")]]; z <- x[[paste0(g, "_z")]]
  x[[g]] <- ifelse(!is.na(d) & d >= MIN_DEPTH, z, NA_real_)
}
x$complete <- rowSums(is.na(x[genes])) == 0
x$total_depth <- rowSums(x[paste0(genes, "_junction_depth")], na.rm = TRUE)

# One sample per subject per tissue. Subjects whose samples disagree on pathology are dropped.
# Otherwise keep a complete sample if there is one, then the greatest total depth, then sample ID.
key <- paste(x$tissue, x$subject_id, sep = "\t")
conflict <- tapply(x$path, key, function(v) length(unique(v)) > 1)
dropped_conflict <- sum(conflict)
x <- x[!conflict[key], , drop = FALSE]
key <- paste(x$tissue, x$subject_id, sep = "\t")
o <- order(key, -x$complete, -x$total_depth, x$sample)
x <- x[o, , drop = FALSE]; x <- x[!duplicated(key[o]), , drop = FALSE]

lev4 <- c("Absent", "Sparse", "Moderate", "Frequent")
recode <- switch(OUTCOME,
  ordinal4 = setNames(lev4, lev4),
  ordinal3 = c(Absent = "Absent", Sparse = "Sparse", Moderate = "Moderate+Frequent", Frequent = "Moderate+Frequent"),
  binary   = c(Absent = "Absent", Sparse = "Present", Moderate = "Present", Frequent = "Present"),
  stop("OUTCOME must be ordinal4, ordinal3 or binary"))
bad <- setdiff(unique(x$path), names(recode)); if (length(bad)) stop("Unexpected pathology labels: ", paste(bad, collapse = ", "))
levs_all <- unique(unname(recode))
x$y <- factor(recode[x$path], levels = levs_all, ordered = TRUE)

if (nzchar(COVFILE)) {
  cv <- read.delim(COVFILE, stringsAsFactors = TRUE, check.names = FALSE)
  if (!"subject_id" %in% names(cv)) stop("COVARIATE_FILE needs a subject_id column")
  miss <- setdiff(COVS, names(cv)); if (length(miss)) stop("Covariates not in COVARIATE_FILE: ", paste(miss, collapse = ", "))
  cv$subject_id <- toupper(trimws(as.character(cv$subject_id)))
  if (anyDuplicated(cv$subject_id)) stop("COVARIATE_FILE has duplicate subject_id")
  x <- merge(x, cv[c("subject_id", COVS)], by = "subject_id", all.x = TRUE)
} else if (length(COVS)) stop("COVARIATES given without COVARIATE_FILE")
x$covs_ok <- if (length(COVS)) complete.cases(x[COVS]) else TRUE

write_tsv <- function(df, name) write.table(df, file.path(RESDIR, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---------------------------------------------------------------- models
subsets <- c(list(character(0)), unlist(lapply(1:4, function(k) combn(genes, k, simplify = FALSE)), recursive = FALSE))
subset_name <- function(s) if (length(s)) paste(toupper(s), collapse = "+") else if (length(COVS)) "null(covariates)" else "null"

fit_model <- function(train, feats, hess = FALSE) {
  train$y <- droplevels(train$y)
  if (nlevels(train$y) < 2) return(NULL)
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
availability <- list(); cv_rows <- list(); nested_rows <- list(); choice_rows <- list()
fit_rows <- list(); closed_rows <- list(); score_rows <- list(); summary_rows <- list()

for (tissue in sort(unique(x$tissue))) {
  t_all <- x[x$tissue == tissue, , drop = FALSE]
  d <- t_all[t_all$complete & t_all$covs_ok, , drop = FALSE]
  d$y <- factor(as.character(d$y), levels = levs_all[levs_all %in% as.character(d$y)], ordered = TRUE)
  counts <- table(d$y)
  p <- if (nrow(d)) as.numeric(counts) / nrow(d) else 0
  n_eff <- nrow(d) * (1 - sum(p^3))     # effective sample size for an ordinal outcome
  n_par <- length(genes) + length(COVS)
  availability[[tissue]] <- data.frame(tissue = tissue, pathology = CELL, outcome = OUTCOME,
    subjects_with_pathology = nrow(t_all),
    setNames(as.data.frame(t(sapply(genes, function(g) sum(!is.na(t_all[[g]]))))), paste0("n_", genes)),
    complete_all4 = nrow(d),
    categories = paste(names(counts), as.integer(counts), sep = ":", collapse = ", "),
    smallest_category = if (length(counts)) min(counts) else 0,
    effective_n = round(n_eff, 1), predictors_full_model = n_par,
    effective_n_per_predictor = round(n_eff / n_par, 1),
    status = if (nrow(d) < MIN_N || nlevels(d$y) < 2) "skipped_insufficient"
             else if (n_eff / n_par < 10 || min(counts) < 5) "run_low_power" else "run",
    check.names = FALSE)
  if (availability[[tissue]]$status == "skipped_insufficient") { message("Skipping ", tissue, ": n=", nrow(d)); next }
  message(tissue, ": n=", nrow(d), " (", availability[[tissue]]$categories, ")")

  kk <- min(K, min(counts)); kin <- min(INNER_K, max(2, floor(min(counts) * (kk - 1) / kk)))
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
  Z <- as.matrix(d[genes]); yi <- as.integer(d$y)
  Rxx <- cor(Z); rxy <- cor(Z, yi)[, 1]
  bstar <- tryCatch(solve(Rxx, rxy), error = function(e) rep(NA_real_, length(genes)))
  vif <- tryCatch(diag(solve(Rxx)), error = function(e) rep(NA_real_, length(genes)))
  R2 <- sum(rxy * bstar); dfree <- nrow(d) - length(genes) - 1
  se <- sqrt(pmax(0, (1 - R2) / dfree * vif))
  closed_rows[[tissue]] <- data.frame(tissue = tissue, gene = toupper(genes), r_with_pathology = rxy, beta_std = bstar,
    se = se, p_value = 2 * pt(-abs(bstar / se), dfree), vif = vif, model_r2 = R2, n = nrow(d),
    setNames(as.data.frame(Rxx), paste0("r_", genes)), check.names = FALSE)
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

nsum <- do.call(rbind, lapply(split(nested, nested$tissue), function(g)
  data.frame(tissue = g$tissue[1], setNames(as.data.frame(t(colMeans(g[metric_cols], na.rm = TRUE))), paste0(metric_cols, "_mean")),
             setNames(as.data.frame(t(apply(g[metric_cols], 2, sd, na.rm = TRUE))), paste0(metric_cols, "_sd")))))
write_tsv(nsum, "nested_cv_summary.tsv")
freq <- as.data.frame(table(tissue = choices$tissue, chosen = choices$chosen))
freq <- freq[freq$Freq > 0, ]; freq$fraction <- freq$Freq / ave(freq$Freq, freq$tissue, FUN = sum)
write_tsv(freq[order(freq$tissue, -freq$fraction), ], "nested_cv_selection_frequency.tsv")

fits <- bind(fit_rows); write_tsv(fits, "full_data_fits_all_subsets.tsv")
write_tsv(bind(closed_rows), "closed_form_betas_from_correlations.tsv")

# Weighted burden for the best subset in each tissue: score = sum(beta_j * z_j)
for (t in unique(summ$tissue)) {
  best <- summ$subset[summ$tissue == t & summ$rank %in% 1][1]
  b <- fits[fits$tissue == t & fits$subset == best & tolower(fits$term) %in% genes, ]
  d <- x[x$tissue == t & x$complete & x$covs_ok, , drop = FALSE]
  sc <- as.vector(as.matrix(d[tolower(b$term)]) %*% b$beta)
  score_rows[[t]] <- data.frame(tissue = t, subject_id = d$subject_id, sample = d$sample, pathology = d$path,
    best_subset = best, weights = paste(paste0(b$term, "=", signif(b$beta, 4)), collapse = ";"), weighted_ce_score = sc)
  summary_rows[[t]] <- data.frame(tissue = t, best_subset = best,
    cv_c_index = summ$c_index_mean[summ$tissue == t & summ$subset == best],
    null_c_index = summ$c_index_mean[summ$tissue == t & summ$n_ce == 0],
    nested_cv_c_index = nsum$c_index_mean[nsum$tissue == t],
    most_chosen_in_nested = with(freq[freq$tissue == t, ], as.character(chosen[which.max(fraction)])),
    weights = score_rows[[t]]$weights[1])
}
write_tsv(bind(score_rows), "weighted_ce_scores.tsv")
write_tsv(bind(summary_rows), "best_subset_summary.tsv")

# Figure: CV C-index per subset, with nested-CV estimate
for (t in unique(summ$tissue)) {
  s <- summ[summ$tissue == t, ]; s <- s[order(s$c_index_mean), ]
  png(file.path(RESDIR, paste0(t, "_", CELL, "_cv_c_index.png")), width = 1500, height = 1100, res = 170)
  par(mar = c(4.5, 11, 4, 1))
  y <- seq_len(nrow(s))
  plot(s$c_index_mean, y, xlim = range(c(0.4, 1, s$c_index_mean - s$c_index_sd, s$c_index_mean + s$c_index_sd), na.rm = TRUE),
       yaxt = "n", pch = 19, col = ifelse(s$n_ce == 0, "grey50", "#487895"), xlab = "Out-of-fold ordinal C-index (mean ± SD across repeats)", ylab = "")
  segments(s$c_index_mean - s$c_index_sd, y, s$c_index_mean + s$c_index_sd, y, col = ifelse(s$n_ce == 0, "grey50", "#487895"))
  axis(2, at = y, labels = s$subset, las = 1, cex.axis = .8)
  abline(v = .5, lty = 2); abline(v = nsum$c_index_mean[nsum$tissue == t], col = "#c44e52", lty = 3)
  title(paste0(t, " | ", CELL, " pTDP-43 (", OUTCOME, ") | n=", availability$complete_all4[availability$tissue == t],
               "\nred dotted = nested-CV estimate for the selected subset"), cex.main = .9)
  dev.off()
}
message("Results: ", RESDIR)
RSCRIPT
echo "Done: $CE_MODEL_OUTDIR"
