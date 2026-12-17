# Combine CE_combination_regression runs into one PDF per tissue x pathology.
# Usage: Rscript CE_model_panels.R <ce_model_full dir>
# Expects run folders named {neuronal|glial}_{all|als}_{nocov|cov}_{ordinal4|binary}.
# Each PDF: 2 rows (ordinal4, binary) x 4 columns (all/no cov, all/cov, ALS/no cov, ALS/cov).
args <- commandArgs(TRUE)
D <- if (length(args)) args[1] else "."
wrap_text <- function(x, cex, frac = .93) unlist(lapply(x, function(s) {   # wrap text to the open device's width
  ind0 <- sub("^( *).*$", "\\1", s); ind <- ind0; words <- strsplit(sub("^ +", "", s), " +")[[1]]
  out <- character(0); cur <- ""; maxw <- par("din")[1] * frac
  for (w in words) { cand <- if (nzchar(cur)) paste(cur, w) else w
    if (nzchar(cur) && strwidth(paste0(ind, cand), units = "inches", cex = cex) > maxw) {
      out <- c(out, paste0(ind, cur)); cur <- w; ind <- paste0(ind0, "  ") } else cur <- cand }
  c(out, paste0(ind, cur)) }))
rd <- function(f) if (file.exists(f)) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL

cols <- list(c("all", "nocov"), c("all", "cov"), c("als", "nocov"), c("als", "cov"))
col_lab <- c("All subjects, no covariates", "All subjects + age/sex/PMI",
             "ALS only, no covariates", "ALS only + age/sex/PMI")
rows <- c("ordinal4", "binary")
row_lab <- c(ordinal4 = "4-level ordinal", binary = "binary (Absent vs any; C-index = AUC)")

runs <- list()
for (P in c("neuronal", "glial")) for (O in rows) for (cc in cols) {
  r <- file.path(D, paste(P, cc[1], cc[2], O, sep = "_"))
  runs[[basename(r)]] <- list(summ = rd(file.path(r, "cv_summary_by_subset.tsv")),
                              nest = rd(file.path(r, "nested_cv_summary.tsv")),
                              freq = rd(file.path(r, "nested_cv_selection_frequency.tsv")),
                              size = rd(file.path(r, "sample_size_by_tissue.tsv")))
}
tissues <- sort(unique(unlist(lapply(runs, function(x) x$summ$tissue))))

panel <- function(x, t, main, pc = "#487895") {
  s <- if (!is.null(x$summ)) x$summ[x$summ$tissue == t, ] else NULL
  sz <- if (!is.null(x$size)) x$size[x$size$tissue == t, ] else NULL
  if (is.null(s) || !nrow(s)) {
    plot.new(); title(main, cex.main = .85)
    text(.5, .5, paste0("not run\n", if (!is.null(sz) && nrow(sz)) sz$status[1] else "no results"), col = "grey40")
    return(invisible())
  }
  s <- s[order(s$c_index_mean), ]
  nest <- x$nest$c_index_mean[x$nest$tissue == t]; nest_sd <- x$nest$c_index_sd[x$nest$tissue == t]
  fq <- x$freq[x$freq$tissue == t, ]; fq <- fq[order(-fq$fraction), ]
  y <- seq_len(nrow(s)); isnull <- s$n_ce == 0
  lo <- s$c_index_mean - s$c_index_sd; hi <- s$c_index_mean + s$c_index_sd
  plot(s$c_index_mean, y, xlim = c(0, 1), ylim = c(.5, nrow(s) + .5), yaxt = "n", type = "n", xlab = "CV C-index (mean +/- SD)", ylab = "")
  if (length(nest) && length(nest_sd) && is.finite(nest_sd))
    rect(nest - nest_sd, par("usr")[3], nest + nest_sd, par("usr")[4], col = adjustcolor("#c44e52", .13), border = NA)
  segments(pmax(lo, 0), y, pmin(hi, 1), y, col = ifelse(isnull, "grey50", pc))
  points(s$c_index_mean, y, pch = 19, cex = .8, col = ifelse(isnull, "grey50", pc))
  top <- fq$chosen[fq$fraction == max(c(fq$fraction, 0))]   # most-picked combination(s) in nested CV, ties all bold
  axis(2, at = y, labels = FALSE)
  mtext(sub("^null.*", "null", s$subset), side = 2, at = y, line = 1, las = 1, adj = 1, cex = .7 * par("cex"),
        font = ifelse(s$subset %in% top, 2, 1))
  abline(v = .5, lty = 2); if (length(nest)) abline(v = nest, col = "#c44e52", lty = 3, lwd = 1.5)
  n <- if (!is.null(sz) && nrow(sz)) sz$complete_panel[1] else NA
  st <- if (!is.null(sz) && nrow(sz)) sz$status[1] else ""
  title(main, cex.main = .85, line = 1.6)
  mtext(paste0("n=", n, if (st == "run_low_power") " (low power)" else "",
               " | nested=", if (length(nest)) sprintf("%.2f (optimism %.2f)", nest, max(s$c_index_mean[!isnull]) - nest) else "NA",
               " | picked ", if (nrow(fq)) paste0(paste(top, collapse = " / "), " ", round(100 * fq$fraction[1]), "%", if (length(top) > 1) " each" else "") else "NA"),
        side = 3, line = .4, cex = .6)
}

for (P in c("neuronal", "glial")) for (t in tissues) {
  have <- any(sapply(rows, function(O) any(sapply(cols, function(cc)
    !is.null(runs[[paste(P, cc[1], cc[2], O, sep = "_")]]$summ) &&
      t %in% runs[[paste(P, cc[1], cc[2], O, sep = "_")]]$summ$tissue))))
  if (!have) next
  f <- file.path(D, paste0(t, "_", P, "_all_models.pdf"))
  pdf(f, width = 17, height = 9)
  leg <- wrap_text("Bold label = combination(s) picked most often by nested CV (ties all bold); blue = 4-level ordinal, purple = binary; grey = null model (no cryptic exons; age/sex/PMI only in covariate columns); black dashed = 0.5 (chance); red dotted = nested-CV estimate for 'pick the best combination' (shaded band = +/- 1 SD across repeats); optimism = top dot minus nested estimate", cex = .7)
  par(mfrow = c(2, 4), mar = c(4, 9.5, 3.2, 1), oma = c(length(leg) + .5, 2.5, 3, 0))
  for (O in rows) for (i in seq_along(cols)) {
    cc <- cols[[i]]
    panel(runs[[paste(P, cc[1], cc[2], O, sep = "_")]], t, paste0(LETTERS[(match(O, rows) - 1) * 4 + i], ". ", col_lab[i]),
          pc = if (O == "binary") "#7b4ea3" else "#487895")
  }
  mtext(paste0(t, " | ", P, " pTDP-43"), outer = TRUE, line = 1, font = 2, cex = 1.1)
  mtext(leg, side = 1, outer = TRUE, line = .3 + seq_along(leg) - 1, cex = .7)
  mtext(row_lab, side = 2, outer = TRUE, at = c(.75, .25), line = .8, font = 2, cex = .85)
  dev.off(); message("Wrote ", f)
}
