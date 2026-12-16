#!/usr/bin/env Rscript
# Re-fit cis splice-junction QTL pairs with host-gene expression as covariates.
#
# For every SNP-junction pair in Matrix eQTL's cis output, fits the same model
# Matrix eQTL used (unadjusted) and the same model plus every annotated host
# gene's expression (adjusted). Interaction runs also add host gene x
# interaction-variable terms. Works for standard, is_als and STMN2_z runs.
#
# Host genes: every same-strand GENCODE gene containing the full junction span
# (same rule as build_splicing_matrix_for_QTL.sh), matched by Ensembl ID.
# Host-gene expression: TPM read from each selected RNA sample's
# normalization.tab, rank-based inverse-normal transformed within donors.
#
# Fits are exact OLS (Frisch-Waugh-Lovell): per junction, the non-SNP design is
# factored once and all of that junction's SNPs are fitted together.
#
# Usage: Rscript _splicing_host_gene_adjust.R cis.txt snp.txt expression.txt \
#          covariates.txt selected_samples.tsv base_dir run_type output_prefix
# Env:   INTERACTION_VARIABLE (is_als|STMN2_z), STMN2_ADJUST_DIAGNOSIS (0|1), GTF
suppressPackageStartupMessages(library(data.table))

a <- commandArgs(TRUE)
if (length(a) != 8L) stop("Usage: _splicing_host_gene_adjust.R cis.txt snp.txt expression.txt covariates.txt selected_samples.tsv base_dir run_type output_prefix")
cis_file <- a[1]; snp_file <- a[2]; expr_file <- a[3]; cov_file <- a[4]
sel_file <- a[5]; base_dir <- a[6]; run_type <- a[7]; prefix <- a[8]
if (!run_type %in% c("standard", "interaction")) stop("run_type must be standard or interaction")
gtf <- Sys.getenv("GTF", file.path(Sys.getenv("HOME"),
  "donglab/references/genome/Homo_sapiens/UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf"))
for (f in c(cis_file, snp_file, expr_file, cov_file, sel_file, gtf))
  if (!file.exists(f) || file.size(f) == 0) stop("Missing or empty input: ", f)
strip_version <- function(x) sub("\\.[0-9]+(_PAR_Y)?$", "\\1", x)

# ── Covariates: same rows Matrix eQTL used ─────────────────────────────
cov <- fread(cov_file, check.names = FALSE)
donors <- names(cov)[-1]
C <- t(as.matrix(cov[, -1, with = FALSE])); storage.mode(C) <- "double"
colnames(C) <- as.character(cov[[1]])
if (anyDuplicated(donors) || anyDuplicated(colnames(C)) || any(!is.finite(C))) stop("Invalid covariates")
inter_var <- NULL
if (run_type == "interaction") {
  inter_var <- Sys.getenv("INTERACTION_VARIABLE", "is_als")
  if (!inter_var %in% c("is_als", "STMN2_z")) stop("Unsupported INTERACTION_VARIABLE")
  if (inter_var == "STMN2_z") {
    adj <- Sys.getenv("STMN2_ADJUST_DIAGNOSIS", "1")
    if (!adj %in% c("0", "1")) stop("STMN2_ADJUST_DIAGNOSIS must be 0 or 1")
    if (adj == "0") C <- C[, colnames(C) != "is_als", drop = FALSE]
  }
  if (sum(colnames(C) == inter_var) != 1L) stop("Interaction covariate must occur exactly once: ", inter_var)
  I <- C[, inter_var]
}
n <- length(donors)
B0 <- cbind(intercept = 1, C)
message("Run: ", run_type, if (!is.null(inter_var)) paste0(" x ", inter_var), "; donors: ", n,
        "; covariates: ", ncol(C))

# ── Junction phenotype (already inverse-normal) ───────────────────────
ex <- fread(expr_file, check.names = FALSE)
if (!identical(names(ex)[-1], donors)) stop("Donor order differs between expression and covariates")
Y <- as.matrix(ex[, -1, with = FALSE]); storage.mode(Y) <- "double"
rownames(Y) <- as.character(ex[[1]]); rm(ex)
if (anyDuplicated(rownames(Y)) || any(!is.finite(Y))) stop("Invalid junction expression matrix")

# ── Pairs to re-fit ───────────────────────────────────────────────────
cis <- fread(cis_file, select = c("SNP", "gene", "beta", "t-stat", "p-value", "FDR"),
             colClasses = list(character = c("SNP", "gene")))
setnames(cis, c("snpid", "geneid", "beta_matrixeqtl", "t_matrixeqtl", "p_matrixeqtl", "FDR_matrixeqtl"))
if (!nrow(cis)) stop("No cis pairs to re-fit")
if (!all(cis$geneid %in% rownames(Y))) stop("cis output contains junctions missing from the expression matrix")
message("cis pairs: ", nrow(cis), "; junctions: ", uniqueN(cis$geneid), "; SNPs: ", uniqueN(cis$snpid))

# ── Genotypes: stream the SNP file, keep only SNPs in the cis output ──
need <- unique(cis$snpid)
G <- matrix(NA_real_, length(need), n, dimnames = list(need, NULL))
found <- logical(length(need))
con <- file(snp_file, "r")
h <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]
if (!identical(h[-1], donors)) { close(con); stop("Donor order differs between genotypes and covariates") }
repeat {
  lines <- readLines(con, n = 20000L)
  if (!length(lines)) break
  hit <- which(sub("\t.*", "", lines) %in% need)
  if (!length(hit)) next
  tab <- fread(text = lines[hit], header = FALSE, sep = "\t", na.strings = c("NA", ""),
               colClasses = list(character = 1L))
  if (ncol(tab) != n + 1L) { close(con); stop("Unexpected genotype row width") }
  m <- as.matrix(tab[, -1, with = FALSE]); storage.mode(m) <- "double"
  idx <- match(tab[[1]], need)
  G[idx, ] <- m; found[idx] <- TRUE
}
close(con)
if (!all(found)) stop(sum(!found), " cis SNPs missing from the genotype file")
# Matrix eQTL replaces missing genotypes with the SNP mean.
miss <- which(is.na(G), arr.ind = TRUE)
if (nrow(miss)) G[miss] <- rowMeans(G, na.rm = TRUE)[miss[, 1]]

# ── Host genes from the GTF ───────────────────────────────────────────
message("Reading genes from ", gtf)
gt <- fread(cmd = sprintf("awk -F'\\t' '$3==\"gene\"' %s", shQuote(gtf)), header = FALSE,
            sep = "\t", quote = "", colClasses = list(character = c(1L, 7L, 9L)))
genes <- gt[, .(chr = V1, strand = V7, start = as.numeric(V4), end = as.numeric(V5),
                gene_id = strip_version(sub('.*gene_id "([^"]+)".*', "\\1", V9)),
                gene_name = ifelse(grepl('gene_name "', V9), sub('.*gene_name "([^"]+)".*', "\\1", V9), ""))]
rm(gt)
if (anyDuplicated(genes$gene_id)) stop("Duplicated Ensembl IDs after removing version suffixes")
jn <- data.table(geneid = unique(cis$geneid))
jn[, c("chr", "strand", "span") := tstrsplit(geneid, ":", fixed = TRUE)]
jn[, c("left", "right") := lapply(tstrsplit(span, "-", fixed = TRUE), as.numeric)]
if (jn[, anyNA(left) || anyNA(right) || any(!strand %in% c("+", "-"))]) stop("Unexpected junction ID format")
jn[!startsWith(chr, "chr"), chr := paste0("chr", ifelse(chr == "MT", "M", chr))]
jn[, `:=`(s = left + 1, e = right)]
setkey(genes, chr, strand, start, end)
ov <- foverlaps(jn[, .(geneid, chr, strand, s, e)], genes,
                by.x = c("chr", "strand", "s", "e"), type = "within", nomatch = NULL)
host <- split(ov$gene_id, ov$geneid)
host_ids <- unique(ov$gene_id)
message("Junctions with >=1 host gene: ", length(host), " / ", nrow(jn), "; distinct host genes: ", length(host_ids))

# ── Host-gene TPM from each selected sample's normalization.tab ───────
sel <- fread(sel_file, colClasses = "character")
if (!all(c("donor_id", "sample_id") %in% names(sel)) || anyDuplicated(sel$donor_id)) stop("Invalid selected_samples.tsv")
if (!all(donors %in% sel$donor_id)) stop("Donors missing from selected_samples.tsv")
samples <- sel$sample_id[match(donors, sel$donor_id)]
read_tab <- function(path) {
  if (file.size(path) == 0) stop("Empty normalization.tab: ", path)
  tb <- fread(path, select = c("gene_id", "TPM"))
  tb[, gene_id := strip_version(gene_id)]
  if (anyDuplicated(tb$gene_id) || any(!is.finite(tb$TPM)) || any(tb$TPM < 0)) stop("Invalid TPM table: ", path)
  tb$TPM[match(host_ids, tb$gene_id)]
}
TPM <- matrix(NA_real_, n, length(host_ids), dimnames = list(donors, host_ids))
for (i in seq_len(n)) {
  s <- samples[i]
  paths <- unique(Sys.glob(file.path(base_dir, "*", "RNAseq", "Processed",
                                     unique(c(s, gsub("_", "-", s))), "normalization.tab")))
  if (!length(paths)) stop("No normalization.tab for sample ", s, " (donor ", donors[i], ")")
  v <- read_tab(paths[1])
  for (p in paths[-1]) if (!isTRUE(all.equal(v, read_tab(p)))) stop("Conflicting TPM for sample ", s, ": ", paste(paths, collapse = ", "))
  TPM[i, ] <- v
}
# Genes absent from normalization.tab in any sample cannot be used.
quantified <- colSums(is.na(TPM)) == 0
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
H <- matrix(NA_real_, n, length(host_ids), dimnames = list(donors, host_ids))
variable <- logical(length(host_ids)); names(variable) <- host_ids
for (k in which(quantified)) {
  x <- TPM[, k]
  if (max(x) > min(x)) { H[, k] <- int(x); variable[k] <- TRUE }
}
message("Host genes quantified: ", sum(quantified), "; variable across donors: ", sum(variable))

# ── Exact OLS for all SNPs of one junction at once ────────────────────
fit <- function(B, y, Gs) {
  q <- qr(B); yr <- qr.resid(q, y); syy <- sum(yr^2)
  a <- qr.resid(q, Gs); saa <- colSums(a^2); say <- colSums(a * yr)
  if (is.null(inter_var)) {
    df <- n - q$rank - 1
    beta <- say / saa; rss <- syy - beta * say; se <- sqrt(rss / df / saa)
  } else {
    b <- qr.resid(q, Gs * I)
    sbb <- colSums(b^2); sab <- colSums(a * b); sby <- colSums(b * yr)
    det <- saa * sbb - sab^2; df <- n - q$rank - 2
    beta <- (saa * sby - sab * say) / det
    rss <- syy - (sbb * say^2 - 2 * sab * say * sby + saa * sby^2) / det
    se <- sqrt(rss / df * saa / det)
  }
  bad <- !is.finite(se) | se <= 0
  beta[bad] <- NA; se[bad] <- NA
  t <- beta / se
  list(beta = beta, se = se, t = t, p = 2 * pt(-abs(t), df), df = rep(df, length(beta)))
}

# ── Re-fit, junction by junction ──────────────────────────────────────
cis[, row := .I]
by_j <- split(cis$row, cis$geneid)
res <- vector("list", length(by_j)); names(res) <- names(by_j)
gname <- setNames(genes$gene_name, genes$gene_id)
t0 <- Sys.time()
for (jj in seq_along(by_j)) {
  j <- names(by_j)[jj]; rows <- by_j[[j]]
  y <- Y[j, ]; Gs <- t(G[cis$snpid[rows], , drop = FALSE])
  u <- fit(B0, y, Gs)
  hg <- host[[j]]; used <- hg[variable[hg]]
  # Drop host genes whose transformed expression duplicates another's.
  if (length(used) > 1L) used <- used[!duplicated(t(H[, used, drop = FALSE]))]
  if (!length(hg)) status <- "no_annotated_host_gene"
  else if (!length(used)) status <- "host_gene_not_usable"
  else status <- "adjusted"
  if (status == "adjusted") {
    Hj <- H[, used, drop = FALSE]
    B1 <- if (is.null(inter_var)) cbind(B0, Hj) else cbind(B0, Hj, Hj * I)
    d <- fit(B1, y, Gs)
  } else d <- u
  res[[jj]] <- data.table(row = rows, status = status,
    host_gene_ids = paste(hg, collapse = ";"), host_gene_names = paste(gname[hg], collapse = ";"),
    host_genes_used = paste(used, collapse = ";"), n_host_genes_used = length(used),
    beta_unadj = u$beta, se_unadj = u$se, t_unadj = u$t, p_unadj = u$p,
    beta_adj = d$beta, se_adj = d$se, t_adj = d$t, p_adj = d$p, df_adj = d$df)
  if (jj %% 5000L == 0L) message("  ", jj, " / ", length(by_j), " junctions (",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}
out <- rbindlist(res)[cis, on = "row"]
setorder(out, row)
out[, row := NULL]

# Unadjusted fits reproduce Matrix eQTL; a mismatch means the models differ.
dev <- out[is.finite(t_unadj) & is.finite(t_matrixeqtl), max(abs(t_unadj - t_matrixeqtl) / pmax(1, abs(t_matrixeqtl)))]
message("Max relative difference, unadjusted t vs Matrix eQTL t: ", signif(dev, 3))
if (is.finite(dev) && dev > 1e-3) warning("Unadjusted fits do not reproduce Matrix eQTL; check covariates")

out[, attenuation := 1 - beta_adj / beta_unadj]
# BH within the saved cis pairs only (Matrix eQTL keeps p < pvOutputThreshold_cis).
out[, FDR_adj_cis := p.adjust(p_adj, method = "BH")]
setcolorder(out, c("snpid", "geneid", "status", "host_gene_names", "host_gene_ids", "host_genes_used",
  "n_host_genes_used", "beta_matrixeqtl", "t_matrixeqtl", "p_matrixeqtl", "FDR_matrixeqtl",
  "beta_unadj", "se_unadj", "t_unadj", "p_unadj", "beta_adj", "se_adj", "t_adj", "p_adj", "df_adj",
  "FDR_adj_cis", "attenuation"))
setorder(out, p_adj, na.last = TRUE)
outfile <- paste0(prefix, ".host_gene_adjusted.txt")
tmp <- paste0(outfile, ".tmp")
fwrite(out, tmp, sep = "\t", na = "NA")
file.rename(tmp, outfile)
sig <- out[!is.na(FDR_matrixeqtl) & FDR_matrixeqtl < 0.05]
message("Wrote ", outfile)
message("Status counts: ", paste(names(table(out$status)), table(out$status), sep = "=", collapse = ", "))
message("Matrix eQTL FDR<0.05 pairs: ", nrow(sig), "; still p_adj<0.05 after adjustment: ", sig[p_adj < 0.05, .N])
message("Pairs with FDR_adj_cis<0.05: ", out[FDR_adj_cis < 0.05, .N])
