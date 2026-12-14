#!/usr/bin/env Rscript
###########################################
# _sQTL_boxplot_LINEAR_CROSS.R
# Visualizes Genotype Groups vs Splicing Intron PSI Values Across ALS/Control Status
# Interaction Layout: Split Boxplots (Controls, ALS) + Interaction Slope Overlay
# Converts PLINK counted-allele dosage to ALT dosage for plotting
###########################################

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(TRUE)
if (length(args) < 7) {
  stop("Usage: Rscript _sQTL_boxplot_LINEAR_CROSS.R <pairs_file> <snp_file> <psi_file> <cov_file> <snp_loc> <out_dir> <tissue>")
}

GSfile    <- args[1]
snp_file  <- args[2]
psi_file  <- args[3]
cov_file  <- args[4]
snp_loc   <- args[5]
out_dir   <- args[6]
tissue    <- args[7]

# STMN2 mode: continuous and genotype-category companion plots.
if (identical(Sys.getenv("INTERACTION_VARIABLE", "is_als"), "STMN2_z")) {
  pairs <- fread(GSfile, header=TRUE)
  if (ncol(pairs)<2) stop("Pairs file must have phenotype and SNP columns")
  setnames(pairs, names(pairs)[1:2], c("phenotype_id","snpid"))

  if (!nrow(pairs)) { message("No pairs to plot"); quit(save="no", status=0) }
  # Use the covariate-adjusted interaction statistics from the QTL scan.
  mode <- if (Sys.getenv("STMN2_ADJUST_DIAGNOSIS", "1") == "0") "interaction_results_filtered_no_diagnosis" else "interaction_results_filtered"
  default_result <- file.path(dirname(psi_file), mode, paste0(tissue, "_sQTL.full_annotated.txt"))
  result_file <- Sys.getenv("STMN2_RESULTS_FILE", default_result)
  if (!file.exists(result_file)) stop("Missing interaction results: ", result_file)
  required <- c("geneid", "snpid", "beta", "p-value")
  header <- names(fread(result_file, nrows=0))
  if (!all(required %in% header)) stop("Interaction results require geneid, snpid, beta, p-value")
  results <- fread(result_file, select=required, colClasses=list(character=c("geneid", "snpid")))
  if (anyDuplicated(results[,.(geneid,snpid)])) stop("Duplicate phenotype/SNP pairs in interaction results")
  result_indices <- match(paste(pairs$phenotype_id,pairs$snpid,sep="\t"), paste(results$geneid,results$snpid,sep="\t"))
  if (anyNA(result_indices)) stop("Some plotted pairs are missing from interaction results")
  stats <- results[result_indices]
  pv <- suppressWarnings(as.numeric(stats[["p-value"]])); beta <- suppressWarnings(as.numeric(stats[["beta"]]))
  if (any(!is.finite(pv) | pv < 0 | pv > 1 | !is.finite(beta))) stop("Invalid interaction p-value or beta")
  rm(results)

  # GENCODE v49 gene-body overlaps for the selected event intervals.
  # Report all annotated gene names on either strand; the event need not be
  # annotated as a transcript itself. chr-prefixed and unprefixed names match.
  gene_subtitles <- function(event_ids, event_type) {
    gtf_path <- path.expand(Sys.getenv("GTF", "~/donglab/references/genome/Homo_sapiens/UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf"))
    if (!file.exists(gtf_path)) stop("GENCODE GTF not found: ", gtf_path)
    event_ids <- unique(as.character(event_ids))
    parse_event <- function(id) {
      pattern <- if (event_type == "splicing") "^([^:]+):[+-]:([0-9]+)-([0-9]+)$" else "^([^:]+):([0-9]+)-([0-9]+):[+-]$"
      parts <- regmatches(id, regexec(pattern, id, perl=TRUE))[[1]]
      if (length(parts) != 4L) stop("Cannot parse event coordinates: ", id)
      start <- as.numeric(parts[3]); end <- as.numeric(parts[4])
      if (!is.finite(start) || !is.finite(end) || start < 0 || end < start) stop("Invalid event coordinates: ", id)
      # circRNA IDs use BED-style zero-based start and exclusive end.
      # The splicing matrix preserves the LeafCutter PSI coordinate values.
      if (event_type == "circ") start <- start + 1
      if (start > end) stop("Empty event interval: ", id)
      list(chr=sub("^chr", "", parts[2], ignore.case=TRUE), start=start, end=end)
    }
    events <- lapply(event_ids, parse_event)
    overlaps <- setNames(vector("list", length(event_ids)), event_ids)
    con <- if (grepl("[.]gz$", gtf_path, ignore.case=TRUE)) gzfile(gtf_path, "rt") else file(gtf_path, "rt")
    on.exit(close(con), add=TRUE)
    gene_features <- 0L
    repeat {
      lines <- readLines(con, n=50000L, warn=FALSE)
      if (!length(lines)) break
      lines <- lines[!startsWith(lines, "#") & grepl("\tgene\t", lines, fixed=TRUE)]
      for (line in lines) {
        fields <- strsplit(line, "\t", fixed=TRUE)[[1]]
        if (length(fields) < 9L || fields[3] != "gene") next
        gene_features <- gene_features + 1L
        gene_chr <- sub("^chr", "", fields[1], ignore.case=TRUE)
        lo <- suppressWarnings(as.numeric(fields[4])); hi <- suppressWarnings(as.numeric(fields[5]))
        if (!is.finite(lo) || !is.finite(hi) || hi < lo) stop("Invalid GTF gene coordinates")
        match_name <- regmatches(fields[9], regexec("(?:^|;[[:space:]]*)gene_name[[:space:]]+\\\"([^\\\"]+)\\\"", fields[9], perl=TRUE))[[1]]
        if (length(match_name) < 2L || !nzchar(match_name[2])) next
        for (i in seq_along(events)) {
          e <- events[[i]]
          if (identical(toupper(e$chr), toupper(gene_chr)) && e$start <= hi && e$end >= lo)
            overlaps[[i]] <- c(overlaps[[i]], match_name[2])
        }
      }
    }
    if (!gene_features) stop("No gene features found in GTF: ", gtf_path)
    setNames(vapply(overlaps, function(x) if (length(x)) paste(sort(unique(x)), collapse="; ") else "No annotated genes", character(1)), event_ids)
  }
  event_genes <- gene_subtitles(pairs$phenotype_id, "splicing")

  geno <- fread(snp_file); pheno <- fread(psi_file); covar <- fread(cov_file); loc <- fread(snp_loc)
  setnames(geno,1,"snpid"); setnames(pheno,1,"phenotype_id"); setnames(covar,1,"id")
  ids <- names(pheno)[-1]
  if (anyDuplicated(ids) || !identical(ids,names(geno)[-1]) || !identical(ids,names(covar)[-1])) stop("Sample IDs/order mismatch")
  zr <- covar[id=="STMN2_z"]; dr <- covar[id=="is_als"]
  if (nrow(zr)!=1 || nrow(dr)!=1) stop("Expected one STMN2_z and is_als row")
  z <- as.numeric(unlist(zr[,-1,with=FALSE],use.names=FALSE)); dx <- as.numeric(unlist(dr[,-1,with=FALSE],use.names=FALSE))
  if (any(!is.finite(z)) || sd(z)==0 || anyNA(dx) || any(!dx %in% c(0,1))) stop("Invalid covariates")
  scores <- fread(file.path(dirname(psi_file),"stmn2_scores.tsv"))
  if (anyDuplicated(scores$donor) || !setequal(scores$donor,ids)) stop("STMN2 score sample mismatch")
  scores <- scores[match(ids,donor)]; reads <- as.numeric(scores$cryptic_reads)
  if(any(!is.finite(reads)) || any(reads<0)) stop("Invalid cryptic counts")
  raw <- Sys.getenv("EQTL_RAW_FILE",file.path(path.expand("~/donglab/data"),Sys.getenv("EXPERIMENT","target_ALS"),"QTL/plink/joint_all_chrs_matrixEQTL.raw"))
  raw_cols <- scan(raw,what=character(),nlines=1,quiet=TRUE)
  raw_cols <- raw_cols[grepl("^[^:]+:[0-9]+:[ACGT]+:[ACGT]+_[ACGT]+$",raw_cols)]
  alleles <- data.table(raw_col=raw_cols)
  alleles[,c("variant","counted"):=tstrsplit(raw_col,"_",fixed=TRUE)]
  alleles[,c("chr","pos","ref","alt"):=tstrsplit(variant,":",fixed=TRUE)]
  alleles[,chr:=sub("^chr","",chr)]
  loc[,`:=`(chr_key=sub("^chr","",as.character(chr)),pos_key=as.character(pos))]
  alleles <- merge(loc[,.(snpid,chr_key,pos_key)],alleles[,.(chr_key=chr,pos_key=pos,ref,alt,counted)],by=c("chr_key","pos_key"),all.x=TRUE)
  setindexv(geno,"snpid"); setindexv(pheno,"phenotype_id"); setindexv(alleles,"snpid")
  for (style in c("interaction","genotype_category")) {
    file <- file.path(out_dir,paste0(tissue,"_STMN2_",style,"_plots.pdf")); pdf(file,width=9,height=7); made <- 0L
    for (i in seq_len(nrow(pairs))) {
      event <- as.character(pairs$phenotype_id[i]); snp <- as.character(pairs$snpid[i])
      pr <- pheno[list(event),on="phenotype_id",nomatch=NULL]; gr <- geno[list(snp),on="snpid",nomatch=NULL]; a <- alleles[list(snp),on="snpid",nomatch=NULL]
      if (nrow(pr)!=1 || nrow(gr)!=1 || nrow(a)!=1 || is.na(a$counted[1]) || !(a$counted[1] %in% c(a$ref[1],a$alt[1]))) { message("Skipping ",event," / ",snp,": missing or ambiguous allele mapping"); next }
      y <- as.numeric(unlist(pr[,-1,with=FALSE],use.names=FALSE)); g <- as.numeric(unlist(gr[,-1,with=FALSE],use.names=FALSE)); if (a$counted[1]==a$ref[1]) g <- 2-g
      ok <- is.finite(y)&is.finite(g)&is.finite(z)&g %in% c(0,1,2); if(sum(ok)<5) next
      if (any(y[ok] < 0 | y[ok] > 1)) stop("Expected phenotype fractions in [0, 1]")
      yy<-100*y[ok]; gg<-g[ok]; zz<-z[ok]; status<-dx[ok]; rg<-ifelse(reads[ok]>=2,2L,1L)
      if (style=="interaction") {
        cols<-c("#1b6ca8","#dd7a21","#8b4ca5"); par(mar=c(5,4,5,12),xpd=FALSE)
        plot(zz,yy,type="n",xlab="STMN2 cryptic fraction (cohort z-score)",ylab="Splicing junction PSI (%)",main=paste(event,"|",snp),sub="Descriptive, unadjusted fits")
        mtext(event_genes[[event]], side=3, line=0.25, cex=0.5*par("cex.main"))
        points(zz,yy,col=cols[gg+1],pch=ifelse(status==1,16,1),cex=.7)
        for(k in 0:2) { use<-gg==k; if(sum(use)>=3 && length(unique(zz[use]))>=2) abline(lm(yy[use]~zz[use]),col=cols[k+1],lwd=2) }
        names3<-c(paste0("Ref/Ref ",a$ref[1],"/",a$ref[1]),paste0("Het ",a$ref[1],"/",a$alt[1]),paste0("Hom Alt ",a$alt[1],"/",a$alt[1]))
        legend("topright",inset=c(-.34,0),xpd=NA,legend=paste0(names3," (n=",tabulate(gg+1,3),")"),col=cols,pch=16,bty="n",cex=.7)
        legend("topright",inset=c(-.34,.25),xpd=NA,legend=c("ALS","Control"),pch=c(16,1),bty="n",cex=.8)
      } else {
        cols<-c("#1b6ca8","#d66a15"); par(mar=c(9,4.5,5,11),xpd=FALSE)
        plot(NA,xlim=c(.65,3.35),ylim=c(0,100),xaxt="n",xlab="",ylab="Splicing junction PSI (%)",main=paste(event,"|",snp))
        mtext(event_genes[[event]], side=3, line=0.25, cex=0.5*par("cex.main"))
        axis(1,at=1:3,labels=FALSE); cnt<-table(factor(gg,levels=0:2),factor(rg,levels=1:2))
        mtext(c("Ref/Ref","Het","Hom Alt"),side=1,at=1:3,line=1.1,cex=.8)
        mtext(c(paste0(a$ref[1],"/",a$ref[1]),paste0(a$ref[1],"/",a$alt[1]),paste0(a$alt[1],"/",a$alt[1])),side=1,at=1:3,line=2,cex=.8)
        mtext(paste0("<2: ",cnt[,1]," | ≥2: ",cnt[,2]),side=1,at=1:3,line=2.9,cex=.8); mtext("Genotype",side=1,line=4.5)
        for(j in 0:2) for(k in 1:2) { v<-yy[gg==j & rg==k]; if(!length(v)) next; b<-boxplot.stats(v)$stats; xp<-j+1+ifelse(k==1,-.12,.12); rect(xp-.10,b[2],xp+.10,b[4],col=adjustcolor(cols[k],alpha.f=.16),border=cols[k]); segments(xp-.10,b[3],xp+.10,b[3],col=cols[k]); segments(xp,b[1],xp,b[2],col=cols[k]); segments(xp,b[4],xp,b[5],col=cols[k]) }
        set.seed(i); points(gg+1+ifelse(rg==1,-.12,.12)+runif(length(yy),-.09,.09),yy,col=cols[rg],pch=ifelse(status==1,16,1),cex=.7)
        for(k in 1:2) { means<-vapply(0:2,function(j) { v<-yy[gg==j & rg==k]; if(length(v)) mean(v) else NA_real_ },numeric(1)); positions<-1:3+ifelse(k==1,-.12,.12); for(j in 1:2) if(is.finite(means[j]) && is.finite(means[j+1])) segments(positions[j],means[j],positions[j+1],means[j+1],col=cols[k],lwd=2); points(positions,means,col=cols[k],pch=18) }
        legend("topright",inset=c(-.34,0),xpd=NA,legend=c("<2 cryptic reads","≥2 cryptic reads"),col=cols,pch=16,lty=1,bty="n",cex=.75)
        legend("topright",inset=c(-.34,.2),xpd=NA,legend=c("ALS","Control"),pch=c(16,1),bty="n",cex=.75)
        mtext("Threshold precedent: Truncated stathmin-2 is a marker of TDP-43 pathology. J Clin Invest 2020; doi:10.1172/JCI139741",side=1,line=6.2,cex=.5)
      }
      # Beta is for the PLINK-counted allele and remains on the model's fraction scale.
      legend("topright", legend=c(paste0("Interaction p = ",format.pval(pv[i],digits=3,eps=0)), paste0("Beta = ",formatC(beta[i],digits=3,format="g")," (counted ",a$counted[1],")")), bty="n", cex=.68)
      made<-made+1L
    }
    dev.off(); message(style," plots: ",made,"; ",file)
  }
  quit(save="no",status=0)
}

# TargetALS remains the default for legacy runs.
experiment <- Sys.getenv("EXPERIMENT", "target_ALS")
if (!experiment %in% c("target_ALS", "answer_ALS")) {
  stop("EXPERIMENT must be target_ALS or answer_ALS.")
}

RAW_FILE <- file.path(
  path.expand("~/donglab/data"),
  experiment,
  "QTL",
  "plink",
  "joint_all_chrs_matrixEQTL.raw"
)

out_file_std <- file.path(out_dir, paste0(tissue, "_all_sig_sQTL_Interaction_boxplots.pdf"))
out_file_col <- file.path(out_dir, paste0(tissue, "_all_sig_sQTL_Interaction_boxplots_colored.pdf"))

# Read 2-column sQTL pairs file (junction_id, snpid)
pairs <- fread(GSfile, header=FALSE, col.names=c("junction_id", "snpid"))

message("# Loading genomic matrices...")
snp_mat <- fread(snp_file, header=TRUE)
psi_mat <- fread(psi_file, header=TRUE)
cov_mat <- fread(cov_file, header=TRUE)
snp_map <- fread(snp_loc, header=TRUE)

# Standardize internal matrix headers
if ("geneid" %in% names(psi_mat)) setnames(psi_mat, "geneid", "junction_id")
setnames(psi_mat, names(psi_mat)[1], "junction_id")
setnames(snp_mat, names(snp_mat)[1], "snpid")

# Recover REF/ALT + PLINK-counted allele from RAW header
raw_cols <- scan(RAW_FILE, what=character(), nlines=1, quiet=TRUE)
raw_cols <- raw_cols[grepl("^[^:]+:[0-9]+:[ACGT]+:[ACGT]+_[ACGT]+$", raw_cols)]

alleles <- data.table(raw_col=raw_cols)
alleles[, c("variant", "counted") := tstrsplit(raw_col, "_", fixed=TRUE)]
alleles[, c("chr", "pos", "ref", "alt") := tstrsplit(variant, ":", fixed=TRUE)]
alleles[, chr := sub("^chr", "", chr)]

snp_map[, `:=`(chr_key=sub("^chr", "", as.character(chr)), pos_key=as.character(pos))]
alleles <- merge(
  snp_map[, .(snpid, chr_key, pos_key)],
  alleles[, .(chr_key=chr, pos_key=pos, ref, alt, counted)],
  by=c("chr_key", "pos_key"), all.x=TRUE
)

message(sprintf("# Allele mappings recovered: %d / %d SNPs",
                sum(!is.na(alleles$counted)), nrow(alleles)))

message(sprintf("# Pairs to plot: %d", nrow(pairs)))
message(sprintf("# SNP matrix: %d SNPs x %d samples", nrow(snp_mat), ncol(snp_mat)-1))
message(sprintf("# Splicing (PSI) matrix: %d junctions x %d samples", nrow(psi_mat), ncol(psi_mat)-1))

# Determine case/control status.
sample_ids <- names(psi_mat)[-1]

if (experiment == "answer_ALS") {
  status <- ifelse(
    grepl("^CASE-", sample_ids, ignore.case=TRUE), "ALS",
    ifelse(grepl("^CTRL-", sample_ids, ignore.case=TRUE), "Control", NA_character_)
  )

  if (anyNA(status)) {
    stop(
      "Could not assign AnswerALS CASE/CTRL status for: ",
      paste(sample_ids[is.na(status)], collapse=", ")
    )
  }

  als_vals <- as.integer(status == "ALS")
} else {
  # TargetALS keeps its existing is_als covariate behavior.
  cov_first_col <- names(cov_mat)[1]
  als_row <- cov_mat[get(cov_first_col) == "is_als", ]

  if (nrow(als_row) == 0) {
    message("# WARNING: 'is_als' row not found in covariates file! Defaulting to Control status.")
    als_vals <- rep(0, ncol(cov_mat) - 1)
  } else {
    als_vals <- as.numeric(unlist(als_row[, -1, with=FALSE], use.names=FALSE))
  }
}

# Jitter plotting definitions
p_colors <- ifelse(als_vals > 0.5, "red", "#9932CC")
p_shapes <- ifelse(als_vals > 0.5, 16, 18)
p_sizes  <- ifelse(als_vals > 0.5, 0.7, 1.1)

run_plotting <- function(pdf_path, use_status_colors=FALSE) {
    pdf(pdf_path, width=14, height=5.5)
    plots_made <- 0
    pairs_skipped <- 0

    for (i in seq_len(nrow(pairs))) {
        G <- pairs$junction_id[i]
        S <- pairs$snpid[i]

        psi_row <- psi_mat[junction_id == G]
        snp_row <- snp_mat[snpid == S]

        if (nrow(psi_row) == 0 || nrow(snp_row) == 0) {
            pairs_skipped <- pairs_skipped + 1
            next
        }

        psi_vals <- as.numeric(unlist(psi_row[, -1, with=FALSE], use.names=FALSE))
        snp_vals <- as.numeric(unlist(snp_row[, -1, with=FALSE], use.names=FALSE))

        if (length(psi_vals) == 0 || length(snp_vals) == 0 || length(psi_vals) != length(snp_vals)) {
            pairs_skipped <- pairs_skipped + 1
            next
        }

        # Convert PLINK counted-allele dosage -> ALT dosage
        a <- alleles[snpid == S]

        if (nrow(a) != 1 || is.na(a$counted[1]) || !(a$counted[1] %in% c(a$ref[1], a$alt[1]))) {
            message("# WARNING: allele orientation unavailable for ", S, "; skipping.")
            pairs_skipped <- pairs_skipped + 1
            next
        }

        if (a$counted[1] == a$ref[1]) snp_vals <- 2 - snp_vals

        df <- data.frame(
            splicing=psi_vals,
            SNP=snp_vals,
            Status=ifelse(als_vals > 0.5, "ALS", "Control"),
            p_col=if(use_status_colors) p_colors else rep("darkred", length(psi_vals)),
            p_pch=if(use_status_colors) p_shapes else rep(16, length(psi_vals)),
            p_cex=if(use_status_colors) p_sizes else rep(0.7, length(psi_vals)),
            stringsAsFactors=FALSE
        )

        df <- df[!is.na(df$SNP) & !is.na(df$splicing), ]

        if (nrow(df[df$Status == "ALS", ]) < 3 || nrow(df[df$Status == "Control", ]) < 3) {
            pairs_skipped <- pairs_skipped + 1
            next
        }

        # Interaction term p-value calculation (Genotype x Status)
        get_interaction_p <- function(data) {
            tryCatch({
                fit <- lm(splicing ~ SNP * factor(Status), data=data)
                p_val <- summary(fit)$coefficients["SNP:factor(Status)Control", 4]
                formatC(p_val, format="e", digits=3)
            }, error=function(e) "NA")
        }

        # 3-Panel Layout: Controls Boxplot, ALS Boxplot, Regression Slope Comparison
        par(mfrow=c(1,3), mar=c(5,4,4,1), oma=c(0,0,3,0))

        # 1. Controls Boxplot
        df_ctrl <- df[df$Status == "Control", ]
        ctrl_counts <- table(factor(df_ctrl$SNP, levels=0:2))
        ctrl_labels <- paste0(c("Ref/Ref", "Het", "Hom Alt"), "\n(N=", ctrl_counts, ")")
        df_ctrl$SNP_f <- factor(df_ctrl$SNP, levels=0:2, labels=ctrl_labels)

        boxplot(splicing ~ SNP_f, data=df_ctrl, col="lightblue", outline=FALSE,
                ylab="Splicing Level (PSI)", xlab="Genotype", main="Controls Only")
        points(jitter(as.numeric(df_ctrl$SNP_f), amount=0.15), df_ctrl$splicing,
               pch=df_ctrl$p_pch, col=df_ctrl$p_col, cex=df_ctrl$p_cex)

        # 2. ALS Boxplot
        df_als <- df[df$Status == "ALS", ]
        als_counts <- table(factor(df_als$SNP, levels=0:2))
        als_labels <- paste0(c("Ref/Ref", "Het", "Hom Alt"), "\n(N=", als_counts, ")")
        df_als$SNP_f <- factor(df_als$SNP, levels=0:2, labels=als_labels)

        boxplot(splicing ~ SNP_f, data=df_als, col="lightpink", outline=FALSE,
                ylab="Splicing Level (PSI)", xlab="Genotype", main="ALS Only")
        points(jitter(as.numeric(df_als$SNP_f), amount=0.15), df_als$splicing,
               pch=df_als$p_pch, col=df_als$p_col, cex=df_als$p_cex)

        # 3. Interaction Slope Visualization
        plot(df$SNP, df$splicing, type="n", xaxt="n", xlab="Genotype",
             ylab="Splicing Level (PSI)", main="Interaction Slope Context",
             sub=paste("Interaction p =", get_interaction_p(df)),
             col.sub="darkblue", font.sub=2)

        axis(1, at=0:2, labels=c("Ref/Ref", "Het", "Hom Alt"))

        # Jitter points
        points(jitter(df$SNP, amount=0.08), df$splicing,
               pch=df$p_pch, col=df$p_col, cex=df$p_cex)

        # Add regression fits per cohort
        tryCatch({
            abline(lm(splicing ~ SNP, data=df_ctrl), col="#9932CC", lwd=3)
            abline(lm(splicing ~ SNP, data=df_als), col="red", lwd=3)
        }, error=function(e) NULL)

        legend("topright", legend=c("ALS Slope", "Control Slope"),
               col=c("red", "#9932CC"), lty=1, lwd=3, bty="n", cex=0.8)

        # Page Header
        mtext(
            paste("Junction:", G, "| SNP:", S, "| REF:", a$ref[1], "| ALT:", a$alt[1]),
            outer=TRUE, cex=1.1, font=2, line=0.5
        )

        plots_made <- plots_made + 1
    }

    dev.off()
    message(sprintf("# Interaction sQTL plots generated: %d, skipped: %d", plots_made, pairs_skipped))
}

message(paste("# Processing", nrow(pairs), "interaction junction-SNP pairs..."))
run_plotting(out_file_std, FALSE)
run_plotting(out_file_col, TRUE)
message("Done.")
