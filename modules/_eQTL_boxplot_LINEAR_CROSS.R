#!/usr/bin/env Rscript
circ_mode <- identical(Sys.getenv("EQTL_MODE", "gene"), "circ")
splicing_mode <- identical(Sys.getenv("EQTL_MODE", "gene"), "splicing")
read_mode <- circ_mode || splicing_mode
###########################################
# _eQTL_boxplot_LINEAR_CROSS.R
# Diagnosis interaction expression plots; regression is descriptive and unadjusted
###########################################

suppressPackageStartupMessages({
  library(data.table)
})

# Shared helpers for STMN2-only pathology and genotype panels.
stmn2_select_pairs <- function(pairs, result_file, phenotype_col, output_dir, tissue) {
  if (!file.exists(result_file)) stop('Missing interaction results: ', result_file)
  h <- names(data.table::fread(result_file,nrows=0)); gene <- if ('geneid' %in% h) 'geneid' else if ('gene' %in% h) 'gene' else stop('Missing phenotype ID in results')
  snp <- if ('snpid' %in% h) 'snpid' else if ('SNP' %in% h) 'SNP' else stop('Missing SNP ID in results')
  if (!all(c('beta','p-value','FDR') %in% h)) stop('Results require beta, p-value, FDR')
  r <- data.table::fread(result_file,select=c(gene,snp,'beta','p-value','FDR'), colClasses=list(character=c(gene,snp)))
  data.table::setnames(r,c(gene,snp),c('event_id','snp_id'))
  r <- r[is.finite(beta)&is.finite(`p-value`)&is.finite(FDR)&FDR<0.05&`p-value`<0.05]
  if(anyDuplicated(r[,.(event_id,snp_id)])) stop('Duplicate significant SNP/phenotype results')
  r[, .abs_beta := abs(beta)]
  data.table::setorder(r,-.abs_beta,`p-value`,event_id,snp_id)
  r[, .abs_beta := NULL]
  allowed <- paste(pairs[[phenotype_col]], pairs[["snpid"]], sep="\t")
  r <- r[paste(event_id, snp_id, sep="\t") %in% allowed]
  if (identical(Sys.getenv("STMN2_PLOT_SET", "top30"), "top30")) r <- head(r, 30L)
  key <- paste(pairs[[phenotype_col]],pairs[['snpid']],sep='\t'); ix <- match(paste(r$event_id,r$snp_id,sep='\t'),key)
  if(anyNA(ix)) stop('Top FDR-significant pairs absent from provided pairs file: use the complete top_for_boxplot.txt')
  pairs <- pairs[ix]; pairs[, `:=`(.interaction_beta=r$beta,.interaction_p=r[['p-value']],.interaction_FDR=r$FDR)]
  data.table::fwrite(r,file.path(output_dir,paste0(tissue,'_STMN2_',Sys.getenv("STMN2_PLOT_SET", "top30"),'_selected_pairs_by_beta.tsv')),sep='\t')
  pairs
}
stmn2_pathology <- function(scores, sample_ids, tissue, expr_file, experiment) {
  n <- length(sample_ids); answer <- data.table::data.table(category=rep(NA_character_,n),match_type=rep(NA_character_,n))
  if(experiment!='target_ALS') return(answer)
  if(!all(c('donor','sample') %in% names(scores))) stop('STMN2 score file needs donor and sample')
  if(anyDuplicated(scores$donor)) stop('Duplicate donors in scores')
  idx <- match(sample_ids,scores$donor); if(anyNA(idx)) stop('Score donor matching failed')
  samples <- scores$sample[idx]; normalize <- function(x) toupper(gsub('-','_',trimws(as.character(x)),fixed=TRUE))
  path <- Sys.getenv('STMN2_PATHOLOGY_FILE', file.path(path.expand('~/donglab/data'),experiment,'QTL','tdp43_cryptic_splicing_events','tdp43_pathology_sample_matches.tsv'))
  if(!file.exists(path)) { warning('Pathology matches unavailable: ',path); return(answer) }
  x <- data.table::fread(path, colClasses='character'); needed <- c('dataset','tissue','sample','pathology_match','tdp43_neuronal')
  if(!all(needed %in% names(x))) stop('Pathology match table missing columns')
  x <- x[dataset=='target_ALS' & pathology_match %in% c('exact_sample','subject_tissue_different_specimen')]; x[, key:=normalize(sample)]
  reg <- rep(NA_character_,n); files <- c(file.path(dirname(expr_file),'sample_audit.tsv'),file.path(path.expand('~/donglab/data'),experiment,tissue,'eQTL','STMN2_CE_results','sample_audit.tsv'))
  for(f in unique(files[file.exists(files)])) { a <- data.table::fread(f); if(all(c('donor','region') %in% names(a))) { a <- a[donor %in% sample_ids & !is.na(region) & nzchar(region)]; if(anyDuplicated(a$donor)) stop('Duplicate region assignments in ',f); reg <- as.character(a$region[match(sample_ids,a$donor)]); break } }
  for(i in seq_len(n)) { tmp<-x[key==normalize(samples[i])]; if(!is.na(reg[i])) tmp<-tmp[tissue==reg[i]] else if(!tissue %in% c('Cortex','Spinal_Cord')) { target<-tissue; tmp<-tmp[tissue==target] } else next
    tmp<-tmp[tdp43_neuronal %in% c('Absent','Sparse','Moderate','Frequent')]; if(!nrow(tmp)||data.table::uniqueN(tmp$tdp43_neuronal)!=1L||data.table::uniqueN(tmp$tissue)!=1L) next
    answer$category[i]<-tmp$tdp43_neuronal[1]; answer$match_type[i]<-if(any(tmp$pathology_match=='exact_sample')) 'exact_sample' else 'subject_tissue_different_specimen'
  }; answer
}
# Drop genotype groupings with one non-empty group, or that split donors the same
# way as an earlier grouping. Additive is always kept.
stmn2_distinct_groupings <- function(v, use) {
  keep <- list(); seen <- character()
  for (a in v) {
    g <- a[[2]][use]; key <- paste(match(g, unique(g)), collapse=",")
    if (length(keep) && (length(unique(g)) < 2L || key %in% seen)) next
    keep <- c(keep, list(a)); seen <- c(seen, key)
  }
  keep
}
stmn2_extra_page <- function(y, genotype, read_counts, path, sample_ids, event, snp, beta, pv, counted, label, out_dir, tissue, collect=FALSE) {
  group <- ifelse(path$category %in% c('Absent','Sparse'),'Absent/Sparse',ifelse(path$category %in% c('Moderate','Frequent'),'Moderate/Frequent',NA_character_))
  rg<-ifelse(read_counts>=2,'>=2','<2'); ok<-is.finite(y)&is.finite(genotype)&genotype %in% 0:2 & is.finite(read_counts)
  old<-par(no.readonly=TRUE); on.exit(par(old),add=TRUE)
  panel <- function(g, lev, title, use) { v<-y[use]; g<-g[use]; r<-rg[use]; if(!length(v)) {plot.new(); title(main=title); text(.5,.5,'No matched observations'); return()}; lim<-if(grepl('PSI|Circularization',label)) c(0,100) else range(v); if(diff(lim)==0) lim<-lim+c(-.5,.5); plot(NA,xlim=c(.5,length(lev)+.5),ylim=lim,xaxt='n',xlab='',ylab=label,main=title); axis(1,at=seq_along(lev),labels=paste0(lev,'\n(n=',vapply(lev,function(x)sum(g==x,na.rm=TRUE),integer(1)),')')); for(j in seq_along(lev)) for(k in 1:2) { vals<-v[!is.na(g)&g==lev[j]&r==c('<2','>=2')[k]]; if(!length(vals)) next; xpos<-j+ifelse(k==1,-.16,.16); boxplot(vals,at=xpos,add=TRUE,axes=FALSE,boxwex=.25,col=adjustcolor(c('#1b6ca8','#d66a15')[k],alpha.f=.25),outline=FALSE); points(jitter(rep(xpos,length(vals)),amount=.06),vals,pch=16,cex=.45,col=c('#1b6ca8','#d66a15')[k]) }; legend('topright',legend=c('STMN2 reads <2','STMN2 reads >=2'),col=c('#1b6ca8','#d66a15'),pch=16,bty='n',cex=.6) }
  v<-list(list('Additive',c('Ref/Ref','Het','Hom Alt')[genotype+1],c('Ref/Ref','Het','Hom Alt')),list('Dominant Alt',ifelse(genotype==0,'Ref/Ref','Any Alt'),c('Ref/Ref','Any Alt')),list('Recessive Alt',ifelse(genotype==2,'Hom Alt','Non-Hom Alt'),c('Non-Hom Alt','Hom Alt')))
  v<-stmn2_distinct_groupings(v,ok)
  par(mfrow=if(length(v)==1L) c(1,2) else c(2,2),mar=c(5,4,3,1),oma=c(0,0,3,0))
  for(a in v) panel(a[[2]],a[[3]],a[[1]],ok)
  # Pathology does not depend on genotype grouping, so draw it once.
  panel(group,c('Absent/Sparse','Moderate/Frequent'),'Neuronal pTDP-43',ok&!is.na(group))
  mtext(paste0(event,' | ',snp,' | Interaction p = ',format.pval(pv,digits=3,eps=0),' | Beta = ',formatC(beta,digits=3,format='g'),' (counted ',counted,')'),outer=TRUE,line=1,cex=.8)
  if(collect) { o<-data.table::data.table(donor=sample_ids,event_id=event,snpid=snp,phenotype=y,alt_genotype=genotype,cryptic_reads=read_counts,pathology=path$category,pathology_group=group,pathology_match=path$match_type,plotted=ok); data.table::fwrite(o,file.path(out_dir,paste0(tissue,'_STMN2_',Sys.getenv("STMN2_PLOT_SET", "top30"),'_plot_sample_summary.tsv')),sep='\t',append=file.exists(file.path(out_dir,paste0(tissue,'_STMN2_',Sys.getenv("STMN2_PLOT_SET", "top30"),'_plot_sample_summary.tsv'))),col.names=!file.exists(file.path(out_dir,paste0(tissue,'_STMN2_',Sys.getenv("STMN2_PLOT_SET", "top30"),'_plot_sample_summary.tsv'))),na='NA') }
}

stmn2_write_group_summary <- function(out_dir,tissue) {
  f <- file.path(out_dir,paste0(tissue,"_STMN2_",Sys.getenv("STMN2_PLOT_SET", "top30"),"_plot_sample_summary.tsv")); if(!file.exists(f)) return(invisible(NULL))
  d <- data.table::fread(f); d <- d[plotted==TRUE]
  if (!nrow(d)) return(invisible(NULL))
  d[, cryptic_group := ifelse(cryptic_reads >= 2,"at least 2","fewer than 2")]
  v <- d[,.(n=.N,phenotype_mean=mean(phenotype),phenotype_median=median(phenotype)),by=.(event_id,snpid,alt_genotype,cryptic_group,pathology,pathology_group,pathology_match)]
  data.table::fwrite(v,file.path(out_dir,paste0(tissue,"_STMN2_",Sys.getenv("STMN2_PLOT_SET", "top30"),"_plot_group_summary.tsv")),sep="\t",na="NA")
}

args <- commandArgs(TRUE)
if (length(args) < 7) {
  stop("Usage: Rscript _eQTL_boxplot_LINEAR_CROSS.R <pairs_file> <snp_file> <expr_file> <cov_file> <snp_loc> <out_dir> <tissue>")
}

GSfile    <- args[1]
snp_file  <- args[2]
expr_file <- args[3]
cov_file  <- args[4]
snp_loc   <- args[5]
out_dir   <- args[6]
tissue    <- args[7]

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
RAW_FILE <- Sys.getenv("EQTL_RAW_FILE", RAW_FILE)

out_file_std <- file.path(out_dir, paste0(tissue, "_all_sig_Interaction_boxplots.pdf"))
out_file_col <- file.path(out_dir, paste0(tissue, "_all_sig_Interaction_boxplots_colored.pdf"))

pairs <- fread(GSfile, header=TRUE)
if (!all(c("geneid", "snpid") %in% names(pairs))) stop("Pairs file must have geneid and snpid columns after gene-name conversion")
if (!("gene_symbol" %in% names(pairs))) pairs[, gene_symbol := geneid]
if (identical(Sys.getenv("INTERACTION_VARIABLE", "is_als"), "STMN2_z")) {
  respath <- Sys.getenv("STMN2_RESULTS_FILE", file.path(out_dir, paste0(tissue,"_eQTL.full_annotated.txt")))
  pairs <- stmn2_select_pairs(pairs,respath,"geneid",out_dir,tissue)
  if (!nrow(pairs)) { message("No FDR-significant pairs"); quit(save="no",status=0) }
  unlink(file.path(out_dir,paste0(tissue,"_STMN2_",Sys.getenv("STMN2_PLOT_SET", "top30"),"_plot_sample_summary.tsv")))
}

# GENCODE annotation used by this pipeline; allow an explicit override.
if (!read_mode) {
  gtf <- path.expand(Sys.getenv("GTF", "~/donglab/references/genome/Homo_sapiens/UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf"))
  if (!file.exists(gtf)) {
    warning("GENCODE GTF not found; retaining existing gene labels: ",gtf)
  } else {
    wanted <- unique(sub("\\.[0-9]+$", "", as.character(pairs$geneid)))
    symbols <- list(); con <- if (grepl("\\.gz$", gtf, ignore.case=TRUE)) gzfile(gtf,"rt") else file(gtf,"rt")
    repeat {
      lines <- readLines(con,n=10000L,warn=FALSE)
      if (!length(lines)) break
      lines <- lines[!startsWith(lines,"#")]
      for (line in lines) {
        fields <- strsplit(line,"\t",fixed=TRUE)[[1]]
        if (length(fields)<9 || fields[3]!="gene") next
        id_match <- regexec('gene_id "([^";]+)"',fields[9]); id <- regmatches(fields[9],id_match)[[1]]
        name_match <- regexec('gene_name "([^";]+)"',fields[9]); nm <- regmatches(fields[9],name_match)[[1]]
        if (length(id)<2 || length(nm)<2) next
        key <- sub("\\.[0-9]+$","",id[2])
        if (key %in% wanted) symbols[[key]] <- unique(c(symbols[[key]],nm[2]))
      }
    }
    close(con)
    keys <- sub("\\.[0-9]+$","",as.character(pairs$geneid))
    # Resolve each unique gene once, then update the whole column in one operation.
    unique_keys <- unique(keys)
    mapped <- vapply(unique_keys, function(k) { v <- symbols[[k]]; if (length(v)==1L && nzchar(v)) v else NA_character_ }, character(1))
    found <- mapped[match(keys,unique_keys)]
    labels <- as.character(pairs$gene_symbol)
    labels[!is.na(found)] <- found[!is.na(found)]
    data.table::set(pairs, j="gene_symbol", value=labels)
    message("# Unique GTF gene symbols resolved: ",sum(!is.na(mapped)))
  }
}
if (read_mode) {
    if (nrow(pairs) == 0) { message("No selected RNA junction pairs to plot"); quit(status=0) }
    annotation_path <- file.path(dirname(expr_file), if (splicing_mode) "splicing_annotation.tsv" else "circ_annotation.tsv")
    if (file.exists(annotation_path)) {
        annotation <- fread(annotation_path)
        pairs <- merge(pairs, annotation, by="geneid", all.x=TRUE, sort=FALSE)
        pairs[, gene_symbol := ifelse(is.na(host_gene) | host_gene == "", geneid, paste0(host_gene, " | ", geneid))]
    } else { pairs[, gene_symbol := geneid] }
}
phenotype_label <- if (splicing_mode) "Splice junction RPM (inverse-normal transformed)" else if (circ_mode) "circRNA RPM (inverse-normal transformed)" else "Expression (Z-score)"

message("# Loading genomic matrices...")
snp_mat  <- fread(snp_file, header=TRUE)
expr_mat <- fread(expr_file, header=TRUE)
cov_mat  <- fread(cov_file, header=TRUE)
snp_map  <- fread(snp_loc, header=TRUE)

setnames(expr_mat, names(expr_mat)[1], "geneid")
setnames(snp_mat, names(snp_mat)[1], "snpid")

# ── Recover REF, ALT and PLINK-counted allele from RAW header ─────────
raw_cols <- scan(RAW_FILE, what=character(), nlines=1, quiet=TRUE)
raw_cols <- raw_cols[grepl("^[^:]+:[0-9]+:[ACGT]+:[ACGT]+_[ACGT]+$", raw_cols)]

alleles <- data.table(raw_col=raw_cols)
alleles[, c("variant", "counted") := tstrsplit(raw_col, "_", fixed=TRUE)]
alleles[, c("chr", "pos", "ref", "alt") := tstrsplit(variant, ":", fixed=TRUE)]
alleles[, chr := sub("^chr", "", chr)]
snp_map[, `:=`(chr_key=sub("^chr", "", as.character(chr)), pos_key=as.character(pos))]
alleles <- merge(snp_map[, .(snpid, chr_key, pos_key)],
                 alleles[, .(chr_key=chr, pos_key=pos, ref, alt, counted)],
                 by=c("chr_key", "pos_key"), all.x=TRUE)

message(sprintf("# Allele mappings recovered: %d / %d SNPs",
                sum(!is.na(alleles$counted)), nrow(alleles)))
# Index row keys once; avoids scanning entire matrices for every pair.
setindexv(expr_mat, "geneid")
setindexv(snp_mat, "snpid")
setindexv(alleles, "snpid")
message("# Indexed expression, genotype and allele tables")

# ── Process case/control status ───────────────────────────────────────
sample_ids <- names(expr_mat)[-1]
if (anyDuplicated(sample_ids) || !identical(sample_ids, names(snp_mat)[-1]) || !identical(sample_ids, names(cov_mat)[-1])) stop("Sample IDs/order differ across matrices")

if (experiment == "answer_ALS") {
  status <- ifelse(
    grepl("^CASE-", sample_ids, ignore.case=TRUE), "CASE",
    ifelse(grepl("^CTRL-", sample_ids, ignore.case=TRUE), "CTRL", NA_character_)
  )

  if (anyNA(status)) {
    stop(
      "Could not assign AnswerALS CASE/CTRL status for: ",
      paste(sample_ids[is.na(status)], collapse=", ")
    )
  }

  als_vals <- as.integer(status == "CASE")
  status_labels <- c("CASE", "CTRL")
} else {
  cov_first_col <- names(cov_mat)[1]
  als_row <- cov_mat[get(cov_first_col) == "is_als", ]

  if (nrow(als_row) != 1) {
    stop("Exactly one is_als covariate row is required")
  } else {
    als_vals <- as.numeric(unlist(als_row[, -1, with=FALSE], use.names=FALSE))
  }

  status_labels <- c("ALS", "Control")
}


if (anyNA(als_vals) || !all(als_vals %in% c(0,1))) stop("Invalid ALS status")
interaction_variable <- Sys.getenv("INTERACTION_VARIABLE", "is_als")
if (!interaction_variable %in% c("is_als", "STMN2_z")) stop("Unsupported interaction variable")
if (interaction_variable == "STMN2_z") {
  first <- names(cov_mat)[1]
  zrow <- cov_mat[get(first) == "STMN2_z", ]
  if (nrow(zrow) != 1) stop("Exactly one STMN2_z row is required")
  z <- as.numeric(unlist(zrow[, -1, with=FALSE], use.names=FALSE))
  if (any(!is.finite(z)) || sd(z) == 0) stop("Invalid STMN2_z")
  # Load the same cohort's cryptic junction counts; match explicitly by donor.
  score_file <- Sys.getenv("STMN2_SCORE_FILE", file.path(dirname(expr_file), "stmn2_scores.tsv"))
  if (!file.exists(score_file)) stop("Missing STMN2 score table: ", score_file)
  scores <- fread(score_file, colClasses=list(character="donor"))
  if (!all(c("donor", "cryptic_reads", "depth") %in% names(scores))) stop("Score table requires donor, cryptic_reads, depth")
  if (anyNA(scores$donor) || anyDuplicated(scores$donor) || !setequal(scores$donor, sample_ids)) stop("STMN2 score donors must uniquely match expression donors")
  scores <- scores[match(sample_ids, donor)]
  cryptic <- suppressWarnings(as.numeric(scores$cryptic_reads)); depth <- suppressWarnings(as.numeric(scores$depth))
  if (any(!is.finite(cryptic)) || any(cryptic < 0) || any(cryptic != floor(cryptic)) || any(!is.finite(depth)) || any(depth < 10) || any(depth < cryptic)) stop("Invalid cryptic counts or junction depth below 10")
  stmn2_pat <- stmn2_pathology(scores,sample_ids,tissue,expr_file,experiment)
  output <- file.path(out_dir, paste0(tissue, "_STMN2_",Sys.getenv("STMN2_PLOT_SET", "top30"),"_interaction_plots.pdf"))
  pdf(output, width=8, height=6)
  n_plot <- 0L
  for (i in seq_len(nrow(pairs))) {
    gene <- pairs$geneid[i]; snp <- pairs$snpid[i]
    er <- expr_mat[list(gene), on="geneid", nomatch=NULL]; sr <- snp_mat[list(snp), on="snpid", nomatch=NULL]; a <- alleles[list(snp), on="snpid", nomatch=NULL]
    if (nrow(er)!=1 || nrow(sr)!=1 || nrow(a)!=1 || is.na(a$counted[1]) || !(a$counted[1] %in% c(a$ref[1],a$alt[1]))) next
    expression <- as.numeric(unlist(er[, -1, with=FALSE], use.names=FALSE))
    genotype <- as.numeric(unlist(sr[, -1, with=FALSE], use.names=FALSE))
    if (a$counted[1] == a$ref[1]) genotype <- 2-genotype
    good <- is.finite(expression) & is.finite(genotype) & is.finite(z)
    if (sum(good)<5) next
    # This descriptive plot does not reproduce the covariate-adjusted Matrix eQTL fit.
    x <- z[good]; y <- expression[good]; g <- genotype[good]; status <- als_vals[good]
    groups <- ifelse(abs(g)<.1, 0, ifelse(abs(g-1)<.1, 1, ifelse(abs(g-2)<.1, 2, NA)))
    if (anyNA(groups)) { message("Skipping ",snp,"; genotypes are not hard calls 0/1/2"); next }
    cols <- c("#1b6ca8", "#dd7a21", "#8b4ca5")
    # Jitter is visual only; limits, fits, and counts use original observations.
    set.seed(i); dx <- diff(range(x)); dy <- diff(range(y))
    jx <- if (dx>0) runif(length(x),-0.006*dx,0.006*dx) else rep(0,length(x))
    jy <- if (dy>0) runif(length(y),-0.006*dy,0.006*dy) else rep(0,length(y))
    par(mar=c(5,4,4,12),xpd=FALSE)
    plot(x,y,type="n",xlim=range(c(x,x+jx)),ylim=range(c(y,y+jy)),xlab="STMN2 cryptic fraction (cohort z-score)",ylab=phenotype_label,main=paste(pairs$gene_symbol[i],"|",snp),sub="Points jittered; lines descriptive and unadjusted")
    points(x+jx,y+jy,col=cols[groups+1],pch=ifelse(status==1,16,1),cex=.8)
    for (k in 0:2) { use <- groups==k; if (sum(use)>=3 && length(unique(x[use]))>=2) abline(lm(y[use] ~ x[use]),col=cols[k+1],lwd=2) }
    legend("topright",inset=c(-0.31,0),xpd=NA,legend=paste0(c("Ref/Ref","Het","Hom Alt")," (n=",tabulate(groups+1,nbins=3),")"),col=cols,pch=16,bty="n",cex=.8)
    legend("topright",inset=c(-0.31,0.25),xpd=NA,legend=c("ALS","Control"),pch=c(16,1),bty="n",cex=.8)
    n_plot <- n_plot+1L
  }
  dev.off(); message("STMN2 interaction plots: ",n_plot)


  # Use the actual covariate-adjusted interaction results, not a new binary-group test.
  result_file <- Sys.getenv("STMN2_RESULTS_FILE", file.path(out_dir, paste0(tissue, "_eQTL.full_annotated.txt")))
  if (!file.exists(result_file)) stop("Missing filtered interaction results: ",result_file)
  result_header <- names(fread(result_file,nrows=0))
  required <- c("geneid","snpid","beta","p-value")
  if (!all(required %in% result_header)) stop("Interaction results require geneid, snpid, beta, p-value")
  results <- fread(result_file,select=required, colClasses=list(character=c("geneid","snpid")))
  if (anyDuplicated(results[,.(geneid,snpid)])) stop("Duplicate gene/SNP pairs in interaction results")
  result_indices <- match(paste(pairs$geneid,pairs$snpid,sep="\t"),paste(results$geneid,results$snpid,sep="\t"))
  if (anyNA(result_indices)) stop("Some plotted pairs are missing from filtered interaction results")

  # Companion figure: categorized cryptic-junction counts, with genotype on x.
  # Lines connect observed means; categorical display does not change the QTL model.
  # Recover TPM from the exact RNA samples used by the eQTL cohort.
  if (!("sample" %in% names(scores))) stop("STMN2 score table requires sample IDs")
  sample_keys <- gsub("-", "_", trimws(as.character(scores$sample)), fixed=TRUE)
  if (anyNA(sample_keys) || any(!nzchar(sample_keys)) || anyDuplicated(sample_keys)) stop("Invalid or duplicated RNA sample IDs")
  if (read_mode) {
    provenance_path <- file.path(dirname(dirname(expr_file)), "selected_samples.tsv")
    if (!file.exists(provenance_path)) stop("Missing circ-eQTL selected-sample provenance: ", provenance_path)
    provenance <- fread(provenance_path, colClasses=list(character=c("donor_id","sample_id")))
    if (!all(c("donor_id","sample_id") %in% names(provenance)) || anyDuplicated(provenance$donor_id)) stop("Invalid selected_samples.tsv")
    ix <- match(sample_ids, provenance$donor_id)
    if (anyNA(ix)) stop("Missing circ-eQTL sample provenance for donors")
    recorded <- gsub("-", "_", trimws(as.character(provenance$sample_id[ix])), fixed=TRUE)
    if (anyNA(recorded) || any(recorded != sample_keys)) stop("Circ-eQTL selected samples do not match STMN2 RNA samples")
    rpm_path <- if (splicing_mode) Sys.getenv("SPLICING_RPM_MATRIX", file.path(dirname(dirname(expr_file)),paste0("splicing_rpm_",tissue,".txt"))) else Sys.getenv("CIRC_RPM_MATRIX", file.path(path.expand("~/donglab/data"), experiment, "QTL", "circ_rpm_matrix.txt"))
    if (!file.exists(rpm_path)) stop("Missing circRNA RPM matrix: ",rpm_path)
    rpm_header <- names(fread(rpm_path,nrows=0,check.names=FALSE))
    if (anyDuplicated(rpm_header)) stop("Duplicate RPM matrix column names")
    find_column <- function(k) {
      hits <- rpm_header[-1][rpm_header[-1] %in% c(k,paste0(k,"_x"),paste0(k,"_y"))]
      if (length(hits)!=1L) stop("Expected one RPM sample column for ",k,"; found ",paste(hits,collapse=","))
      hits
    }
    rpm_cols <- if (splicing_mode) sample_ids else vapply(sample_keys,find_column,character(1))
    if (!all(rpm_cols %in% rpm_header)) stop("Requested donor/sample missing from RPM matrix")
    if (anyDuplicated(rpm_cols)) stop("RPM sample columns are not unique")
    wanted_genes <- unique(as.character(pairs$geneid))
    rpm <- fread(rpm_path,select=unname(c(rpm_header[1],rpm_cols)),check.names=FALSE)
    setnames(rpm,1,"circ_id")
    rpm <- rpm[circ_id %in% wanted_genes]
    if (anyDuplicated(rpm$circ_id)) stop("Duplicate requested circRNA IDs in RPM matrix")
    ix <- match(wanted_genes,rpm$circ_id)
    if (anyNA(ix)) stop("Requested circRNA missing from RPM matrix: ",paste(wanted_genes[is.na(ix)],collapse=", "))
    tpm_matrix <- as.matrix(rpm[ix,..rpm_cols]); storage.mode(tpm_matrix) <- "double"
    if (any(!is.finite(tpm_matrix)) || any(tpm_matrix < 0)) stop("Invalid or missing circRNA RPM values")
    dimnames(tpm_matrix) <- list(wanted_genes,sample_ids)
  } else {
  wanted_genes <- unique(sub("\\.[0-9]+$", "", as.character(pairs$geneid)))
  tpm_matrix <- matrix(NA_real_,nrow=length(wanted_genes),ncol=length(sample_ids),dimnames=list(wanted_genes,sample_ids))
  processed_dirs <- Sys.glob(file.path(path.expand("~/donglab/data"),experiment,"*","RNAseq","Processed"))
  for (j in seq_along(sample_keys)) {
    candidates <- file.path(processed_dirs,sample_keys[j],"normalization.tab")
    candidates <- candidates[file.exists(candidates)]
    if (length(candidates)!=1L) stop("Expected exactly one normalization.tab for ",sample_keys[j],"; found ",length(candidates))
    tab <- fread(candidates,select=c("gene_id","TPM"),colClasses=list(character="gene_id"))
    tab[, gene_key := sub("\\.[0-9]+$", "",gene_id)]
    tab <- tab[gene_key %in% wanted_genes]
    if (anyDuplicated(tab$gene_key)) stop("Duplicate unversioned gene IDs in ",candidates)
    ix <- match(wanted_genes,tab$gene_key)
    if (anyNA(ix)) stop("Missing requested gene(s) in ",candidates)
    values <- suppressWarnings(as.numeric(tab$TPM[ix]))
    if (any(!is.finite(values)) || any(values<0)) stop("Invalid TPM values in ",candidates)
    tpm_matrix[,j] <- values
  }
  }
  if (!capabilities("cairo")) stop("Cairo graphics is required for the ≥ symbol in genotype plots")
  for (display_type in c("expression", "TPM")) {
  categorical_output <- file.path(out_dir, paste0(tissue, "_STMN2_",Sys.getenv("STMN2_PLOT_SET", "top30"), if (display_type=="TPM") { if (read_mode) "_genotype_category_RPM_plots.pdf" else "_genotype_category_TPM_plots.pdf" } else "_genotype_category_plots.pdf"))
  grDevices::cairo_pdf(categorical_output, width=9, height=7, family="sans")
  n_cat <- 0L
  for (i in seq_len(nrow(pairs))) {
    gene <- pairs$geneid[i]; snp <- pairs$snpid[i]
    er <- expr_mat[list(gene), on="geneid", nomatch=NULL]; sr <- snp_mat[list(snp), on="snpid", nomatch=NULL]; a <- alleles[list(snp), on="snpid", nomatch=NULL]
    if (nrow(er)!=1 || nrow(sr)!=1 || nrow(a)!=1 || is.na(a$counted[1]) || !(a$counted[1] %in% c(a$ref[1], a$alt[1]))) next
    y <- if (display_type=="TPM") log10(as.numeric(tpm_matrix[if (read_mode) gene else sub("\\.[0-9]+$", "",gene),]) + 1) else as.numeric(unlist(er[, -1, with=FALSE], use.names=FALSE))
    g <- as.numeric(unlist(sr[, -1, with=FALSE], use.names=FALSE))
    if (a$counted[1] == a$ref[1]) g <- 2-g
    good <- is.finite(y) & is.finite(g) & is.finite(z)
    if (sum(good)<5) next
    y <- y[good]; g <- g[good]; status <- als_vals[good]; read_group <- ifelse(cryptic[good] >= 2, 2L, 1L)
    groups <- ifelse(abs(g)<.1, 0L, ifelse(abs(g-1)<.1, 1L, ifelse(abs(g-2)<.1, 2L, NA_integer_)))
    if (anyNA(groups)) { message("Skipping ", snp, "; genotypes are not hard calls 0/1/2"); next }
    counts <- table(factor(groups, levels=0:2), factor(read_group, levels=1:2))
    labels <- c(paste0("Ref/Ref\n",a$ref[1],"/",a$ref[1]), paste0("Het\n",a$ref[1],"/",a$alt[1]), paste0("Hom Alt\n",a$alt[1],"/",a$alt[1]))
    labels <- paste0(labels, "\n<2: ", counts[,1], " | ≥2: ", counts[,2])
    colors <- c("#1b6ca8", "#d66a15")
    set.seed(i); dx <- runif(length(y),-.09,.09); dy <- diff(range(y)); jy <- if (dy>0) runif(length(y),-.006*dy,.006*dy) else rep(0,length(y))
    par(mar=c(9,4.5,4,11), xpd=FALSE)
    # Separate translucent Tukey boxplots for each genotype and read-count group.
    plot(NA, xlim=c(.65,3.35), ylim=range(c(y,y+jy)), xaxt="n", xlab="", ylab=if (read_mode) { if (display_type=="TPM") if (splicing_mode) "Splice junction expression (log10(RPM + 1))" else "circRNA abundance (log10(BSJ RPM + 1))" else if (splicing_mode) "Splice junction expression (rank-based inverse-normal score)" else "circRNA abundance (rank-based inverse-normal score)" } else if (display_type=="TPM") "Gene expression (log10(TPM + 1))" else "Gene expression (rank-based inverse-normal score)", main=paste(pairs$gene_symbol[i],"|",snp))
    axis(1,at=1:3,labels=FALSE)
    # Draw each line separately below the panel; multiline mtext can overlap its border.
    genotype_labels <- c("Ref/Ref", "Het", "Hom Alt")
    allele_labels <- c(paste0(a$ref[1],"/",a$ref[1]), paste0(a$ref[1],"/",a$alt[1]), paste0(a$alt[1],"/",a$alt[1]))
    count_labels <- paste0("<2: ",counts[,1]," | ≥2: ",counts[,2])
    mtext(genotype_labels,side=1,at=1:3,line=1.1,cex=.8)
    mtext(allele_labels,side=1,at=1:3,line=2.0,cex=.8)
    mtext(count_labels,side=1,at=1:3,line=2.9,cex=.8)
    mtext("Genotype", side=1, line=4.5)
    for (j in 0:2) for (k in 1:2) {
      v <- y[groups==j & read_group==k]
      if (!length(v)) next
      b <- boxplot.stats(v)$stats; xpos <- j+1+ifelse(k==1,-.12,.12)
      rect(xpos-.10,b[2],xpos+.10,b[4],col=grDevices::adjustcolor(colors[k],alpha.f=.16),border=colors[k])
      segments(xpos-.10,b[3],xpos+.10,b[3],col=colors[k],lwd=1.1)
      segments(xpos,b[1],xpos,b[2],col=colors[k]); segments(xpos,b[4],xpos,b[5],col=colors[k])
      segments(xpos-.05,b[1],xpos+.05,b[1],col=colors[k]); segments(xpos-.05,b[5],xpos+.05,b[5],col=colors[k])
    }
    group_offset <- ifelse(read_group==1,-.12,.12)
    points(groups+1+group_offset+dx,y+jy,col=colors[read_group],pch=ifelse(status==1,16,1),cex=.8)
    for (k in 1:2) {
      means <- vapply(0:2,function(gx) { yy <- y[groups==gx & read_group==k]; if(length(yy)) mean(yy) else NA_real_ },numeric(1))
      positions <- (1:3)+ifelse(k==1,-.12,.12)
      for (j in 1:2) if (is.finite(means[j]) && is.finite(means[j+1])) segments(positions[j],means[j],positions[j+1],means[j+1],col=colors[k],lwd=2)
      points(positions,means,col=colors[k],pch=18,cex=1.1)
    }
    res <- results[result_indices[i]]
    pv <- suppressWarnings(as.numeric(res[["p-value"]])); beta <- suppressWarnings(as.numeric(res[["beta"]]))
    if (!is.finite(pv) || !is.finite(beta)) stop("Invalid interaction p-value or beta for ",gene," / ",snp)
    # Matrix eQTL beta is in PLINK-counted-allele orientation, not necessarily ALT.
    legend("topleft",legend=c(paste0("Interaction p = ",format.pval(pv,digits=3,eps=0)),paste0("Beta = ",formatC(beta,digits=3,format="g")," (counted ",a$counted[1],")")),bty="n",cex=.68)
    legend("topright",inset=c(-.34,0),xpd=NA,legend=c("<2 cryptic reads","≥2 cryptic reads"),col=colors,pch=16,lty=1,bty="n",cex=.75)
    legend("topright",inset=c(-.34,.18),xpd=NA,legend=c("ALS","Control"),pch=c(16,1),bty="n",cex=.75)
    mtext("Threshold precedent: Truncated stathmin-2 is a marker of TDP-43 pathology. J Clin Invest 2020; doi:10.1172/JCI139741",side=1,line=6.2,cex=.53)
    caption <- if (read_mode) { if (display_type=="TPM") if (splicing_mode) "log10(junction RPM + 1) from matched RNA samples; p and beta from inverse-normal junction model" else "log10(BSJ RPM + 1) from matched RNA samples; p and beta from inverse-normal circRNA model" else if (splicing_mode) "Splice junction expression: rank-based inverse-normal score used in the QTL model" else "circRNA abundance: rank-based inverse-normal score used in the QTL model" } else if (display_type=="TPM") "log10(TPM + 1) from matched RNA samples; p and beta from inverse-normal expression model" else "Expression: per-gene rank-based inverse-normal transformation across source-matrix samples"
    mtext(caption,side=1,line=7.2,cex=.58)
    stmn2_extra_page(y,groups,cryptic[good],stmn2_pat[good],sample_ids[good],gene,snp,pairs$.interaction_beta[i],pairs$.interaction_p[i],a$counted[1],if (read_mode) { if (display_type=="TPM") "Junction abundance (log10 RPM + 1)" else "Junction abundance (model scale)" } else if (display_type=="TPM") "Gene expression (log10 TPM + 1)" else "Gene expression (model scale)",out_dir,tissue,collect=(display_type=="expression"))
    n_cat <- n_cat+1L
  }
  dev.off(); message("STMN2 genotype-category ",display_type," plots: ",n_cat)
  }
  stmn2_write_group_summary(out_dir,tissue)
  quit(status=0)
}


run_plotting <- function(pdf_path, use_status_colors=FALSE) {
  pdf(pdf_path, width=14, height=5.5)
  on.exit(dev.off())
  plots_made <- 0L; pairs_skipped <- 0L
  for (i in seq_len(nrow(pairs))) {
    ens_id <- pairs$geneid[i]; sym_id <- pairs$gene_symbol[i]; S <- pairs$snpid[i]
    er <- expr_mat[list(ens_id), on="geneid", nomatch=NULL]; sr <- snp_mat[list(S), on="snpid", nomatch=NULL]
    if (nrow(er) != 1 || nrow(sr) != 1) { pairs_skipped <- pairs_skipped+1L; next }
    expression_values <- as.numeric(unlist(er[, -1, with=FALSE], use.names=FALSE))
    snp_values <- as.numeric(unlist(sr[, -1, with=FALSE], use.names=FALSE))
    a <- alleles[list(S), on="snpid", nomatch=NULL]
    if (nrow(a) != 1 || is.na(a$counted[1]) || !(a$counted[1] %in% c(a$ref[1],a$alt[1]))) { pairs_skipped <- pairs_skipped+1L; next }
    if (a$counted[1] == a$ref[1]) snp_values <- 2-snp_values
    df <- data.frame(expression=expression_values, SNP=snp_values,
      Status=ifelse(als_vals == 1, "ALS", "Control"),
      p_col=if (use_status_colors) ifelse(als_vals==1,"red","#9932CC") else "darkred",
      p_pch=if (use_status_colors) ifelse(als_vals==1,16,18) else 16)
    df <- df[is.finite(df$expression) & is.finite(df$SNP),,drop=FALSE]
    ctrl <- df[df$Status=="Control",,drop=FALSE]; cases <- df[df$Status=="ALS",,drop=FALSE]
    if (nrow(ctrl)<3 || nrow(cases)<3) { pairs_skipped <- pairs_skipped+1L; next }
    interaction_p <- tryCatch({
      fit <- lm(expression ~ SNP * factor(Status),data=df)
      co <- summary(fit)$coefficients
      k <- grep("^SNP:factor\\(Status\\)", rownames(co))
      if (length(k)!=1) "NA" else formatC(co[k,4],format="e",digits=3)
    }, error=function(e) "NA")
    par(mfrow=c(1,3),mar=c(5,4,4,1),oma=c(0,0,3,0))
    for (group in c("Control","ALS")) {
      z <- df[df$Status==group,,drop=FALSE]
      counts <- table(factor(z$SNP,levels=0:2))
      z$SNP_f <- factor(z$SNP,levels=0:2,labels=paste0(c("Ref/Ref","Het","Hom Alt"),"\n(N=",counts,")"))
      boxplot(expression ~ SNP_f,data=z,col=if(group=="ALS") "lightpink" else "lightblue",outline=FALSE,ylab=phenotype_label,xlab="Genotype",main=paste(group,"only"),drop=FALSE)
      points(jitter(as.numeric(z$SNP_f),amount=.15),z$expression,col=z$p_col,pch=z$p_pch,cex=.7)
    }
    plot(df$SNP,df$expression,type="n",xaxt="n",xlab="Genotype",ylab=phenotype_label,main="Interaction slope context",sub=paste("Unadjusted interaction p =",interaction_p))
    axis(1,at=0:2,labels=c("Ref/Ref","Het","Hom Alt"))
    points(jitter(df$SNP,amount=.08),df$expression,col=df$p_col,pch=df$p_pch,cex=.7)
    if (length(unique(ctrl$SNP))>=2) abline(lm(expression ~ SNP,data=ctrl),col="#9932CC",lwd=2)
    if (length(unique(cases$SNP))>=2) abline(lm(expression ~ SNP,data=cases),col="red",lwd=2)
    legend("topright",legend=c("ALS slope","Control slope"),col=c("red","#9932CC"),lty=1,lwd=2,bty="n",cex=.8)
    mtext(paste("Gene:",sym_id,"(",ens_id,") | SNP:",S,"| REF:",a$ref[1],"| ALT:",a$alt[1]),outer=TRUE,cex=1,font=2,line=.5)
    plots_made <- plots_made+1L
  }
  message(sprintf("# Interaction plots made: %d, skipped: %d",plots_made,pairs_skipped))
}
message(paste("# Processing", nrow(pairs), "gene-SNP pairs..."))
run_plotting(out_file_std,FALSE)
run_plotting(out_file_col,TRUE)
message("Done.")
