#!/usr/bin/env Rscript
# One separate pathology association per eligible splice junction; no genotype.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if (length(args)!=4L) stop("Usage: expression covariates annotation output_prefix")
expr <- args[1]; cov <- fread(args[2],check.names=FALSE); annotation <- fread(args[3])
prefix <- args[4]
if (anyDuplicated(annotation$geneid)) stop("Duplicate junction annotations")
h <- names(fread(expr,nrows=0,check.names=FALSE))
donors <- h[-1]
if (anyDuplicated(donors) || !identical(donors,names(cov)[-1])) stop("Donor order mismatch")
names_vec <- as.character(cov[[1]])
if (anyDuplicated(names_vec) || sum(names_vec=="STMN2_z")!=1L) stop("Invalid STMN2 covariates")
if (Sys.getenv("STMN2_ADJUST_DIAGNOSIS","1")=="0") {
  cov <- cov[names_vec!="is_als"]
  names_vec <- as.character(cov[[1]])
}
mat <- t(as.matrix(cov[,-1,with=FALSE])); storage.mode(mat)<-"double";colnames(mat)<-names_vec
if (any(!is.finite(mat))) stop("Nonfinite covariates")
z <- mat[,"STMN2_z"]
if (sd(z)==0) stop("Invariant STMN2 score")
background <- cbind(intercept=1,mat[,setdiff(colnames(mat),"STMN2_z"),drop=FALSE])
q <- qr(background)
zr <- qr.resid(q,z)
ssx <- sum(zr^2)
df <- length(z)-q$rank-1
if (df<=0 || ssx<1e-12) stop("STMN2 score collinear with covariates or insufficient samples")
con <- file(expr,"r")
readLines(con,n=1)
parts <- list(); nblocks <- 0L; plot_rows <- list()
unc <- annotation[grepl("(^|;)UNC13A(;|$)",host_gene),geneid]
repeat {
 lines <- readLines(con,n=2000L)
 if (!length(lines)) break
 tab <- fread(text=paste(c(paste(h,collapse="\t"),lines),collapse="\n"),check.names=FALSE)
 ids <- as.character(tab[[1]])
 y <- t(as.matrix(tab[,-1,with=FALSE])); storage.mode(y)<-"double"
 if (any(!is.finite(y))) stop("Nonfinite expression")
 yr <- qr.resid(q,y)
 beta <- as.numeric(crossprod(zr,yr))/ssx
 residual <- yr-outer(zr,beta)
 se <- sqrt(colSums(residual^2)/df/ssx)
 tstat <- beta/se
 p <- 2*pt(-abs(tstat),df)
 nblocks <- nblocks+1L
 parts[[nblocks]] <- data.table(geneid=ids,beta_STMN2=beta,SE=se,t=tstat,pvalue=p,N=length(z))
 for (i in which(ids %in% unc)) plot_rows[[ids[i]]] <- yr[,i]
}
close(con)
if (!length(parts)) stop("No expression rows")
res <- rbindlist(parts)
if (anyDuplicated(res$geneid)) stop("Duplicate expression IDs")
res[,FDR:=p.adjust(pvalue,method="BH")]
res <- merge(res,annotation,by="geneid",all.x=TRUE)
setorder(res,pvalue)
fwrite(res,paste0(prefix,".STMN2_main_effect.txt"),sep="\t")
fwrite(res[!is.na(FDR)&FDR<.05],paste0(prefix,".STMN2_main_effect.FDR0.05.txt"),sep="\t")
# UNC13A cryptic exons (hg38): chr19:17642414-17642541 and chr19:17642414-17642591.
# Junction IDs are intron spans, so flag junctions that splice into either exon edge.
# .junc right ends are one base before the exon start; allow +/-1.
is_unc13a_ce <- function(id) {
 m <- regmatches(id,regexec("^chr19:-:([0-9]+)-([0-9]+)$",id))[[1]]
 if (length(m)!=3L) return(FALSE)
 left <- as.numeric(m[2]); right <- as.numeric(m[3])
 abs(right-17642413)<=1 || any(abs(left-c(17642541,17642591))<=1)
}
if (length(plot_rows)) {
 ce <- vapply(names(plot_rows),is_unc13a_ce,logical(1))
 message("UNC13A junctions plotted: ",length(ce),"; cryptic-exon junctions (green): ",sum(ce))
 pdf(paste0(prefix,".UNC13A_STMN2_main_effect.pdf"),width=7,height=5)
 for (id in names(plot_rows)) {
  rr <- res[geneid==id]
  plot(zr,plot_rows[[id]],pch=16,col=adjustcolor(if (ce[[id]]) "forestgreen" else "steelblue",.55),
    xlab="STMN2 score adjusted for covariates",ylab="Junction inverse-normal RPM adjusted for covariates",
    main=paste0("UNC13A | ",id,if (ce[[id]]) " | cryptic exon" else ""),sub=sprintf("beta=%.3g | p=%.3g | FDR=%.3g | N=%d",rr$beta_STMN2,rr$pvalue,rr$FDR,rr$N))
  abline(a=0,b=rr$beta_STMN2,col="firebrick",lwd=2)
 }
 dev.off()
}
