"""Splice-junction expression preparation, parallel to circ_eqtl.py."""
import math
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm

def prepare_splicing(rpm,snps,cov,outdir,tissue,annotation_file,donor_to_sample):
    out=Path(outdir)
    if rpm.index.has_duplicates or rpm.columns.has_duplicates:
        raise ValueError("Duplicated junction or donor IDs")
    cov=cov.apply(pd.to_numeric,errors="coerce")
    donors=[d for d in rpm.columns if d in cov.columns and np.isfinite(cov[d]).all()]
    if len(donors)<3: raise ValueError("Fewer than three donors with complete covariates")
    rpm,snps,cov=rpm.loc[:,donors],snps.loc[:,donors],cov.loc[:,donors]
    vals=rpm.to_numpy(float)
    if not np.isfinite(vals).all() or (vals<0).any(): raise ValueError("Invalid junction RPM")
    rpm=rpm.loc[rpm.max(axis=1)>rpm.min(axis=1)].copy()
    if rpm.empty: raise ValueError("No variable junctions")
    # Read-support filter for every run type: >= SPLICING_MIN_READS split reads
    # in >= SPLICING_MIN_READ_FRACTION of donors (defaults match the STMN2 prep).
    fraction=float(os.environ.get("SPLICING_MIN_READ_FRACTION","0.20"))
    min_reads=int(os.environ.get("SPLICING_MIN_READS","2"))
    if not 0<=fraction<=1 or min_reads<1: raise ValueError("Invalid read-support settings")
    count_path=Path(annotation_file).parent/"splicing_counts_matrix.txt"
    if not count_path.is_file(): raise FileNotFoundError(f"Missing junction count matrix: {count_path}")
    samples=[donor_to_sample[d] for d in donors]
    if len(set(samples))!=len(samples): raise ValueError("Duplicate RNA samples among donors")
    counts=pd.read_csv(count_path,sep="\t",usecols=["junction_id",*samples],index_col="junction_id")
    if counts.index.has_duplicates: raise ValueError("Duplicated junction IDs in count matrix")
    missing=rpm.index.difference(counts.index)
    if len(missing): raise ValueError(f"{len(missing)} junctions missing from count matrix; e.g. {list(missing[:5])}")
    support=(counts.loc[rpm.index,samples]>=min_reads).sum(axis=1).to_numpy()
    required=max(1,math.ceil(fraction*len(donors)))
    keep=support>=required
    pd.DataFrame({"junction_id":rpm.index,"n_donors_reads_ge_min":support,"required_donors":required,
                  "pass_filter":keep.astype(int)}).to_csv(out/"junction_read_support.tsv",sep="\t",index=False)
    print(f"Read-support filter: {int(keep.sum())} / {len(rpm)} junctions have >= {min_reads} reads "
          f"in >= {required} of {len(donors)} donors",flush=True)
    rpm=rpm.loc[keep].copy()
    if rpm.empty: raise ValueError("No junctions pass the read-support filter")
    transformed=pd.DataFrame(norm.ppf((rpm.rank(axis=1,method="average")-.5)/len(donors)),index=rpm.index,columns=donors)
    snps=snps.apply(pd.to_numeric,errors="coerce")
    called=snps.notna().sum(axis=1); af=snps.sum(axis=1)/(2*called)
    groups=snps.apply(lambda r: len(r.value_counts())>=2 and r.value_counts().min()>=5,axis=1)
    snps=snps.loc[(called>0)&(np.minimum(af,1-af)>=.05)&groups]
    if snps.empty: raise ValueError("No SNPs survive QC")
    coords=rpm.index.to_series().str.extract(r"^(?P<chr>[^:]+):(?P<strand>[+-]):(?P<start>\d+)-(?P<end>\d+)$")
    if coords.isna().any().any(): raise ValueError("Invalid junction IDs")
    # Keep raw .junc boundaries for IDs; use their genomic span for cis testing.
    pd.DataFrame({"geneid":rpm.index,"chr":coords.chr.to_numpy(),"left":coords.start.astype(int).to_numpy()+1,"right":coords.end.astype(int).to_numpy()}).to_csv(out/"gene_location.txt",sep="\t",index=False)
    anno=pd.read_csv(annotation_file,sep="\t",dtype=str,keep_default_na=False).set_index("geneid",verify_integrity=True)
    if not rpm.index.isin(anno.index).all(): raise ValueError("Incomplete junction annotation")
    anno.loc[rpm.index].rename_axis("geneid").to_csv(out/"splicing_annotation.tsv",sep="\t")
    rpm.to_csv(out/f"splicing_rpm_{tissue}.txt",sep="\t",index_label="junction_id")
    pd.DataFrame({"donor_id":donors,"sample_id":[donor_to_sample[d] for d in donors]}).to_csv(out/"selected_samples.tsv",sep="\t",index=False)
    print(f"Splicing mode: {len(donors)} donors, {len(rpm)} variable junctions")
    return transformed,snps,cov
