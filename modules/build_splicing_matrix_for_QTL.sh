#!/bin/bash
#SBATCH --job-name=build_splicing_matrix
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/build_splicing_matrix_%j.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/build_splicing_matrix_%j.err
#SBATCH --time=23:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G

set -euo pipefail

# Preserve the existing experiment default; set EXPERIMENT at submission.
# all (default): PSI + raw junction counts + RPM
# psi: existing PSI matrix only
# rpm: raw junction counts + RPM only (does not touch PSI)
export EXPERIMENT="${EXPERIMENT:-answer_ALS}"
MODE="${1:-all}"
if [[ $# -gt 1 ]]; then echo "Usage: EXPERIMENT=target_ALS|answer_ALS sbatch build_splicing_matrix_for_QTL.sh [all|psi|rpm]" >&2; exit 1; fi
case "$MODE" in all|psi|rpm) ;; *) echo "Invalid mode: $MODE (use all, psi, or rpm)" >&2; exit 1;; esac
case "$EXPERIMENT" in target_ALS|answer_ALS) ;; *) echo "Invalid experiment: $EXPERIMENT" >&2; exit 1;; esac
export BASE="${BASE:-/home/zw529/donglab/data/$EXPERIMENT}"
export GTF="${GTF:-$HOME/donglab/references/genome/Homo_sapiens/UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf}"

unset PYTHONPATH

module purge
module load Python/3.12.3-GCCcore-13.3.0
module load Python-bundle-PyPI/2024.06-GCCcore-13.3.0

echo "Building splicing matrices: $EXPERIMENT / $MODE"

if [[ "$MODE" == all || "$MODE" == psi ]]; then
python3 - <<'PSI_PY'
import os
import pandas as pd
from pathlib import Path

pd.set_option("future.no_silent_downcasting", True)

EXPERIMENT = os.environ["EXPERIMENT"]
BASE = Path(os.environ["BASE"])
OUT = BASE / "QTL"
OUT.mkdir(exist_ok=True)

def norm_id(x):
    return str(x).strip().replace("-", "_")

if EXPERIMENT == "target_ALS":
    rna = pd.read_csv(BASE / "targetALS_rnaseq_metadata.csv")
    rna.columns = rna.columns.str.strip().str.lower()
    print(f"RNA samples in metadata: {len(rna)}")

    all_psi = list(BASE.glob("**/leafcutter/psi/*.leafcutter.PSI.tsv"))
    print(f"Found PSI files: {len(all_psi)}")

    def find_psi(sample_id):
        sid_norm = norm_id(sample_id)
        for psi_path in all_psi:
            fname_sample = norm_id(psi_path.stem.split(".leafcutter")[0])
            if sid_norm == fname_sample or sid_norm in fname_sample:
                return psi_path
        return None

    rna["psi_path"] = rna["externalsampleid"].apply(find_psi)
    rna_found = rna[rna["psi_path"].notna()].copy()
    print(f"RNA samples with PSI: {len(rna_found)}")

elif EXPERIMENT == "answer_ALS":
    # AnswerALS PSI files are inside each donor's processed RNA-seq folder.
    rna_processed = BASE / "iPSC_Motor_Neuron/RNAseq/Processed"
    all_psi = sorted(
        rna_processed.glob("*/leafcutter/psi/*.leafcutter.PSI.tsv")
    )
    print(f"Found AnswerALS PSI files: {len(all_psi)}")

    rna_found = pd.DataFrame([
        {
            "matrix_sample_id": psi_path.parent.parent.parent.name,
            "donor_id": psi_path.parent.parent.parent.name,
            "tissue": "iPSC_Motor_Neuron",
            "psi_path": psi_path,
        }
        for psi_path in all_psi
    ])
    print(f"AnswerALS donors with PSI: {len(rna_found)}")

else:
    raise ValueError("EXPERIMENT must be target_ALS or answer_ALS")

# Build the splicing matrix
expr = None
for _, row in rna_found.iterrows():
    if EXPERIMENT == "target_ALS":
        sample = norm_id(row["externalsampleid"])
    else:
        # Preserve CASE-... IDs to match the AnswerALS joint VCF.
        sample = str(row["matrix_sample_id"]).strip()

    psi = pd.read_csv(row["psi_path"], sep="\t")

    if "PSI" not in psi.columns:
        continue

    psi["junction_id"] = (
        psi["chrom"].astype(str) + ":" + psi["strand"].astype(str) + ":" +
        psi["start"].astype(str) + "-" + psi["end"].astype(str)
    )

    psi = psi[["junction_id", "PSI"]].copy()
    psi.columns = ["junction_id", sample]

    if expr is None:
        expr = psi
    else:
        expr = expr.merge(psi, on="junction_id", how="outer")

if expr is None:
    raise RuntimeError(f"No usable LeafCutter PSI files found for {EXPERIMENT}")

# Missing junctions stay NA; do not convert them to PSI=0.
expr = expr.infer_objects(copy=False)

print(f"Raw splicing matrix shape: {expr.shape}")
print(f"Total missing PSI values: {expr.isna().sum().sum()}")

# Variance-based filtering.
print("Filtering out low-information junctions...")

junction_ids = expr["junction_id"]
numeric_data = expr.drop("junction_id", axis=1)

row_sds = numeric_data.std(axis=1, skipna=True)
n_observed = numeric_data.notna().sum(axis=1)

min_sd_threshold = 0.005
min_observed_samples = 5

variant_mask = (
    (row_sds > min_sd_threshold) &
    (n_observed >= min_observed_samples)
)

filtered_numeric = numeric_data[variant_mask].copy()
filtered_junction_ids = junction_ids[variant_mask]

original_count = len(numeric_data)
filtered_count = len(filtered_numeric)
dropped_count = original_count - filtered_count

print(f"Original features: {original_count}")
print(
    f"Features remaining after SD > {min_sd_threshold} "
    f"and >= {min_observed_samples} observed samples: {filtered_count}"
)
print(
    f"Dropped low-information lines: {dropped_count} "
    f"({dropped_count / original_count * 100:.2f}%)"
)

expr_final = pd.concat(
    [
        filtered_junction_ids.reset_index(drop=True),
        filtered_numeric.reset_index(drop=True),
    ],
    axis=1,
)

expr_final.to_csv(
    OUT / "splicing_matrix.txt",
    sep="\t",
    index=False,
    na_rep="NA",
)

if EXPERIMENT == "target_ALS":
    rna_found[
        ["externalsampleid", "externalsubjectid", "tissue"]
    ].to_csv(
        OUT / "splicing_sample_metadata.csv",
        index=False,
    )
else:
    rna_found[
        ["matrix_sample_id", "donor_id", "tissue"]
    ].to_csv(
        OUT / "splicing_sample_metadata.csv",
        index=False,
    )

print(f"Saved filtered raw splicing matrix to: {OUT}")
PSI_PY
fi

if [[ "$MODE" == all || "$MODE" == rpm ]]; then
python3 - <<'RPM_PY'
"""Build read-count and RPM matrices from unclustered LeafCutter .junc files."""
import filecmp
import os, re, csv, tempfile
from pathlib import Path
from collections import defaultdict
from array import array
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

BASE = Path(os.environ["BASE"])
OUT = BASE / "QTL"
GTF = Path(os.environ["GTF"])
OUT.mkdir(exist_ok=True)
def norm(x): return str(x).strip().replace("-", "_")

def mapped_reads(p):
    text = p.read_text()
    m = re.findall(r"^\s*(\d+)\s*\+\s*(\d+)\s+primary mapped\s*(?:\(|$)", text, re.M)
    t = re.findall(r"^\s*(\d+)\s*\+\s*(\d+)\s+primary\s*$", text, re.M)
    if len(m) != 1 or len(t) != 1: raise ValueError(f"Missing/ambiguous primary mapping statistics: {p}")
    passed, failed = map(int,m[0]); total=sum(map(int,t[0])); mapped=passed+failed
    if not 0 < mapped <= total: raise ValueError(f"Invalid primary mapped count: {p}")
    return passed,failed,total

EXPERIMENT=os.environ["EXPERIMENT"]
paths=defaultdict(list)
if EXPERIMENT=="target_ALS":
    meta=pd.read_csv(BASE/"targetALS_rnaseq_metadata.csv",low_memory=False)
    meta.columns=meta.columns.str.strip().str.lower()
    wanted={norm(x) for x in meta.externalsampleid.dropna()}
    for p in BASE.glob("*/RNAseq/Processed/*/leafcutter/juncs/*.junc"):
        sample=norm(p.parents[2].name)
        if sample in wanted and norm(p.stem)==sample: paths[sample].append(p)
elif EXPERIMENT=="answer_ALS":
    processed=BASE/"iPSC_Motor_Neuron"/"RNAseq"/"Processed"
    wanted={p.name for p in processed.iterdir() if p.is_dir()}
    for p in processed.glob("*/leafcutter/juncs/*.junc"):
        sample=p.parents[2].name  # retain original CASE-/CTRL- IDs
        if norm(p.stem)==norm(sample): paths[sample].append(p)
else:
    raise ValueError("EXPERIMENT must be target_ALS or answer_ALS")
# Resolve duplicate sample paths before reading the cohort into memory.
duplicate_sources = {}
for sample, candidates in paths.items():
    if len(candidates) < 2:
        continue
    candidates = sorted(candidates)
    reference = candidates[0]
    def junc_content(p):
        with p.open() as f:
            return sorted(line.rstrip("\n") for line in f if line.strip())
    ref_content = junc_content(reference)
    if any(not (reference.samefile(p) or junc_content(p) == ref_content)
           for p in candidates[1:]):
        raise ValueError(f"Conflicting junction counts for {sample}: {candidates}")

    complete = [p for p in candidates if (p.parents[2] / "bam.stat").is_file()]
    if complete:
        selected = complete[0]
        stats = mapped_reads(selected.parents[2] / "bam.stat")
        if any(mapped_reads(p.parents[2] / "bam.stat") != stats for p in complete[1:]):
            raise ValueError(f"Conflicting primary read totals for {sample}: {complete}")
    else:
        selected = reference

    duplicate_sources[sample] = ";".join(str(p) for p in candidates if p != selected)
    paths[sample] = [selected]
    print(f"{sample}: collapsed {len(candidates)} identical junction sources; using {selected}", flush=True)

samples=[]; audit=[]; ids={}; indices=array("q"); data=array("q"); indptr=[0]
for sample in sorted(wanted):
    candidates=paths[sample]
    if not candidates:
        audit.append(dict(sample_id=sample,status="missing_junc")); continue
    p=candidates[0]; stats=p.parents[2]/"bam.stat"
    if not stats.is_file():
        audit.append(dict(sample_id=sample,status="missing_bam_stat",junction_file=str(p))); continue
    passed,failed,total=mapped_reads(stats)
    seen=set(); n_unstranded=0
    if p.stat().st_size==0: raise ValueError(f"Empty .junc (cannot distinguish failed sample from zero coverage): {p}")
    with p.open() as f:
        for line_no,line in enumerate(f,1):
            fields=line.split()
            if len(fields)!=6: raise ValueError(f"Expected six columns: {p}:{line_no}")
            chrom,left,right,_,count,strand=fields
            left,right,count=map(int,(left,right,count))
            if left<0 or right<=left or count<0: raise ValueError(f"Invalid junction: {p}:{line_no}")
            if strand not in ("+","-"):
                if strand!=".": raise ValueError(f"Invalid strand: {p}:{line_no}")
                n_unstranded+=1; continue
            key=(chrom,strand,left,right)
            if key in seen: raise ValueError(f"Duplicate junction: {p}:{line_no}: {key}")
            seen.add(key)
            if not count: continue
            idx=ids.setdefault(key,len(ids)); indices.append(idx); data.append(count)
    indptr.append(len(indices)); samples.append(sample)
    audit.append(dict(sample_id=sample,status="ok",junction_file=str(p),mapping_stats_file=str(stats),
                      primary_mapped_qc_pass=passed,primary_mapped_qc_fail=failed,
                      primary_mapped_reads=passed+failed,primary_reads=total,
                      n_junctions=len(seen),unstranded_rows_excluded=n_unstranded,
                      duplicate_junction_sources=duplicate_sources.get(sample, ""),
                      denominator_definition="bam.stat_primary_mapped_QCpass_plus_QCfail_reads"))
    print(f"{sample}: {len(seen):,} junctions",flush=True)
if not samples or not ids: raise ValueError("No usable samples/junctions")
metadata=pd.DataFrame(audit).set_index("sample_id")
denom=metadata.loc[samples,"primary_mapped_reads"].to_numpy(float)
mat=csc_matrix((np.asarray(data),np.asarray(indices),np.asarray(indptr)),shape=(len(ids),len(samples))).tocsr()
keys=list(ids); jids=[f"{c}:{s}:{a}-{b}" for c,s,a,b in keys]

# Map full junction spans to same-strand GENCODE v49 gene intervals.
# Preserve raw .junc coordinates; no annotated/novel classification.
genes=defaultdict(list)
with GTF.open() as f:
    for line in f:
        if line.startswith("#"): continue
        fields=line.rstrip("\n").split("\t")
        if len(fields)!=9 or fields[2]!="gene": continue
        chrom,_,_,start,end,_,strand,_,attr=fields
        m=re.search(r'(?:^|;\s*)gene_name "([^"]+)"',attr)
        if not m: continue
        genes[chrom,strand].append((int(start),int(end),m.group(1)))
groups=defaultdict(list)
for i,(c,s,a,b) in enumerate(keys): groups[c if c.startswith("chr") else "chr"+("M" if c=="MT" else c),s].append((a,b,i))
hosts=[""]*len(keys)
for group,items in groups.items():
    g=sorted(genes[group]); active=[]; pos=0
    for left,right,i in sorted(items):
        while pos<len(g) and g[pos][0]<=left+1: active.append(g[pos]); pos+=1
        active=[x for x in active if x[1]>=left+1]
        hosts[i]=";".join(sorted({name for _,end,name in active if end>=right}))
with tempfile.TemporaryDirectory(dir=OUT,prefix=".splicing_rpm_") as tmp:
    tmp=Path(tmp)
    with (tmp/"splicing_counts_matrix.txt").open("w") as fc,(tmp/"splicing_rpm_matrix.txt").open("w") as fr:
        head="junction_id\t"+"\t".join(samples)+"\n";fc.write(head);fr.write(head)
        for start in range(0,len(keys),1000):
            stop=min(start+1000,len(keys)); counts=mat[start:stop].toarray()
            pd.DataFrame(counts,index=jids[start:stop],columns=samples).to_csv(fc,sep="\t",header=False)
            pd.DataFrame(counts*1e6/denom,index=jids[start:stop],columns=samples).to_csv(fr,sep="\t",header=False,float_format="%.10g")
    metadata.to_csv(tmp/"splicing_rpm_sample_metadata.tsv",sep="\t")
    pd.DataFrame({"geneid":jids,"host_gene":hosts}).to_csv(tmp/"splicing_annotation.tsv",sep="\t",index=False)
    for f in tmp.iterdir(): os.replace(f,OUT/f.name)
print(f"Saved {len(keys):,} junctions x {len(samples):,} samples; missing sample files are not zero-filled. Absent junctions in valid unclustered files are zero counts.")
RPM_PY
fi
