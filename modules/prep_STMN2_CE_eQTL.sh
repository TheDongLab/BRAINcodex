#!/bin/bash
#SBATCH --job-name=prep_STMN2_CE_eQTL
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/prep_STMN2_CE_eQTL_%j.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/prep_STMN2_CE_eQTL_%j.err
#SBATCH --partition=day
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail

# Usage: sbatch prep_STMN2_CE_eQTL.sh TISSUE [minimum_depth]
# Mapping is inferred from source expression and saved to donor_sample_mapping_audit.tsv.

export EXPERIMENT="${EXPERIMENT:-target_ALS}"
if [[ $# -lt 1 || -z "$1" ]]; then
    echo "Usage: sbatch prep_STMN2_CE_eQTL.sh TISSUE [minimum_depth]" >&2
    exit 1
fi
export TISSUE="$1"
export MIN_JUNCTION_READS="${2:-10}"
export BASE="${BASE:-$HOME/donglab/data/$EXPERIMENT}"
export INPUT_DIR="${INPUT_DIR:-$BASE/$TISSUE/eQTL}"
export OUTDIR="${OUTDIR:-$INPUT_DIR/STMN2_CE_results}"
export JUNCTION_TABLE="${JUNCTION_TABLE:-$BASE/QTL/tdp43_cryptic_splicing_events/sample_cryptic_splicing.tsv}"
if [[ "$EXPERIMENT" != target_ALS ]]; then
    echo "ERROR: Only Target ALS is supported." >&2; exit 1
fi
if [[ ! "$MIN_JUNCTION_READS" =~ ^[1-9][0-9]*$ ]]; then echo 'ERROR: minimum depth must be a positive integer' >&2; exit 1; fi
# Audit the already-prepared STMN2 cohort without rewriting its matrices.
if [[ "${AUDIT_ONLY:-0}" == 1 ]]; then
python3 - <<'PYAUDIT'
import csv, filecmp, glob, math, os, re, tempfile
from pathlib import Path
out=Path(os.environ['OUTDIR']); root=Path(os.environ['BASE']); tissue=os.environ['TISSUE']
scores=out/'stmn2_scores.tsv'; expression=out/f'expression_{tissue}.txt'
audit=out/'gene_expression_eligibility.tsv'
with scores.open(newline='') as f: samples=list(csv.DictReader(f,delimiter='\t'))
with expression.open() as f:
 header=f.readline().rstrip('\r\n').split('\t'); donors=header[1:]
 gene_ids=[line.split('\t',1)[0] for line in f]
if [r['donor'] for r in samples]!=donors or len(donors)!=len(set(donors)): raise SystemExit('Score donors must match expression header order exactly')
def clean(x): return re.sub(r'\.\d+$','',x)
keys=[clean(g) for g in gene_ids]
if len(keys)!=len(set(keys)): raise SystemExit('Duplicate unversioned expression gene IDs')
counts={k:[0,0] for k in keys}; required=set(keys)
for r in samples:
 sample=r['sample'].replace('-','_')
 matches=glob.glob(str(root/'*'/'RNAseq'/'Processed'/sample/'normalization.tab'))
 if not matches: raise SystemExit(f'Missing normalization.tab for {sample}')
 if len(matches)>1:
  matches=sorted(matches)
  if not all(filecmp.cmp(matches[0],p,shallow=False) for p in matches[1:]):
   raise SystemExit(f'Conflicting normalization.tab files for {sample}: {matches}')
  print(f'Identical duplicate normalization.tab files for {sample}; using {matches[0]}')
 seen=set()
 with open(matches[0],newline='') as f:
  reader=csv.DictReader(f,delimiter='\t')
  if not {'gene_id','raw_count','TPM'}.issubset(reader.fieldnames or []): raise SystemExit(f'Invalid columns in {matches[0]}')
  for row in reader:
   k=clean(row['gene_id'])
   if k not in required: continue
   if k in seen: raise SystemExit(f'Duplicate gene ID {k} in {matches[0]}')
   seen.add(k)
   try: t=float(row['TPM']); c=float(row['raw_count'])
   except (ValueError,TypeError): raise SystemExit(f'Invalid values for {k} in {matches[0]}')
   if not math.isfinite(t) or not math.isfinite(c) or t<0 or c<0: raise SystemExit(f'Invalid values for {k} in {matches[0]}')
   counts[k][0]+=t>=0.1; counts[k][1]+=c>=6
 if seen!=required: raise SystemExit(f'Missing {len(required-seen)} genes in {matches[0]}')
minimum=math.ceil(0.2*len(samples)); tmp=None
try:
 with tempfile.NamedTemporaryFile('w',dir=out,delete=False,newline='') as f:
  tmp=Path(f.name); w=csv.writer(f,delimiter='\t'); w.writerow(['gene_id','n_samples','n_tpm_ge_0.1','n_count_ge_6','minimum_samples','pass_filter','failure_reason'])
  passed=0
  for gene,k in zip(gene_ids,keys):
   a,b=counts[k]; ok=a>=minimum and b>=minimum; passed+=ok
   reasons=[]
   if a<minimum: reasons.append('low_TPM')
   if b<minimum: reasons.append('low_raw_count')
   w.writerow([gene,len(samples),a,b,minimum,int(ok),','.join(reasons)])
 os.replace(tmp,audit); tmp=None
finally:
 if tmp is not None and tmp.exists(): tmp.unlink()
print(f'Expression audit saved: {audit}; {passed}/{len(keys)} genes pass; minimum {minimum}/{len(samples)} samples per criterion')
PYAUDIT
exit 0
fi

# Match prepared expression donors to source RNA samples using 100 shared genes.
python3 - <<'PYMAP'
import csv, math, os, re, tempfile
from pathlib import Path
root=Path(os.environ['BASE']); out=Path(os.environ['OUTDIR']); tissue=os.environ['TISSUE']
metadata=root/'QTL/expression_sample_metadata.csv'
source=root/'QTL/expression_matrix.txt'
prepared=Path(os.environ['INPUT_DIR'])/f'expression_{tissue}.txt'
for p in (metadata,source,prepared):
 if not p.is_file(): raise SystemExit(f'Missing mapping input: {p}')
def norm(x): return x.strip().replace('-', '_')
def source_key(x): return re.sub(r'_[xy]$', '', norm(x))
def tissue_key(x):
 x=re.sub(r'[^a-z0-9]+',' ',x.lower()).strip()
 if 'cerebell' in x: return 'Cerebellum'
 if 'frontal' in x: return 'Frontal_Cortex'
 if 'cervical' in x: return 'Cervical_Spinal_Cord'
 if 'lumbar' in x or 'lumbosacral' in x: return 'Lumbar_Spinal_Cord'
 if 'motor' in x or 'ba4' in x: return 'Motor_Cortex'
 if 'thoracic' in x: return 'Thoracic_Spinal_Cord'
 if 'occipital' in x: return 'Cortex_Occipital'
 if 'temporal' in x: return 'Cortex_Temporal'
 if 'sensory' in x: return 'Cortex_Sensory'
 if 'unspecified' in x and 'cortex' in x: return 'Cortex_Unspecified'
 if 'cortex' in x: return 'Cortex_'+re.sub(r'[^a-z0-9]+','_',x).strip('_')
 if 'spinal' in x and 'cord' in x: return 'Spinal_Cord_'+re.sub(r'[^a-z0-9]+','_',x).strip('_')
 return ''
def in_requested_group(region, requested):
 if requested == 'Cortex': return 'Cortex' in region
 if requested == 'Spinal_Cord': return 'Spinal_Cord' in region
 return region == requested
metadata_by_donor={}
with metadata.open(newline='') as f:
 reader=csv.DictReader(f)
 if not {'externalsampleid','externalsubjectid','tissue'}.issubset(reader.fieldnames or []): raise SystemExit('Invalid expression_sample_metadata.csv columns')
 for row in reader:
  d=row['externalsubjectid'].strip(); sample=row['externalsampleid'].strip(); t=row['tissue'].strip()
  if d and sample: metadata_by_donor.setdefault(d,set()).add((norm(sample),t,tissue_key(t)))
def read_first(path, n=100):
 with path.open(newline='') as f:
  reader=csv.reader(f,delimiter='\t'); header=next(reader)
  if len(header)<2 or len(header)!=len(set(header)): raise SystemExit(f'Duplicate or empty columns: {path}')
  rows={}
  for row in reader:
   if len(row)!=len(header): raise SystemExit(f'Wrong column count: {path}')
   if row[0] in rows: raise SystemExit(f'Duplicate gene ID: {row[0]}')
   rows[row[0]]=row[1:]
   if len(rows)==n: break
  if len(rows)<n: raise SystemExit(f'Fewer than {n} genes: {path}')
 return header,rows
sh,srows=read_first(source); ph,prows=read_first(prepared)
common=[g for g in prows if g in srows]
if len(common)<100: raise SystemExit(f'Only {len(common)} shared genes among first 100; inspect source and prepared matrices')
source_indices={}
for i,col in enumerate(sh[1:]): source_indices.setdefault(source_key(col),[]).append((i,col))
rows=[]
for pi,donor in enumerate(ph[1:]):
 candidates={}
 for sample,original,tk in metadata_by_donor.get(donor,set()):
  for si,col in source_indices.get(sample,[]):
   try:
    pairs=[(float(prows[g][pi]),float(srows[g][si])) for g in common]
    match=all(math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-10) for a,b in pairs)
   except (ValueError,IndexError): match=False
   if match: candidates.setdefault((sample,tk),{'original_tissues':set(),'source_columns':set()}); candidates[(sample,tk)]['original_tissues'].add(original); candidates[(sample,tk)]['source_columns'].add(col)
 if len(candidates)==1:
  (sample,tk),info=next(iter(candidates.items()))
  status='unique_match'; tissue_status=tissue if in_requested_group(tk,tissue) else 'non_matching_tissue'
  original=' | '.join(sorted(info['original_tissues'])); cols=' | '.join(sorted(info['source_columns']))
 else:
  sample=''; tissue_status='unresolved'; status='no_match' if not candidates else 'multiple_matches'
  original=''; cols=' | '.join(sorted(c[0]+' ['+c[1]+']' for c in candidates))
 rows.append(dict(donor=donor,sample=sample,status=status,tissue_status=tissue_status,region=tk if len(candidates)==1 else '',original_tissue=original,source_columns=cols,matching_samples=len(candidates),genes_compared=len(common)))
out.mkdir(parents=True,exist_ok=True)
audit=out/'donor_sample_mapping_audit.tsv'
with tempfile.NamedTemporaryFile('w',dir=out,delete=False,newline='') as f:
 tmp=f.name; w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
os.replace(tmp,audit)
print(f'Mapping audit: {audit}; matched={sum(r["status"]=="unique_match" for r in rows)}, wrong_tissue={sum(r["tissue_status"]=="non_matching_tissue" for r in rows)}, unresolved={sum(r["status"]!="unique_match" for r in rows)}')
if any(r['status']!='unique_match' for r in rows): raise SystemExit('Unresolved sample mappings; inspect mapping audit before continuing.')
PYMAP
export SAMPLE_AUDIT="$OUTDIR/donor_sample_mapping_audit.tsv"

python3 - <<'PY'
import csv, math, os, statistics, tempfile, re
from pathlib import Path

base=Path(os.environ['INPUT_DIR']); out=Path(os.environ['OUTDIR']); tissue=os.environ['TISSUE']; cutoff=int(os.environ['MIN_JUNCTION_READS'])
out.parent.mkdir(parents=True,exist_ok=True)
paths={k:base/v for k,v in {'snp':f'snp_{tissue}.txt','expression':f'expression_{tissue}.txt','covariates':f'covariates_{tissue}_encoded.txt'}.items()}
for p in [*paths.values(),Path(os.environ['SAMPLE_AUDIT']),Path(os.environ['JUNCTION_TABLE']),base/'gene_location.txt',base/'snp_location.txt']:
 if not p.is_file(): raise SystemExit(f'Missing file: {p}')
def read_tsv(p):
 with p.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
def norm(s): return s.strip().replace('-','_')
audit=read_tsv(Path(os.environ['SAMPLE_AUDIT']))
required={'donor','sample','tissue_status'}
if not audit or not required.issubset(audit[0]): raise SystemExit('SAMPLE_AUDIT requires donor, sample, tissue_status columns')
bydonor={}
for r in audit:
 d=r['donor'].strip(); sample=r['sample'].strip()
 if not d or not sample or d in bydonor: raise SystemExit(f'Invalid or duplicate donor in sample audit: {d}')
 bydonor[d]=r
junctions={}
mapped_samples={norm(r['sample']) for r in bydonor.values()}
sample_regions={norm(r['sample']):r.get('region','') for r in bydonor.values()}
if len(sample_regions)!=len(bydonor): raise SystemExit('Sample mapped to multiple donors')
duplicate_agreements=0

def region_key(x):
 x=re.sub(r'[^a-z0-9]+',' ',str(x).lower()).strip()
 if 'cerebell' in x: return 'Cerebellum'
 if 'frontal' in x: return 'Frontal_Cortex'
 if 'cervical' in x: return 'Cervical_Spinal_Cord'
 if 'lumbar' in x or 'lumbosacral' in x: return 'Lumbar_Spinal_Cord'
 if 'motor' in x or 'ba4' in x: return 'Motor_Cortex'
 if 'thoracic' in x: return 'Thoracic_Spinal_Cord'
 if 'occipital' in x: return 'Cortex_Occipital'
 if 'temporal' in x: return 'Cortex_Temporal'
 if 'sensory' in x: return 'Cortex_Sensory'
 if 'unspecified' in x and 'cortex' in x: return 'Cortex_Unspecified'
 if 'cortex' in x: return 'Cortex_'+re.sub(r'[^a-z0-9]+','_',x).strip('_')
 if 'spinal' in x and 'cord' in x: return 'Spinal_Cord_'+re.sub(r'[^a-z0-9]+','_',x).strip('_')
 return ''

def stmn2_measurements(row):
 from decimal import Decimal, InvalidOperation
 status=row.get('junction_status', '').strip()
 fields=('stmn2_cryptic_reads', 'stmn2_canonical_reads', 'stmn2_junction_depth')
 values=[]
 for field in fields:
  value=row.get(field, '').strip()
  if not value:
   values.append(None)
  else:
   try:
    number=Decimal(value)
   except InvalidOperation:
    raise SystemExit(f'Invalid {field} for sample {row.get("sample")}: {value}')
   if not number.is_finite():
    raise SystemExit(f'Invalid {field} for sample {row.get("sample")}: {value}')
   values.append(number)
 return (status, *values)

for r in read_tsv(Path(os.environ['JUNCTION_TABLE'])):
 if r['dataset']!=os.environ['EXPERIMENT']: continue
 k=norm(r['sample'])
 if k not in mapped_samples: continue
 if tissue in ('Cortex','Spinal_Cord'):
  if not sample_regions.get(k) or region_key(r['tissue'])!=sample_regions[k]: continue
 elif region_key(r['tissue'])!=region_key(tissue): continue
 if k in junctions:
  if stmn2_measurements(junctions[k]) != stmn2_measurements(r):
   raise SystemExit(f'Conflicting STMN2 junction records for sample: {k}')
  duplicate_agreements+=1
  continue
 junctions[k]=r

print(f'Mapped samples with additional matching junction records: {duplicate_agreements}')
headers={}
for name,p in paths.items():
 with p.open() as f: headers[name]=f.readline().rstrip('\r\n').split('\t')
 h=headers[name][1:]
 if not h or len(set(h))!=len(h): raise SystemExit(f'Empty or duplicate donor header: {p}')
if not (headers['snp'][1:]==headers['expression'][1:]==headers['covariates'][1:]): raise SystemExit('Original SNP, expression and covariate donor order differs')
donors=headers['expression'][1:]
if set(donors)!=set(bydonor): raise SystemExit('Sample audit donor set does not match prepared expression donors')
rows=[]
for d in donors:
 m=bydonor[d]; j=junctions.get(norm(m['sample'])); status='eligible'
 c=n=depth=None
 if m['tissue_status'].strip().lower() not in {tissue.lower(), 'lumbar' if tissue == 'Lumbar_Spinal_Cord' else tissue.lower()}: status='wrong_or_unverified_tissue'
 elif j is None: status='missing_tissue_junction_record'
 elif j['junction_status']!='ok': status='junction_'+j['junction_status']
 else:
  try: c=int(j['stmn2_cryptic_reads']); n=int(j['stmn2_canonical_reads']); depth=int(j['stmn2_junction_depth'])
  except (KeyError,ValueError): raise SystemExit(f'Invalid junction counts for {d}')
  if min(c,n,depth)<0 or c+n!=depth: raise SystemExit(f'Inconsistent junction counts for {d}')
  if depth<cutoff: status='below_minimum_depth'
 rows.append(dict(donor=d,sample=m['sample'],region=m.get('region',''),tissue_status=m['tissue_status'],junction_status=j['junction_status'] if j else '',cryptic_reads=c,canonical_reads=n,depth=depth,fraction=c/depth if depth else None,eligible_depth5=bool(j and m['tissue_status'].strip().lower() in {tissue.lower(), 'lumbar' if tissue == 'Lumbar_Spinal_Cord' else tissue.lower()} and j['junction_status']=='ok' and depth is not None and depth>=5),eligible_depth10=bool(j and m['tissue_status'].strip().lower() in {tissue.lower(), 'lumbar' if tissue == 'Lumbar_Spinal_Cord' else tissue.lower()} and j['junction_status']=='ok' and depth is not None and depth>=10),status=status))
selected=[r for r in rows if r['status']=='eligible']; vals=[r['fraction'] for r in selected]
if len(vals)<3: raise SystemExit('Too few eligible donors')
mean=statistics.mean(vals); sd=statistics.stdev(vals)
if not math.isfinite(sd) or sd<=0: raise SystemExit('STMN2 fraction has zero or invalid variance')
for r in selected: r['STMN2_z']=(r['fraction']-mean)/sd
keep=[r['donor'] for r in selected]; indexes=[headers['snp'].index(d) for d in keep]
# Write in a temporary sibling directory and publish only when all files are complete.
staging=Path(tempfile.mkdtemp(prefix='.stmn2_prep_',dir=out.parent))
def write_table(name,fields,data):
 with (staging/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(data)
write_table('sample_audit.tsv',list(rows[0]),rows)
write_table('stmn2_scores.tsv',['donor','sample','region','cryptic_reads','canonical_reads','depth','fraction','STMN2_z'],selected)
summary=[]
for threshold in [5,10]:
 eligible=[r for r in rows if r[f'eligible_depth{threshold}']]
 summary.append(dict(minimum_depth=threshold,n_eligible=len(eligible),n_positive=sum(r['cryptic_reads']>0 for r in eligible),n_zero=sum(r['cryptic_reads']==0 for r in eligible),total_donors=len(rows)))
write_table('depth_5_vs_10_audit.tsv',list(summary[0]),summary)
write_table('score_parameters.tsv',['minimum_depth','n_donors','fraction_mean','fraction_sample_sd'],[dict(minimum_depth=cutoff,n_donors=len(selected),fraction_mean=mean,fraction_sample_sd=sd)])
for name,src in paths.items():
 dest=staging/src.name
 with src.open() as inf, dest.open('w') as outf:
  header=inf.readline().rstrip('\r\n').split('\t'); outf.write('\t'.join([header[0],*keep])+'\n')
  covnames=[]
  for line_no,line in enumerate(inf,2):
   fields=line.rstrip('\r\n').split('\t')
   if len(fields)!=len(header): raise SystemExit(f'{src}: wrong column count on line {line_no}')
   if name=='covariates': covnames.append(fields[0])
   outf.write('\t'.join([fields[0]]+[fields[i] for i in indexes])+'\n')
  if name=='covariates':
   if covnames.count('is_als')!=1 or 'STMN2_z' in covnames: raise SystemExit('Expected exactly one is_als row and no existing STMN2_z row')
   if tissue in ('Cortex','Spinal_Cord'):
    regions=sorted(set(r['region'] for r in selected))
    if '' in regions: raise SystemExit('Missing region for selected sample')
    print(f'Region reference: {regions[0]}; counts: '+str({x:sum(r['region']==x for r in selected) for x in regions}))
    for region in regions[1:]:
     name_region='region_'+re.sub(r'[^A-Za-z0-9_]+','_',region)
     if name_region in covnames: raise SystemExit(f'Region covariate already exists: {name_region}')
     outf.write(name_region+'\t'+'\t'.join('1' if r['region']==region else '0' for r in selected)+'\n')
   outf.write('STMN2_z\t'+'\t'.join(format(r['STMN2_z'],'.17g') for r in selected)+'\n')
for name in ['gene_location.txt','snp_location.txt']:
 (staging/name).symlink_to((base/name).resolve())
out.mkdir(parents=True, exist_ok=True)
for staged_file in staging.iterdir():
 os.replace(staged_file, out / staged_file.name)
staging.rmdir()
print(f'Prepared {len(selected)} donors, depth >= {cutoff}; mean={mean:.8g}, sd={sd:.8g}; output: {out}')
for s in summary: print(s)
PY
