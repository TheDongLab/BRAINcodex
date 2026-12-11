#!/bin/bash
#SBATCH --job-name=prep_STMN2_CE_circ_eQTL
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/prep_STMN2_CE_circ_eQTL_%j.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/prep_STMN2_CE_circ_eQTL_%j.err
#SBATCH --partition=day
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail
if [[ $# -lt 1 || -z "$1" ]]; then
    echo "Usage: sbatch prep_STMN2_CE_circ_eQTL.sh TISSUE" >&2
    exit 1
fi
export TISSUE="$1"
export EXPERIMENT="${EXPERIMENT:-target_ALS}"
[[ "$EXPERIMENT" == target_ALS ]] || { echo "Target ALS only" >&2; exit 1; }
export BASE="${BASE:-$HOME/donglab/data/$EXPERIMENT}"
export QTL_TYPE="circ_eQTL"
module --force purge
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
module load deepTools
python3 - <<'PY'
import csv, math, os, re, shutil, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(os.environ['BASE']); tissue=os.environ['TISSUE']; q=os.environ['QTL_TYPE']
base=root/tissue/q; score_dir=root/tissue/'eQTL'/'STMN2_CE_results'; out=base/'STMN2_CE_results'
phenotype={'sQTL':f'splicing_{tissue}.txt','cQTL':f'circ_{tissue}.txt','circ_eQTL':f'expression_{tissue}.txt'}[q]
location={'sQTL':'splicing_location.txt','cQTL':'circ_location.txt','circ_eQTL':'gene_location.txt'}[q]
files={'snp':base/f'snp_{tissue}.txt','phenotype':base/phenotype,'covariates':base/f'covariates_{tissue}_encoded.txt'}
scores_path=score_dir/'stmn2_scores.tsv'
for path in [*files.values(),scores_path,base/location,base/'snp_location.txt']:
 if not path.is_file(): raise SystemExit(f'Missing required input: {path}')
scores=pd.read_csv(scores_path,sep='\t',dtype=str,keep_default_na=False)
if not {'donor','sample','STMN2_z'}.issubset(scores.columns): raise SystemExit('STMN2 scores missing donor, sample or STMN2_z')
if scores['donor'].duplicated().any() or (scores['donor']=='').any(): raise SystemExit('Duplicate or empty score donors')
scores['STMN2_z']=pd.to_numeric(scores['STMN2_z'],errors='coerce')
if not np.isfinite(scores['STMN2_z']).all(): raise SystemExit('Invalid STMN2_z values')
def norm(s): return str(s).strip().replace('-','_')
def header(p):
 with p.open() as f: h=f.readline().rstrip('\r\n').split('\t')
 if len(h)<2 or len(h[1:])!=len(set(h[1:])): raise SystemExit(f'Invalid donor header: {p}')
 return h
headers={k:header(p) for k,p in files.items()}
if not (headers['snp'][1:]==headers['phenotype'][1:]==headers['covariates'][1:]): raise SystemExit('Input SNP, phenotype and covariate donor order differs')
lookup=scores.set_index('donor',verify_integrity=True); donors=[d for d in headers['phenotype'][1:] if d in lookup.index]
if len(donors)<3: raise SystemExit(f'Too few overlapping donors: {len(donors)}')
if len({norm(lookup.loc[d,'sample']) for d in donors})!=len(donors): raise SystemExit('Duplicate RNA samples in selected STMN2 scores')
if np.std(lookup.loc[donors,'STMN2_z'].to_numpy(float),ddof=1)==0: raise SystemExit('No STMN2 score variation')
# Verify the phenotype's own RNA sample using recorded circ-eQTL provenance,
# or compare the source phenotype matrix to the prepared matrix for sQTL/cQTL.
audit=[]
if q=='circ_eQTL':
 provenance=base/'selected_samples.tsv'
 if not provenance.is_file(): raise SystemExit(f'Missing circ-eQTL provenance: {provenance}')
 p=pd.read_csv(provenance,sep='\t',dtype=str,keep_default_na=False)
 if not {'donor_id','sample_id'}.issubset(p.columns) or p.donor_id.duplicated().any(): raise SystemExit('Invalid circ-eQTL provenance')
 p=p.set_index('donor_id')
 for d in donors:
  observed=p.loc[d,'sample_id'] if d in p.index else ''
  audit.append(dict(donor=d,stmn2_sample=lookup.loc[d,'sample'],phenotype_sample=observed,status='match' if observed and norm(observed)==norm(lookup.loc[d,'sample']) else 'mismatch_or_missing',features_compared='recorded_provenance'))
else:
 source=root/'QTL'/('splicing_matrix.txt' if q=='sQTL' else 'circ_matrix.txt')
 if not source.is_file(): raise SystemExit(f'Missing source matrix: {source}')
 # Check a reproducible screen; duplicate, tied or sparse phenotype profiles may match multiple samples.
 source_header=header(source); samplecols={}
 for col in source_header[1:]: samplecols.setdefault(re.sub(r'_[xy]$','',norm(col)),[]).append(col)
 requested={col for d in donors for col in samplecols.get(norm(lookup.loc[d,'sample']),[])}
 if not requested: raise SystemExit('No source columns found for STMN2 samples')
 frame=pd.read_csv(source,sep='\t',usecols=lambda c: c==source_header[0] or c in requested,nrows=1000,index_col=0)
 screen=pd.read_csv(files['phenotype'],sep='\t',usecols=lambda c: c==headers['phenotype'][0] or c in donors,nrows=1000,index_col=0)
 if frame.index.has_duplicates or screen.index.has_duplicates: raise SystemExit('Duplicate feature IDs in sample validation screen')
 common=screen.index.intersection(frame.index)
 for d in donors:
  matches=[]; best=0
  for col in samplecols.get(norm(lookup.loc[d,'sample']),[]):
   a=pd.to_numeric(screen.loc[common,d],errors='coerce').to_numpy(); b=pd.to_numeric(frame.loc[common,col],errors='coerce').to_numpy(); valid=np.isfinite(a)&np.isfinite(b); n=int(valid.sum())
   if n and np.allclose(a[valid],b[valid],rtol=1e-8,atol=1e-10): matches.append(col); best=max(best,n)
  audit.append(dict(donor=d,stmn2_sample=lookup.loc[d,'sample'],phenotype_sample=' | '.join(matches),status='values_match' if matches else 'no_match_or_no_comparable_values',features_compared=best))
out.mkdir(parents=True,exist_ok=True)
audit_path=out/'sample_alignment_audit.tsv'; pd.DataFrame(audit).to_csv(audit_path,sep='\t',index=False)
# Exclude donors whose circRNA phenotype and STMN2 score use different RNA samples; retain the full set of decisions in sample_alignment_audit.tsv.
matched_donors = {r['donor'] for r in audit if r['status'] == 'match'}
excluded_donors = [d for d in donors if d not in matched_donors]
donors = [d for d in donors if d in matched_donors]

print(f'Excluded {len(excluded_donors)} donors with mismatched or missing samples: '
      + ', '.join(excluded_donors))
print(f'Retained {len(donors)} donors with matched RNA samples')

if len(donors) < 3:
    raise SystemExit(f'Too few matched donors remain: {len(donors)}')

if np.std(lookup.loc[donors, 'STMN2_z'].to_numpy(float), ddof=1) == 0:
    raise SystemExit('No STMN2 score variation among matched donors')
# Stage aligned output files, preserving source donor order and existing result directories.
staging=Path(tempfile.mkdtemp(prefix='.stmn2_prep_',dir=out.parent))
indices=[headers['phenotype'].index(d) for d in donors]
# Apply outcome eligibility to the final aligned donors before QTL testing.
# Keep the existing fraction values and preserve missing PSI as missing.
required_count = math.ceil(0.20 * len(donors))
required_nonboundary = math.ceil(0.05 * len(donors))
count_support = {}
if q in ('cQTL', 'circ_eQTL'):
 count_path = root / 'QTL' / 'circ_counts_matrix.txt'
 if not count_path.is_file(): raise SystemExit(f'Missing back-splice count matrix: {count_path}')
 wanted = set()
 with files['phenotype'].open(newline='') as inp:
  rd=csv.reader(inp,delimiter='\t'); next(rd)
  for row in rd:
   if not row or not row[0] or row[0] in wanted: raise SystemExit('Empty or duplicate phenotype ID')
   wanted.add(row[0])
 with count_path.open(newline='') as inp:
  rd=csv.reader(inp,delimiter='\t'); ch=next(rd)
  if not ch or ch[0]!='circ_id' or len(set(ch))!=len(ch): raise SystemExit('Invalid circ count header')
  bykey={}
  for i,col in enumerate(ch[1:],1): bykey.setdefault(norm(col),[]).append(i)
  ci=[]
  for d in donors:
   key=norm(lookup.loc[d,'sample']); matches=bykey.get(key,[])
   if len(matches)!=1: raise SystemExit(f'Expected one count column for {d} ({key}), got {len(matches)}')
   ci.append(matches[0])
  for line,row in enumerate(rd,2):
   if not row or row[0] not in wanted: continue
   if len(row)!=len(ch): raise SystemExit(f'Invalid count matrix row {line}')
   if row[0] in count_support: raise SystemExit(f'Duplicate count ID: {row[0]}')
   try: vals=np.array([float(row[i]) for i in ci],dtype=float)
   except ValueError: raise SystemExit(f'Nonnumeric count in {row[0]}')
   if not np.all(np.isfinite(vals) & (vals>=0) & (vals==np.floor(vals))): raise SystemExit(f'Invalid count in {row[0]}')
   count_support[row[0]]=int(np.sum(vals>=2))
 missing=wanted-set(count_support)
 if missing: raise SystemExit(f'{len(missing)} phenotype IDs missing from count matrix; examples: {sorted(missing)[:5]}')
audit_handle=(staging/'phenotype_eligibility.tsv').open('w',newline='')
audit_writer=csv.writer(audit_handle,delimiter='\t',lineterminator='\n')
audit_writer.writerow(['feature_id','n_samples','n_observed','n_nonboundary','sample_variance','n_samples_reads_ge_2','minimum_samples','pass_filter','failure_reason'])
eligibility_seen=set(); eligibility_pass=0
def phenotype_eligible(row):
 global eligibility_pass
 feature=row[0]
 if not feature or feature in eligibility_seen: raise SystemExit(f'Empty or duplicate phenotype ID: {feature}')
 eligibility_seen.add(feature)
 vals=[]
 for i in indices:
  value=row[i].strip()
  if value in ('','NA','NaN','nan'): continue
  try: x=float(value)
  except ValueError: raise SystemExit(f'Nonnumeric phenotype value for {feature}: {value}')
  if not np.isfinite(x): raise SystemExit(f'Nonfinite phenotype value for {feature}')
  if q in ('sQTL','cQTL') and not 0<=x<=1: raise SystemExit(f'Fraction out of range: {feature}')
  vals.append(x)
 n=len(vals); var=float(np.var(vals,ddof=1)) if n>=2 else float('nan')
 nb=sum(0.001<x<0.999 for x in vals) if q=='sQTL' else None
 support=count_support.get(feature) if q!='sQTL' else None
 reasons=[]
 if q=='sQTL':
  if n < math.ceil(.80*len(donors)): reasons.append('low_observed')
  if nb < required_nonboundary: reasons.append('low_nonboundary')
  if not np.isfinite(var) or var <= 1e-4: reasons.append('low_variance')
  if feature == 'chr8:+:79611214-79616822': reasons.append('stmn2_proxy_cryptic_junction')
 else:
  if support < required_count: reasons.append('low_backsplice_support')
  if not np.isfinite(var) or var <= 0: reasons.append('invariant_or_missing')
 passed=not reasons
 eligibility_pass+=int(passed)
 audit_writer.writerow([feature,len(donors),n,'' if nb is None else nb,'' if not np.isfinite(var) else format(var,'.17g'),'' if support is None else support,required_nonboundary if q=='sQTL' else required_count,int(passed),','.join(reasons)])
 return passed
for kind,path in files.items():
 with path.open(newline='') as src,(staging/path.name).open('w',newline='') as dst:
  reader=csv.reader(src,delimiter='\t'); writer=csv.writer(dst,delimiter='\t',lineterminator='\n'); h=next(reader); writer.writerow([h[0],*donors]); names=[]
  for line,row in enumerate(reader,2):
   if len(row)!=len(h): raise SystemExit(f'Incorrect number of columns: {path}, line {line}')
   if kind=='covariates': names.append(row[0])
   if kind!='phenotype' or phenotype_eligible(row):
    writer.writerow([row[0],*[row[i] for i in indices]])
  if kind=='covariates':
   if names.count('is_als')!=1 or 'STMN2_z' in names: raise SystemExit('Expected one is_als row and no STMN2_z row')
   if tissue in ('Cortex','Spinal_Cord'):
    if 'region' not in lookup.columns: raise SystemExit('Combined cohort requires region in STMN2 scores; rerun eQTL prep')
    regions=[str(lookup.loc[d,'region']).strip() for d in donors]
    if any(not region for region in regions): raise SystemExit('Missing region in STMN2 scores')
    levels=sorted(set(regions))
    print(f'Region reference: {levels[0]}; counts: '+str({region:regions.count(region) for region in levels}))
    for region in levels[1:]:
     cov_name='region_'+re.sub(r'[^A-Za-z0-9_]+','_',region)
     if cov_name in names: raise SystemExit(f'Region covariate already exists: {cov_name}')
     writer.writerow([cov_name,*[int(x==region) for x in regions]])
     names.append(cov_name)
   writer.writerow(['STMN2_z',*[format(float(lookup.loc[d,'STMN2_z']),'.17g') for d in donors]])
audit_handle.close()
if eligibility_pass == 0: raise SystemExit('No phenotypes passed eligibility; existing prepared files were not replaced')
print(f'Eligibility: {eligibility_pass} / {len(eligibility_seen)} phenotypes passed; audit: {out / "phenotype_eligibility.tsv"}')
for name in (location,'snp_location.txt'):
 (staging/name).symlink_to((base/name).resolve())
lookup.loc[donors].reset_index().to_csv(staging/'stmn2_scores.tsv',sep='\t',index=False)
for name in ('depth_5_vs_10_audit.tsv','score_parameters.tsv'):
 src=score_dir/name
 if src.is_file(): shutil.copy2(src,staging/name)
# Candidate flags only: .junc-to-PSI +1 end conversion is provisional.
if q=='sQTL':
 with (staging/'stmn2_junction_overlap_audit.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['event_id','category','coordinate_note'])
  with files['phenotype'].open() as src:
   next(src)
   for row in src:
    event=row.split('\t',1)[0]; m=re.fullmatch(r'chr8:([+-]):(\d+)-(\d+)',event)
    if not m: continue
    strand,left,right=m.group(1),int(m.group(2)),int(m.group(3))
    if strand=='+' and left==79611214 and right in (79616822,79636802): cat='proxy_cryptic_junction' if right==79616822 else 'proxy_canonical_junction'
    elif left in (79611214,79616822,79636802) or right in (79611214,79616822,79636802): cat='shares_proxy_coordinate'
    else: continue
    w.writerow([event,cat,'provisional_junc_end_plus_1'])
for path in staging.iterdir(): os.replace(path,out/path.name)
staging.rmdir()
print(f'{q} {tissue}: {len(donors)} donors prepared; sample audit: {audit_path}')
if q!='circ_eQTL': print('Sample comparison is a limited phenotype-value screen, not definitive provenance.')
PY
