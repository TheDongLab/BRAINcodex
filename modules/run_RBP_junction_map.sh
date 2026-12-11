#!/bin/bash
#SBATCH --job-name=rbp_junction_map
#SBATCH --partition=week
#SBATCH --array=0-5
#SBATCH --cpus-per-task=1
#SBATCH --mem=499G
#SBATCH --time=7-00:00:00
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/rbp_junction_map_%A_%a.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/rbp_junction_map_%A_%a.err
set -euo pipefail
TASK_PYTHON=${TASK_PYTHON:-/home/zw529/donglab/pipelines/modules/miniconda3/bin/python}
if [[ ! -x "$TASK_PYTHON" ]]; then
    echo "ERROR: Python executable not found: $TASK_PYTHON" >&2
    exit 1
fi
"$TASK_PYTHON" -I -c 'import sys, numpy, pandas, scipy; print("Python:", sys.executable); print("numpy:", numpy.__version__, "pandas:", pandas.__version__, "scipy:", scipy.__version__)' || {
    echo "ERROR: Install numpy, pandas and scipy in this Python environment, or set TASK_PYTHON to a suitable Python executable." >&2
    exit 1
}
export JUNCBINDER_SCRIPT="$0"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$TASK_PYTHON" -I -u - "$@" <<'PY'
import argparse, csv, gzip, json, math, re, sys, sqlite3, hashlib, os, base64
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
try:
 from scipy.stats import t as tdist
 from scipy.linalg import qr
except ImportError:
 sys.exit('Missing scipy; set TASK_PYTHON to an environment containing numpy, pandas and scipy.')

HOME=Path.home(); BASE=HOME/'donglab/data'; REF=HOME/'donglab/references/genome/Homo_sapiens'
p=argparse.ArgumentParser(description='Cohort- and tissue-specific RBP expression / unannotated junction associations.')
p.add_argument('--logo-dir',type=Path,default=Path.home()/'donglab/projects/juncBinder/logos',help='Directory containing juncBinder_dong_logo.png and juncBinder_yale_logo.png')
p.add_argument('--html-only',action='store_true',help='Refresh existing HTML maps without rerunning analysis')
p.add_argument('--force',action='store_true',help='Recompute completed tissues')
p.add_argument('--sample-status-file',type=Path,help='Optional TSV with sample_id and status columns; values Control, Disease, Unknown')
p.add_argument('--batch-size',type=int,default=512,help='RBP batch size')
p.add_argument('--cohort',choices=['both','target','answer'],default='both')
p.add_argument('--tissues',nargs='+',help='Exact tissue directory names; default: discover directories with RNAseq/Processed')
p.add_argument('--outdir',type=Path,default=BASE/'target_ALS/QTL/rbp_junction_map')
p.add_argument('--gtf',type=Path,default=REF/'UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf')
p.add_argument('--rbp-list',type=Path,default=REF/'RBP2GO/RNA_binding_proteins/RNABP_list.csv')
p.add_argument('--min-samples',type=int,default=20)
p.add_argument('--min-reads',type=int,default=5,help='Minimum cluster reads per sample for a valid usage measurement')
p.add_argument('--min-carriers',type=int,default=5,help='Minimum samples with at least one junction read')
p.add_argument('--min-tpm',type=float,default=1.0,help='Minimum median RBP TPM')
p.add_argument('--fdr',type=float,default=0.05)
p.add_argument('--encode-dir',type=Path,default=REF/'ENCODE/eCLIP_GRCh38')
p.add_argument('--encode-max-kb',type=float,default=1000,help='Maximum peak distance in kb for ENCODE candidate selection')
p.add_argument('--max-map-edges',type=int,default=1000,help='Maximum edges displayed in HTML; all significant results remain in tables')
a=p.parse_args()
TASKS=[('answer','iPSC_Motor_Neuron'),('target','Motor_Cortex'),('target','Cervical_Spinal_Cord'),('target','Lumbar_Spinal_Cord'),('target','Frontal_Cortex'),('target','Cerebellum')]
task=int(os.environ.get('SLURM_ARRAY_TASK_ID','-1'))
if task not in range(6): sys.exit('Submit as array with sbatch, or set SLURM_ARRAY_TASK_ID=0..5')
a.cohort,tissue_selected=TASKS[task]
a.tissues=[tissue_selected]
if a.html_only:
 source=Path(os.environ['JUNCBINDER_SCRIPT']).read_text()
 template=source.split("   html="+"'"*3,1)[1].split("'"*3+".replace('DATA',data)",1)[0]
 out=a.outdir/a.cohort/tissue_selected
 for kind in ('ALL_RBPs','ENCODE_RBPs'):
  path=out/f'{tissue_selected}_{kind}_matching_map.html'
  if not path.is_file(): sys.exit('Missing existing HTML: '+str(path))
  old=path.read_text(); start=old.find('const E=')
  if start<0: sys.exit('Missing embedded association data: '+str(path))
  start+=len('const E='); _,end=json.JSONDecoder().raw_decode(old[start:]); data=old[start:start+end]
  match=re.search(r"\bTOTAL\s*=\s*(\d+|null)\s*;",old[start+end:])
  total=match.group(1) if match else 'null'
  html=template.replace('DATA',data).replace('MAP_KIND_TOKEN',kind).replace('TOTAL_TOKEN',total)
  for logo in ('dong','yale'):
   match=re.search(r'class="'+logo+r'-logo"[^>]*src="data:image/png;base64,([^"]+)"',old)
   if not match: sys.exit('Missing '+logo+' logo in '+str(path))
   html=html.replace('LOGO_'+logo.upper()+'_TOKEN',match.group(1))
  tmp=path.with_suffix('.html.tmp'); tmp.write_text(html); tmp.replace(path)
  print('Updated:',path,flush=True)
 sys.exit(0)
if a.batch_size<1 or a.min_samples<5 or a.min_reads<1 or a.min_carriers<2 or not 0<a.fdr<=1: p.error('Invalid threshold')
for f in [a.gtf,a.rbp_list]:
 if not f.is_file(): sys.exit('Missing input: '+str(f))
def chrom(s): return re.sub(r'^chr','',str(s),flags=re.I)
def normid(s): return re.sub(r'[-_]','',str(s)).upper()
def op(p): return gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)
def bh(x):
 x=np.asarray(x); order=np.argsort(x); vals=x[order]*len(x)/np.arange(1,len(x)+1); vals=np.minimum.accumulate(vals[::-1])[::-1]; out=np.empty(len(x)); out[order]=np.minimum(vals,1); return out
rbps=pd.read_csv(a.rbp_list,comment='#',usecols=['Gene_Name','RBP_status','Listing_Count'],dtype=str).fillna('')
rbps=rbps[(rbps.RBP_status.str.strip().str.upper()=='RBP') & (pd.to_numeric(rbps.Listing_Count,errors='coerce')>6)]
if 'Gene_Name' not in rbps: sys.exit('RBP list lacks Gene_Name')
symbols=set(rbps.Gene_Name.str.strip())-{''}
transcripts=defaultdict(list); gene_symbols=defaultdict(set); gene_intervals=defaultdict(list)
with op(a.gtf) as f:
 for line in f:
  if line.startswith('#'): continue
  x=line.rstrip('\n').split('\t')
  if len(x)<9 or x[2] not in ('exon','gene'): continue
  attrs=dict(re.findall(r'(\S+)\s+"([^"]+)"',x[8])); gid=attrs.get('gene_id','').split('.')[0]; name=attrs.get('gene_name',''); tx=attrs.get('transcript_id','')
  if x[2]=='gene':
   if name: gene_intervals[(chrom(x[0]),x[6])].append((int(x[3]),int(x[4]),name))
   continue
  if name in symbols and gid: gene_symbols[gid].add(name)
  if tx: transcripts[(chrom(x[0]),x[6],tx)].append((int(x[3]),int(x[4])))
annotated=set()
for (c,s,_),exons in transcripts.items():
 exons=sorted(set(exons))
 for left,right in zip(exons,exons[1:]):
  if left[1]<right[0]: annotated.add((c,s,left[1],right[0]))
del transcripts
print('RBP symbols:',len(symbols),'mapped Ensembl IDs:',len(gene_symbols),'annotated junctions:',len(annotated),flush=True)

from bisect import bisect_right

class PeakIndex:
    def __init__(self, peaks):
        self.entries = sorted(peaks, key=lambda p: (p[0], p[1]))
        self.starts = [p[0] for p in self.entries]
        self.prefix_max_end = []
        self.prefix_max_index = []
        max_end = -1
        for i, (_, end, _) in enumerate(self.entries):
            if end > max_end:
                max_end, max_i = end, i
            self.prefix_max_end.append(max_end)
            self.prefix_max_index.append(max_i)
    def nearest(self, point0):
        i = bisect_right(self.starts, point0) - 1
        hits = []
        if i >= 0:
            j = self.prefix_max_index[i]
            start, end, payload = self.entries[j]
            hits.append((max(0, point0 - (end - 1)), start, end, payload))
        if i + 1 < len(self.entries):
            start, end, payload = self.entries[i + 1]
            hits.append((max(0, start - point0), start, end, payload))
        return min(hits, default=None, key=lambda x: (x[0], x[1], x[2]))

def match(index, chrom, strand, rbp, start1, end1):
    """Return closest peak for matching RBP/chromosome/strand, or None."""
    tree = index.get((rbp, chrom.removeprefix('chr'), strand))
    if tree is None:
        return None
    choices = [tree.nearest(start1 - 1), tree.nearest(end1 - 1)]
    return min((x for x in choices if x is not None), default=None, key=lambda x: (x[0], x[1], x[2]))


def load_encode_peaks(folder):
 meta=pd.read_csv(folder/'metadata.tsv',sep='\t',dtype=str).fillna('')
 meta=meta[(meta['File format']=='bed narrowPeak') & (meta['File assembly']=='GRCh38') & (meta['Output type']=='peaks') & (meta['File Status']=='released')]
 if meta.empty: raise RuntimeError('No matching ENCODE peak files')
 peaks=defaultdict(list); missing=[]; invalid=0
 for row in meta.to_dict('records'):
  accession=row['File accession']; path=folder/(accession+'.bed.gz')
  if not path.is_file(): missing.append(accession); continue
  target=re.sub(r'-human$','',row['Experiment target'],flags=re.I).strip()
  details={'rbp':target,'cell_type':row['Biosample term name'],'replicate':row['Biological replicate(s)'],'file':accession,'experiment':row['Experiment accession'],'analysis':row.get('File analysis title','')}
  with gzip.open(path,'rt') as f:
   for line in f:
    parts=line.split()
    if len(parts)<6 or parts[5] not in ('+','-'): invalid+=1; continue
    try: left,right=int(parts[1]),int(parts[2])
    except ValueError: invalid+=1; continue
    if left<0 or right<=left: invalid+=1; continue
    
    try: score=float(parts[6])
    except (ValueError,IndexError): continue
    if not math.isfinite(score): continue
    peaks[(target,chrom(parts[0]),parts[5],details['cell_type'])].append((left,right,dict(details,score=score)))
 if missing: raise RuntimeError('Missing ENCODE peak files: '+','.join(missing))
 print('ENCODE peak indexes:',len(peaks),'invalid lines:',invalid,flush=True)
 return {k:PeakIndex(v) for k,v in peaks.items()}

def closest_peaks(idx,edge):
 from bisect import bisect_right
 result=[]; radius=int(a.encode_max_kb*1000)
 for rbp in edge['rbp_gene'].split(';'):
  for cell in ('K562','HepG2','adrenal gland'):
   tree=idx.get((rbp,chrom(edge['chrom']),edge['strand'],cell))
   if tree is None: continue
   candidates=[]; seen=set()
   for point in (int(edge['start'])-1,int(edge['end'])-1):
    i=bisect_right(tree.starts,point+radius)-1
    while i>=0 and tree.prefix_max_end[i]>=point-radius+1:
     left,right,details=tree.entries[i]
     distance=min(max(left-q,q-(right-1),0) for q in (int(edge['start'])-1,int(edge['end'])-1))
     if distance<=radius:
      key=(left,right,details['file'])
      if key not in seen: candidates.append((distance,left,right,details));seen.add(key)
     i-=1
   candidates.sort(key=lambda x:(x[0],-x[3]['score'],x[1],x[2],x[3]['file']))
   best={}
   for dist,left,right,details in candidates:
    group=(details['experiment'],details['replicate'])
    if details['score']>best.get(group,float('-inf')):
     best[group]=details['score'];result.append(dict(details,distance_bp=int(dist),start=int(left),end=int(right)))
 return result

def read_junc(path):
 d=Counter()
 with op(path) as f:
  for line in f:
   v=line.split()
   if len(v)<6 or v[5] not in ('+','-'): continue
   try: start,end,count=int(v[1]),int(v[2])+1,int(v[4])
   except ValueError: continue
   if count<0 or end<=start or end-start>100000: continue
   d[(chrom(v[0]),v[5],start,end)]+=count
 return d

def expression(path):
 df=pd.read_csv(path,sep='\t',usecols=['gene_id','TPM'],dtype={'gene_id':str})
 df['gene_id']=df.gene_id.str.split('.').str[0]; df['TPM']=pd.to_numeric(df.TPM,errors='coerce')
 df=df[df.gene_id.isin(gene_symbols)].groupby('gene_id',as_index=True).TPM.sum(min_count=1)
 return df.to_dict()

def loadmeta(cohort,root):
 if cohort=='target':
  m=pd.read_csv(root/'targetALS_rnaseq_metadata.csv',dtype=str,low_memory=False).fillna(''); key='externalsampleid'; subject='externalsubjectid'
  cov=['sex','age_at_death','rin','post_mortem_interval_in_hours','platform','subject_group']
 else:
  m=pd.read_csv(root/'aals_dataportal_datatable.csv',dtype=str,low_memory=False).fillna(''); key='Participant_ID'; subject='Participant_ID'
  cov=['SEX','Age_at_First_PBMC_Collection','Batch','SUBJECT_GROUP']
 if key not in m: raise ValueError('Metadata missing '+key)
 m['_key']=m[key].map(normid); m=m[m._key!=''].copy(); cols=[subject]+[c for c in cov if c in m]
 rows=[]
 for k,g in m.groupby('_key',sort=False):
  row={'_key':k}
  for c in cols:
   vals=sorted(set(v.strip() for v in g[c] if str(v).strip() and str(v).lower() not in ('nan','unknown','na','n/a')))
   row[c]=vals[0] if len(vals)==1 else ''
  rows.append(row)
 return pd.DataFrame(rows).set_index('_key'),subject,[c for c in cov if c in m]

def status_table(cohort,root,samples,meta):
 if cohort=='target':
  def classify(value):
   v=re.sub(r'[-_]+',' ',str(value).strip().lower()); v=re.sub(r'\s+',' ',v)
   if v in ('non neurological control','non neurological controls','healthy control','healthy controls'): return 'Control'
   if 'control' not in v and not re.search(r'\bpre[ -]?f?als\b',v) and (re.search(r'\bamyotrophic lateral sclerosis\b',v) or re.search(r'\bals\b',v)): return 'Disease'
   return 'Unknown'
  raw=meta['subject_group'] if 'subject_group' in meta else pd.Series('',index=meta.index)
  labels=[classify(x) for x in raw]
 else:
  participants=pd.read_csv(root/'aals_participants.csv',dtype=str,low_memory=False).fillna('')
  if not {'Participant_ID','Case_Control'}.issubset(participants.columns): raise ValueError('aals_participants.csv must include Participant_ID and Case_Control')
  participants['_key']=participants.Participant_ID.map(normid)
  lookup={}
  for k,g in participants.groupby('_key',sort=False):
   vals={v.strip().lower() for v in g.Case_Control if v.strip() and v.strip().lower() not in ('nan','unknown','na','n/a')}
   lookup[k]=('Disease' if vals=={'case'} else 'Control' if vals=={'control'} else 'Unknown')
  labels=[lookup.get(key,'Unknown') for _,key,_,_ in samples]
  raw=[str(lookup.get(key,'Unknown')) for _,key,_,_ in samples]
 if len(labels)!=len(samples): raise ValueError('Disease status sample alignment failed')
 summary=pd.DataFrame({'sample_id':[x[0] for x in samples],'metadata_key':[x[1] for x in samples],'status_source_value':list(raw),'status':labels})
 return labels,summary

def design(meta,covs):
 keep=[]; encoded=[]
 for c in covs:
  z=meta[c].replace('',np.nan); z=z.str.strip().str.lower() if c.lower() in ('sex','subject_group') else z; numeric=pd.to_numeric(z,errors='coerce')
  numeric_col=c.lower() in ('age_at_death','rin','post_mortem_interval_in_hours','age_at_first_pbmc_collection')
  if numeric_col:
   if numeric.notna().sum()>=max(a.min_samples,int(.8*len(meta))) and numeric.nunique()>1: keep.append(c); encoded.append(numeric.rename(c))
  else:
   if z.notna().sum()>=max(a.min_samples,int(.8*len(meta))) and 1<z.nunique()<=10:
    keep.append(c); encoded.append(pd.get_dummies(z,prefix=c,drop_first=True,dtype=float).where(z.notna(),np.nan))
 if not encoded: return np.ones((len(meta),1)),np.ones(len(meta),dtype=bool),keep
 mat=pd.concat(encoded,axis=1); valid=mat.notna().all(axis=1).to_numpy(); X=np.column_stack([np.ones(len(meta)),mat.fillna(0).to_numpy(dtype=float)])
 return X,valid,keep

def run(cohort):
 root=BASE/('target_ALS' if cohort=='target' else 'answer_ALS'); metadata,subject,covs=loadmeta(cohort,root)
 aliases={
 'Motor_Cortex':['Motor Cortex Lateral','Motor Cortex Medial','Lateral Motor Cortex','Medial Motor Cortex','Primary Motor Cortex L','Primary Motor Cortex M','Cortex_Motor_Unspecified','Cortex_Motor_BA4','BA4 Motor Cortex','Lateral_motor_cortex','Motor_Cortex_Lateral','Motor_Cortex_Medial','Lateral_Motor_Cortex','Medial_Motor_Cortex','Primary_Motor_Cortex_L','Primary_Motor_Cortex_M','Motor_Cortex'],
 'Cervical_Spinal_Cord':['Spinal_Cord_Cervical','Cervical Spinal Cord','Cervical_spinal_cord','Spinal_cord_Cervical','Cervical_Spinal_Cord'],
 'Lumbar_Spinal_Cord':['Lumbar Spinal Cord','Spinal_Cord_Lumbosacral','Lumbosacral_Spinal_Cord','Lumbar_spinal_cord','Lumbar_Spinal_Cord'],
 'Frontal_Cortex':['Frontal Cortex','Frontal_Cortex'],'Cerebellum':['Cerebellum'],'iPSC_Motor_Neuron':['iPSC_Motor_Neuron']}
 tissue_name=tissue_selected
 dirs=[root/x/'RNAseq/Processed' for x in aliases[tissue_name] if (root/x/'RNAseq/Processed').is_dir()]
 print('Input directories:',*[str(x) for x in dirs],flush=True)
 if not dirs: raise RuntimeError('No input directories for '+tissue_name)
 for tissue in [root/tissue_name]:
  out=a.outdir/cohort/tissue_name; out.mkdir(parents=True,exist_ok=True)
  marker=out/'COMPLETE.json'
  options={k:str(v) for k,v in vars(a).items() if k not in ('force','html_only','tissues','cohort')}
  fingerprint=hashlib.sha256(json.dumps(options,sort_keys=True).encode()).hexdigest()
  if marker.exists() and not a.force:
   old=json.loads(marker.read_text())
   if old.get('settings')==fingerprint: print('Already complete:',out,flush=True); continue
   raise RuntimeError('Different settings; use --force')
  if marker.exists(): marker.unlink()
  audit=[]; samples=[]; seen=set()
  for d in sorted(d for processed in dirs for d in processed.iterdir()):
   if not d.is_dir(): continue
   key=normid(d.name); jf=d/'leafcutter/juncs'/f'{d.name}.junc'; ef=d/'normalization.tab'; reason=''
   if not jf.is_file() or not ef.is_file(): reason='missing_junction_or_expression'
   elif ef.stat().st_size==0 or sum(1 for _ in ef.open())<=1: reason='empty_expression_file'
   elif key not in metadata.index: reason='metadata_not_matched'
   elif not str(metadata.loc[key,subject]).strip(): reason='missing_or_conflicting_subject'
   else:
    sid=normid(metadata.loc[key,subject])
    if sid in seen: reason='duplicate_subject_excluded'
    else: seen.add(sid)
   audit.append({'sample':d.name,'source_directory':str(d),'metadata_key':key,'status':reason or 'included'})
   if not reason: samples.append((d.name,key,jf,ef))
  pd.DataFrame(audit,columns=['sample','source_directory','metadata_key','status']).to_csv(out/'sample_audit.tsv',sep='\t',index=False)
  if len(samples)<a.min_samples: print(tissue.name,'too few matched samples',len(samples),flush=True); continue
  meta=metadata.loc[[s[1] for s in samples]].copy()
  if a.sample_status_file is None:
   _,status_audit=status_table(cohort,root,samples,meta)
   status_audit.to_csv(out/'sample_status_mapping.tsv',sep='\t',index=False)
   status_path=out/'sample_status_mapping.tsv'
  else: status_path=a.sample_status_file
  status_df=pd.read_csv(status_path,sep='\t',dtype=str,keep_default_na=False)
  if not {'sample_id','status'}.issubset(status_df.columns): raise ValueError('Status TSV must contain sample_id and status columns')
  status_df['sample_id']=status_df.sample_id.str.strip();status_df['status']=status_df.status.str.strip().str.lower()
  if (status_df.sample_id=='').any(): raise ValueError('Status TSV contains blank sample_id')
  invalid=~status_df.status.isin(['control','disease','unknown',''])
  if invalid.any(): raise ValueError('Unsupported status values: '+str(sorted(status_df.loc[invalid,'status'].unique())))
  status_df['_key']=status_df.sample_id.map(normid)
  if status_df._key.duplicated().any(): raise ValueError('Status TSV has duplicate or conflicting sample IDs after normalization')
  lookup=dict(zip(status_df._key,status_df.status))
  statuses=[{'control':'Control','disease':'Disease','unknown':'Unknown','':'Unknown'}.get(lookup.get(key,''),'Unknown') for _,key,_,_ in samples]
  print('Status file:',status_path,'matched:',sum(key in lookup for _,key,_,_ in samples),'of',len(samples),'counts:',dict(Counter(statuses)),flush=True)
  X,valid,covused=design(meta,covs)
  if valid.sum()<a.min_samples:
   print(tissue.name,'insufficient complete cases:',int(valid.sum()),flush=True); continue
  _,_,pivot=qr(X[valid],mode='economic',pivoting=True)
  rank=np.linalg.matrix_rank(X[valid]); selected=sorted(pivot[:rank]); dropped=X.shape[1]-rank
  if dropped: print('Dropping',dropped,'redundant model columns',flush=True)
  X=X[:,selected]
  print(cohort,tissue.name,'samples',len(samples),'complete',valid.sum(),'covariates',covused,flush=True)
  js=[]; ex=[]; pooled=Counter()
  for name,key,jf,ef in samples:
   j=read_junc(jf); js.append(j); pooled.update(j); ex.append(expression(ef))
  groups=defaultdict(list)
  for (c,s,start,end),n in pooled.items():
   if n>=5: groups[(c,s)].append((start,end))
  clusters=[]
  for (c,s),intervals in groups.items():
   parent={}
   def find(x):
    parent.setdefault(x,x)
    if parent[x]!=x: parent[x]=find(parent[x])
    return parent[x]
   def union(x,y):
    x=find(x); y=find(y)
    if x!=y: parent[y]=x
   for start,stop in intervals: union(('L',start),('R',stop))
   sets=defaultdict(list)
   for start,stop in intervals: sets[find(('L',start))].append((start,stop))
   for ivs in sets.values(): clusters.append((c,s,ivs))
  print('Shared clusters:',len(clusters),'largest:',max((len(x[2]) for x in clusters),default=0),flush=True)
  geneids=sorted(gene_symbols); E=np.array([[row.get(g,np.nan) for g in geneids] for row in ex],dtype=float)
  genes=[i for i in range(len(geneids)) if np.isfinite(E[valid,i]).sum()>=a.min_samples and np.nanmedian(E[valid,i])>=a.min_tpm and np.nanstd(E[valid,i])>0]
  print('Eligible RBP genes:',len(genes),flush=True)
  dbpath=out/'candidate_associations.sqlite'
  if dbpath.exists(): dbpath.unlink()
  con=sqlite3.connect(str(dbpath)); con.execute('PRAGMA journal_mode=DELETE'); con.execute('PRAGMA synchronous=NORMAL'); con.execute('PRAGMA temp_store=FILE')
  cols=['rbp_ensembl','rbp_gene','junction_id','chrom','strand','start','end','n_samples','n_with_reads','partial_r','p_value','cluster_junctions']
  con.execute('CREATE TABLE pairs (rbp_ensembl TEXT, rbp_gene TEXT, junction_id TEXT, chrom TEXT, strand TEXT, start INTEGER, end INTEGER, n_samples INTEGER, n_with_reads INTEGER, partial_r REAL, p_value REAL, cluster_junctions INTEGER, fdr REAL)')
  tested_events=0; total_pairs=0
  pvals=open(out/'all_pvalues.float64.bin','wb')
  logged=np.log10(E+1)
  for c,s,ivs in clusters:
   keys=[(c,s,l,r) for l,r in ivs]
   if len(keys)<2: continue
   counts=np.array([[j.get(k,0) for k in keys] for j in js],dtype=float); totals=counts.sum(axis=1)
   for k,counts1 in zip(keys,counts.T):
    if k in annotated or np.count_nonzero(counts1[valid])<a.min_carriers: continue
    base=valid & (totals>=a.min_reads)
    if base.sum()<a.min_samples: continue
    patterns=defaultdict(list)
    for i in genes:
     mask=base & np.isfinite(logged[:,i]); patterns[np.packbits(mask).tobytes()].append(i)
    event_tested=False
    for group in patterns.values():
     mask=base & np.isfinite(logged[:,group[0]]); n=int(mask.sum()); xx=X[mask]
     rank=np.linalg.matrix_rank(xx); df=n-rank-1
     if n<a.min_samples or df<=1: continue
     y=counts1[mask]/totals[mask]; Q,_=np.linalg.qr(xx,mode='reduced') if rank==xx.shape[1] else (None,None)
     if Q is None:
      u,sv,_=np.linalg.svd(xx,full_matrices=False); Q=u[:,:rank]
     yr=y-Q@(Q.T@y); yy=float(yr@yr)
     if yy<1e-12: continue
     for start in range(0,len(group),a.batch_size):
      idx=group[start:start+a.batch_size]; raw=logged[np.ix_(mask,idx)]; xr=raw-Q@(Q.T@raw); ss=np.sum(xr*xr,axis=0); good=ss>1e-12
      if not np.any(good): continue
      ii=np.asarray(idx)[good]; corr=np.clip((xr[:,good].T@yr)/np.sqrt(ss[good]*yy),-1+1e-12,1-1e-12)
      pv=2*tdist.sf(np.abs(corr)*np.sqrt(df/(1-corr*corr)),df)
      jid=f'chr{c}:{s}:{k[2]}-{k[3]}'; carriers=int(np.count_nonzero(counts1[mask])); batch=[(geneids[int(i)],';'.join(sorted(gene_symbols[geneids[int(i)]])),jid,c,s,k[2],k[3],n,carriers,float(r),float(p),len(keys)) for i,r,p in zip(ii,corr,pv)]
      np.asarray(pv,dtype='<f8').tofile(pvals); candidates=[row for row in batch if row[10]<=a.fdr]; con.executemany('INSERT INTO pairs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,NULL)',candidates); total_pairs+=len(batch); event_tested=True
    if event_tested: tested_events+=1
    if tested_events and tested_events%100==0: con.commit(); print('Events:',tested_events,'pairs:',total_pairs,flush=True)
  pvals.close(); con.commit(); candidate_count=con.execute('SELECT COUNT(*) FROM pairs').fetchone()[0]; print('Calculating tissue-wide FDR:',total_pairs,'tests;',candidate_count,'candidates',flush=True)
  updates=[]; running=1.0
  for j,(rowid,pval) in enumerate(con.execute('SELECT rowid,p_value FROM pairs ORDER BY p_value DESC,rowid DESC')):
   running=min(running,float(pval)*total_pairs/(candidate_count-j)); updates.append((min(1.0,running),rowid))
   if len(updates)>=50000: con.executemany('UPDATE pairs SET fdr=? WHERE rowid=?',updates); updates=[]
  if updates: con.executemany('UPDATE pairs SET fdr=? WHERE rowid=?',updates)
  con.commit()
  sig=pd.read_sql_query('SELECT '+','.join(cols)+',fdr FROM pairs WHERE fdr<=? ORDER BY fdr,p_value',con,params=(a.fdr,))
  sig['junction_genes']=[ ';'.join(sorted({name for lo,hi,name in gene_intervals.get((str(c),strand),[]) if lo<=int(end) and hi>=int(start)})) or 'N/A' for c,strand,start,end in zip(sig.chrom,sig.strand,sig.start,sig.end)]
  sig.to_csv(out/'significant_edges.tsv',sep='\t',index=False)
  con.close()
  rbp=sig.groupby(['rbp_ensembl','rbp_gene'],as_index=False).agg(n_junctions=('junction_id','nunique'),junctions=('junction_id',lambda x:';'.join(sorted(set(x)))))
  ev=sig.groupby('junction_id',as_index=False).agg(n_rbps=('rbp_ensembl','nunique'),rbps=('rbp_gene',lambda x:';'.join(sorted(set(x)))))
  rbp.to_csv(out/'rbp_to_junctions.tsv',sep='\t',index=False); ev.to_csv(out/'junction_to_rbps.tsv',sep='\t',index=False)
  broad_edges=sig.head(a.max_map_edges).to_dict('records')
  print('Loading ENCODE peak files...',flush=True)
  peak_index=load_encode_peaks(a.encode_dir)
  encode_edges=[]; encode_total=0
  encode_targets={k[0] for k in peak_index}
  for row in sig.itertuples(index=False):
   if not any(g in encode_targets for g in row.rbp_gene.split(';')): continue
   edge=row._asdict()
   evidence=closest_peaks(peak_index,edge)
   if evidence:
    encode_total+=1
    if len(encode_edges)<a.max_map_edges:
     edge['encode_peaks']=evidence; encode_edges.append(edge)
    if encode_total%50000==0: print('ENCODE eligible associations:',encode_total,flush=True)
  print('ENCODE eligible:',encode_total,'selected:',len(encode_edges),flush=True)
  edges=broad_edges+encode_edges
  wanted={e['junction_id'] for e in edges}; event_data={} 
  for c,st,ivs in clusters:
   keys=[(c,st,l,r) for l,r in ivs]
   ids=[f'chr{c}:{st}:{l}-{r}' for l,r in ivs]
   if not wanted.intersection(ids): continue
   ct=np.array([[j.get(k,0) for k in keys] for j in js],dtype=float); total=ct.sum(axis=1)
   for n,jid in enumerate(ids):
    if jid in wanted: event_data[jid]=(ct[:,n],total)
  gi={g:i for i,g in enumerate(geneids)}
  for edge in edges:
   counts,total=event_data[edge['junction_id']]; i=gi[edge['rbp_ensembl']]
   mask=valid & (total>=a.min_reads) & np.isfinite(logged[:,i]);
   edge['points']=[[float(x),float(y),status] for x,y,status in zip(logged[mask,i],counts[mask]/total[mask],np.asarray(statuses,dtype=object)[mask])]
   if len(edge['points']) != int(edge['n_samples']): raise ValueError('Plot sample count differs from model')
  for map_kind,edges in [('ALL_RBPs',broad_edges),('ENCODE_RBPs',encode_edges)]:
   data=json.dumps(edges,allow_nan=False).replace('</','<\\/')
   html='''<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>RBP–junction associations</title><style>#panel{position:sticky;top:10px;width:480px}.edge{cursor:pointer;stroke-opacity:.5}.hit{stroke:transparent;stroke-width:14;cursor:pointer}.node{font-size:11px;cursor:pointer}.node.selected{font-weight:bold;fill:#8b3200}button,input{padding:6px;margin:5px}.control-groups{display:flex;flex-wrap:wrap;gap:28px;align-items:flex-start;margin:16px 0}.control-group{display:flex;flex-direction:column;gap:7px;min-width:225px}.control-group label{font-weight:600;color:#303040}.control-group input[type=range]{width:220px;margin:0}.control-value{text-align:center;color:#52536b;font-variant-numeric:tabular-nums}.cell-group{min-width:135px}.cell-group select{width:135px;padding:5px;border:1px solid #aaa;border-radius:4px;background:white}@media(max-width:700px){.control-groups{gap:18px}}body{margin:0;background:#eaf1f5;color:#25384a;font:15px system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif}.site-header{background:#173c55;color:white;padding:20px 32px;display:flex;align-items:center;justify-content:space-between;gap:20px}.site-header strong{font-size:22px;letter-spacing:.01em}.site-header span{display:block;color:#c3dae5;font-size:13px;margin-top:4px}.page{max-width:1800px;margin:0 auto;padding:28px 32px}.intro h1{font-size:26px;margin:0 0 7px;color:#183e57}.intro p{margin:0 0 20px;color:#506778;line-height:1.5}.surface{background:white;border:1px solid #d7e2e9;border-radius:12px;padding:18px 20px;margin:14px 0;box-shadow:0 3px 12px #183e570a}.section-heading{font-size:15px;font-weight:700;color:#183e57;margin:0 0 8px}.support{font-size:13px;color:#526a79;line-height:1.5}.upload-grid{display:flex;align-items:end;gap:16px;flex-wrap:wrap}.upload-grid label{display:flex;flex-direction:column;gap:6px;font-size:13px;font-weight:600}.upload-grid input{max-width:310px;font-size:13px}.upload-note{padding:9px 11px;background:#eef5fa;border-radius:6px;color:#344f60;font-size:13px;margin-top:12px}.toolbar{display:flex;align-items:center;gap:10px;flex-wrap:wrap}.toolbar input{width:min(380px,75vw);padding:10px 12px;border:1px solid #afc4d0;border-radius:7px}.toolbar button{padding:10px 18px;background:#245a78;border:0;color:white;border-radius:7px;font-weight:600;cursor:pointer}#count{color:#526a79;font-size:13px;margin-top:7px}main{display:flex;gap:18px;align-items:flex-start}#map-wrap{overflow:auto;flex:1;min-width:0;background:white;border:1px solid #d7e2e9;border-radius:12px;padding:15px}#map{border:0}#panel{background:white;border:1px solid #d7e2e9;border-radius:12px;padding:18px;box-sizing:border-box;box-shadow:0 3px 12px #183e570a}#panel h3{margin:0 0 14px;color:#183e57}#info{line-height:1.5;font-size:13px;overflow-wrap:anywhere}#scatter{max-width:100%;height:auto;border:1px solid #e1e9ee;border-radius:6px}#pointinfo{font-size:13px;line-height:1.5;margin-top:10px}#panel p{font-size:13px;line-height:1.5;color:#536b7a}.legend b{font-size:17px}.control-group label{color:#244b61}#distance,#enrichment{accent-color:#2b6d8d}.footer{color:#6a8190;font-size:12px;margin:20px 0}@media(max-width:1000px){main{flex-direction:column}#panel{position:static;width:100%}.page{padding:18px}.site-header{padding:16px 18px}}.legend{display:flex;align-items:center;gap:24px;flex-wrap:wrap}.legend span{display:inline-flex;align-items:center;gap:7px;line-height:1.25}.legend b{display:inline-flex;align-items:center;line-height:1;font-size:17px}.brandline{display:flex;align-items:center;gap:12px}.junc-icon{width:49px;height:49px;flex:none}.institution-bar{display:flex;align-items:center;gap:28px;background:white;border-bottom:1px solid #d5e1e9;padding:12px 32px;flex-wrap:wrap}.dong-logo{width:185px;height:55px}.yale-logo{width:255px;height:50px}@media(max-width:650px){.institution-bar{padding:10px 18px;gap:16px}.dong-logo{width:150px;height:46px}.yale-logo{width:210px;height:45px}}.site-header .institution-bar{margin-left:auto;background:transparent;border:0;padding:0}.site-header .yale-logo{width:250px;height:50px}@media(max-width:900px){.site-header{flex-wrap:wrap}.site-header .institution-bar{margin-left:0}.brandline span{line-height:1.35}}#association-title{font-weight:700;margin:10px 0 4px;overflow-wrap:anywhere}.site-header .dong-logo{filter:none;background:#fff;border-radius:3px;padding:4px;box-sizing:content-box}.site-header .yale-logo{filter:brightness(0) invert(1)}.junc-icon{width:64px;height:64px}.site-header .dong-logo{width:155px;height:45px;object-fit:contain;object-position:center;clip-path:inset(1% 0%);padding:0;box-sizing:border-box}.site-header .institution-bar img{display:block;align-self:center}.detail-grid{display:grid;grid-template-columns:max-content minmax(0,1fr);gap:7px 12px;margin:8px 0;font-size:13px}.detail-grid dt{font-weight:650;color:#3e5a6d}.detail-grid dd{margin:0;overflow-wrap:anywhere}.detail-section{margin-top:12px;padding-top:10px;border-top:1px solid #e1e9ee}.detail-section h4{margin:0;color:#284b61;font-size:13px}#panel{width:560px;flex:0 0 560px}#scatter{width:100%}.toolbar select,.cell-group select{width:225px;height:36px;padding:5px;border:1px solid #aaa;border-radius:4px;background:white}@media(max-width:1000px){#panel{width:100%;flex:auto}}#info{line-height:1.25}#info .detail-grid{gap:3px 10px;margin:4px 0}#info .detail-section{margin-top:7px;padding-top:6px}.upload-grid select{height:36px;padding:5px 9px;border:1px solid #afc4d0;border-radius:7px;background:white}</style><header class="site-header"><div class="brandline"><svg class="junc-icon" viewBox="0 0 72 64" aria-label="Schematic RNA-binding protein and splice junctions" role="img"><path transform="translate(0 5)" d="M5 23 C3 18 6 14 11 14 C12 8 19 8 22 11 C26 7 32 11 32 16 C38 18 37 25 32 27 C29 31 24 30 21 28 C16 31 12 28 11 26 C8 27 5 26 5 23 Z" fill="#f2a770"/><path d="M4 42 H19 M29 42 H42 M52 42 H68" fill="none" stroke="#ecf7fb" stroke-width="5" stroke-linecap="round"/><path d="M19 46 Q24 61 29 46 M42 46 Q47 61 52 46" fill="none" stroke="#65c998" stroke-width="3" stroke-linecap="round"/><path d="M13 34 L13 42" stroke="#f2a770" stroke-width="2"/></svg><div><strong>juncBinder</strong><span>RNA-binding proteins &amp; their associations with unannotated splice junctions</span></div></div><div class="institution-bar"><img class="dong-logo" src="data:image/png;base64,LOGO_DONG_TOKEN" alt="Dong Lab — Where Data Meet Biology"><img class="yale-logo" src="data:image/png;base64,LOGO_YALE_TOKEN" alt="Yale School of Medicine Department of Neurology"></div></header><div class="page"><section class="intro"><h1>Explore RBP–junction associations</h1><p>Browse significant associations and explore supporting ENCODE binding peaks. Select an RBP or junction to focus the map; select a connection to inspect sample-level usage.</p></section><section class="surface"><div class="section-heading">Your data</div><p class="support">Choose a sample-status sheet and data file. This preview checks local file selection only; it does not yet process uploaded data or add it to the map.</p><div class="upload-grid"><label>Sample-status sheet<input type="file" id="upload-status" accept=".tsv,.txt,.csv"></label><label>Association or sample data<input type="file" id="upload-data" accept=".tsv,.txt,.csv,.json,.gz"></label><label>Reference GTF<select id="reference-gtf"><option value="gencode-v49">hg38 (GENCODE v49)</option></select></label></div><div id="upload-note" class="upload-note">No files selected. Files remain in your browser in this preview.</div></section><section class="surface" id="encode-section"><div class="section-heading">ENCODE evidence filters</div><div id="encode-controls" style="display:none"><div class="control-groups"><div class="control-group"><label for="distance">ENCODE binding-site distance cutoff</label><input type="range" id="distance" min="0" max="20" value="0" step="1"><div class="control-value"><span id="distance-value">1</span> kb</div></div><div class="control-group"><label for="enrichment">Minimum eCLIP peak enrichment (narrowPeak column 7)</label><input type="range" id="enrichment" min="0" max="10" value="0" step="0.5"><div class="control-value"><span id="enrichment-value">0</span></div></div><div class="control-group cell-group"><label for="cell">ENCODE cell type</label><select id="cell"><option value="all">All</option><option>K562</option><option>HepG2</option><option>adrenal gland</option></select></div></div></div></section><section class="surface"><div class="section-heading">Find a connection</div><div class="toolbar"><input id="q" placeholder="Search RBP, gene or junction"><button id="reset">Show all</button><label>Sort nodes <select id="sort"><option value="alpha">Alphabetically</option><option value="r">Strongest |adjusted r|</option><option value="p">Smallest adjusted p-value</option></select></label><label>Direction <select id="direction"><option value="all">All</option><option value="positive">Positive</option><option value="negative">Negative</option></select></label></div><div id="count"></div><div class="legend"><span><b style="color:#d45d57">━</b> Positive association</span><span><b style="color:#447bb5">━</b> Negative association</span><span><i>Thicker lines indicate stronger |adjusted r|</i></span></div></section><main><div id="map-wrap"><svg id="map"></svg></div><aside id="panel"><h3>Association details</h3><div id="info">Select a line.</div><div id="association-title"></div><div id="sample-count" style="font-weight:bold;margin:8px 0"></div><svg id="scatter" width="470" height="390" viewBox="0 0 410 340"></svg><div id="pointinfo">Click a point to see status and the number of samples at those exact values.</div><p id="status-legend">● <span style="color:#286fa7">Control</span> &nbsp; ● <span style="color:#c21f78">Disease</span> &nbsp; ● <span style="color:#888">Unknown</span> &nbsp; <span style="color:#7b3fc6">●</span> Multiple statuses at the same point.</p><div><label for="yscale">Y-axis scale: </label><select id="yscale"><option value="full">0–100%</option><option value="auto">Autoscale</option></select> &nbsp; <label for="disease-color">Disease coloring: </label><select id="disease-color"><option value="on">On</option><option value="off">Off</option></select></div><p>The gold line is the ordinary, unadjusted linear fit to the displayed points. Adjusted r and p come from the original covariate-adjusted model; they need not match the gold line.</p></aside></main><div class="footer">Associations support exploration; they do not establish direct regulation. Data sources: <a href="https://doi.org/10.1093/nar/gkaa1040">RBP2GO</a> · <a href="https://www.gencodegenes.org/human/release_49.html">GENCODE v49</a> · <a href="https://www.nature.com/articles/s41588-017-0004-9">LeafCutter</a><span class="encode-citation"> · <a href="https://www.nature.com/articles/s41586-020-2077-3">ENCODE eCLIP</a></span>.</div></div><script>const E=DATA;const MAP_KIND='MAP_KIND_TOKEN',TOTAL=TOTAL_TOKEN;const N='http://www.w3.org/2000/svg',svg=document.querySelector('#map'),scatter=document.querySelector('#scatter');let selected=null,query='',selectedEdge=null; const kb=()=>Number(document.querySelector('#distance').value)===0?1:Number(document.querySelector('#distance').value)*50; const isEncode=MAP_KIND==='ENCODE_RBPs';document.querySelector('#encode-section').style.display=isEncode?'block':'none';document.querySelector('.encode-citation').style.display=isEncode?'':'none';document.querySelector('#encode-controls').style.display=isEncode?'block':'none';const abs=E.map(e=>Math.abs(e.partial_r)),min=Math.min(...abs),max=Math.max(...abs);function width(r){return max>min?1.5+5*(Math.abs(r)-min)/(max-min):3}function el(p,n,a){let z=document.createElementNS(N,n);for(let k in a)z.setAttribute(k,a[k]);p.appendChild(z);return z}function txt(p,x,y,t,attr={}){let z=el(p,'text',{x,y,...attr});z.textContent=t;return z}function detail(e){selectedEdge=e;document.querySelector('#pointinfo').textContent='Click a point to see status and the number of samples at those exact values.';document.querySelector('#association-title').textContent=e.rbp_gene+' — '+e.junction_genes+' | '+e.junction_id;let info=document.querySelector('#info');info.replaceChildren();function row(dl,label,value){let dt=document.createElement('dt'),dd=document.createElement('dd');dt.textContent=label;dd.textContent=value;dl.append(dt,dd)}let stats=document.createElement('dl');stats.className='detail-grid';row(stats,'Adjusted r',e.partial_r.toPrecision(3));row(stats,'Adjusted p',e.p_value.toExponential(2));row(stats,'FDR',e.fdr.toExponential(2));info.appendChild(stats);document.querySelector('#sample-count').textContent='n = '+e.n_samples;if(e.encode_peaks){let allowed=e.encode_peaks.filter(v=>(document.querySelector('#cell').value==='all'||v.cell_type===document.querySelector('#cell').value)&&v.distance_bp<=kb()*1000&&v.score>=Number(document.querySelector('#enrichment').value)).sort((a,b)=>a.distance_bp-b.distance_bp);if(allowed.length){let v=allowed[0],section=document.createElement('div'),title=document.createElement('h4'),dl=document.createElement('dl');section.className='detail-section';title.textContent='ENCODE binding evidence';dl.className='detail-grid';row(dl,'RBP',v.rbp);row(dl,'Cell type',v.cell_type);row(dl,'Replicate',v.replicate);row(dl,'Distance',(v.distance_bp/1000).toFixed(3)+' kb');row(dl,'Peak score',v.score.toFixed(3));row(dl,'File / experiment',v.file+' / '+v.experiment);section.append(title,dl);info.appendChild(section)}}scatter.replaceChildren();let p=e.points.filter(v=>Number.isFinite(v[0])&&Number.isFinite(v[1]));if(!p.length)return;let lo=Math.min(...p.map(v=>v[0])),hi=Math.max(...p.map(v=>v[0]));if(hi===lo){lo-=.5;hi+=.5}let ymin=0,ymax=1;if(document.querySelector('#yscale').value==='auto'){let ys=p.map(v=>v[1]);let mn=Math.min(...ys),mx=Math.max(...ys);let pad=Math.max((mx-mn)*.08,.005);ymin=Math.max(0,mn-pad);ymax=Math.min(1,mx+pad);if(ymax<=ymin){ymin=Math.max(0,mn-.01);ymax=Math.min(1,mx+.01)}}let X=x=>65+310*(x-lo)/(hi-lo),Y=y=>270-240*(y-ymin)/(ymax-ymin);el(scatter,'line',{x1:65,y1:270,x2:375,y2:270,stroke:'black'});el(scatter,'line',{x1:65,y1:30,x2:65,y2:270,stroke:'black'});for(let i=0;i<=5;i++){let y=270-48*i;el(scatter,'line',{x1:60,y1:y,x2:65,y2:y,stroke:'black'});txt(scatter,51,y+4,((ymin+(ymax-ymin)*i/5)*100).toFixed((ymax-ymin)<.1?1:0)+'%',{'text-anchor':'end','font-size':11})}for(let i=0;i<=4;i++){let x=65+310*i/4;txt(scatter,x,288,(lo+(hi-lo)*i/4).toFixed(1),{'text-anchor':'middle','font-size':10})}let mx=p.reduce((a,v)=>a+v[0],0)/p.length,my=p.reduce((a,v)=>a+v[1],0)/p.length,ss=p.reduce((a,v)=>a+(v[0]-mx)**2,0),sy=p.reduce((a,v)=>a+(v[1]-my)**2,0),cross=p.reduce((a,v)=>a+(v[0]-mx)*(v[1]-my),0);if(ss>0){let slope=cross/ss;let y1=my+slope*(lo-mx),y2=my+slope*(hi-mx);let t0=0,t1=1,dy=y2-y1;if(dy!==0){let a=(ymin-y1)/dy,b=(ymax-y1)/dy;t0=Math.max(0,Math.min(a,b));t1=Math.min(1,Math.max(a,b))}else if(y1<ymin||y1>ymax)t1=-1;if(t0<=t1)el(scatter,'line',{x1:X(lo+(hi-lo)*t0),y1:Y(y1+dy*t0),x2:X(lo+(hi-lo)*t1),y2:Y(y1+dy*t1),stroke:'#e88416','stroke-width':2});}let overlap=new Map();p.forEach(([x,y,status])=>{let key=JSON.stringify([x,y]);let item=overlap.get(key)||{x,y,n:0,counts:{Control:0,Disease:0,Unknown:0}};item.n++;item.counts[['Control','Disease','Unknown'].includes(status)?status:'Unknown']++;overlap.set(key,item)});for(let v of overlap.values()){let r=Math.min(9,3+Math.log2(v.n)),cx=X(v.x),cy=Y(v.y),colors={Control:'#286fa7',Disease:'#c21f78',Unknown:'#888888'},groups=['Control','Disease','Unknown'].filter(k=>v.counts[k]);let show=()=>{document.querySelector('#pointinfo').textContent='Status: '+groups.map(k=>k+' ('+v.counts[k]+')').join(', ')+'; '+v.n+' sample(s) at this exact point; log₁₀(TPM + 1) = '+v.x.toPrecision(4)+'; junction usage = '+(100*v.y).toPrecision(4)+'%'};let dot=el(scatter,'circle',{cx,cy,r,fill:document.querySelector('#disease-color').value==='off'?'#888888':groups.length>1?'#7b3fc6':colors[groups[0]],opacity:.85,style:'cursor:pointer'});dot.onclick=show;let title=el(dot,'title',{});title.textContent=groups.map(k=>k+': '+v.counts[k]).join(', ')};txt(scatter,220,320,'RBP expression: log₁₀(TPM + 1)',{'text-anchor':'middle','font-size':12});txt(scatter,15,150,'Junction usage (%)',{transform:'rotate(-90 15 150)','text-anchor':'middle','font-size':12});txt(scatter,70,45,'Adjusted p = '+e.p_value.toExponential(2),{'font-size':11});txt(scatter,70,60,'Pearson r = '+(ss&&sy?(cross/Math.sqrt(ss*sy)).toFixed(3):'N/A'),{'font-size':11})}function render(){svg.replaceChildren();let q=query.trim().toLowerCase(),cell=document.querySelector('#cell').value,dir=document.querySelector('#direction').value,kind=document.querySelector('#sort').value;let noSearch=E.filter(e=>(!isEncode||e.encode_peaks.some(v=>(cell==='all'||v.cell_type===cell)&&v.distance_bp<=kb()*1000&&v.score>=Number(document.querySelector('#enrichment').value))));let subset=noSearch.filter(e=>(dir==='all'||(dir==='positive'?e.partial_r>0:e.partial_r<0))&&(!selected||(selected.side==='rbp'?e.rbp_gene===selected.value:e.junction_id===selected.value))&&(!q||(e.rbp_gene+' '+e.junction_id+' '+e.junction_genes).toLowerCase().includes(q)));let L=[...new Set(subset.map(e=>e.rbp_gene))],R=[...new Set(subset.map(e=>e.junction_id))];function stats(field){let m=new Map();for(const e of subset){let key=e[field],v=m.get(key)||{r:0,p:Infinity};v.r=Math.max(v.r,Math.abs(e.partial_r));v.p=Math.min(v.p,e.p_value);m.set(key,v)}return m}function order(arr,field){let m=stats(field);arr.sort((a,b)=>kind==='r'?(m.get(b).r-m.get(a).r||a.localeCompare(b)):kind==='p'?(m.get(a).p-m.get(b).p||a.localeCompare(b)):a.localeCompare(b))}order(L,'rbp_gene');order(R,'junction_id');svg.setAttribute('width',1120);svg.setAttribute('height',Math.max(400,24*Math.max(L.length,R.length)+90));document.querySelector('#count').textContent=subset.length+' shown of '+E.length+' embedded connections · '+(TOTAL===null?'total qualifying associations unavailable':TOTAL.toLocaleString()+' total qualifying associations before interactive filters'+(TOTAL>E.length?' (only top '+E.length+' embedded)':''));txt(svg,10,22,'RBP',{'font-size':13,'font-weight':'bold',fill:'#244b61'});txt(svg,620,22,'Unannotated junction',{'font-size':13,'font-weight':'bold',fill:'#244b61'});if(!subset.length){let msg;if(q&&!E.some(e=>(e.rbp_gene+' '+e.junction_id+' '+e.junction_genes).toLowerCase().includes(q)))msg='No connections found matching “'+query+'”';else if(isEncode && cell!=='all'&&!E.some(e=>e.encode_peaks.some(v=>v.cell_type===cell)))msg='No ENCODE peak data for the selected cell type in this preview';else if(isEncode && !noSearch.length)msg='No connections meet the selected ENCODE cell type, distance and enrichment filters';else msg='No connections match the current selection and filters';txt(svg,35,80,msg,{'font-size':16,fill:'#415d70'});return}for(const e of subset){let a={x1:220,y1:55+24*L.indexOf(e.rbp_gene),x2:610,y2:55+24*R.indexOf(e.junction_id)};if(selectedEdge===e)el(svg,'line',{...a,stroke:'#e7aa25','stroke-width':width(e.partial_r)+2,'stroke-opacity':1});el(svg,'line',{...a,class:'edge',stroke:e.partial_r>0?'#d45d57':'#447bb5','stroke-width':width(e.partial_r)});let hit=el(svg,'line',{...a,class:'hit'});hit.onclick=()=>{detail(e);render()}}L.forEach((v,i)=>{let t=txt(svg,10,59+24*i,v,{class:'node'+(selected?.value===v?' selected':'')});t.onclick=()=>{selected=selected?.side==='rbp'&&selected.value===v?null:{side:'rbp',value:v};render()}});R.forEach((v,i)=>{let e=subset.find(x=>x.junction_id===v),t=txt(svg,620,59+24*i,e.junction_genes+' | '+v,{class:'node'+(selected?.value===v?' selected':'')});t.onclick=()=>{selected=selected?.side==='junction'&&selected.value===v?null:{side:'junction',value:v};render()}})}for(const id of ['upload-status','upload-data'])document.querySelector('#'+id).addEventListener('change',()=>{const a=document.querySelector('#upload-status').files[0],b=document.querySelector('#upload-data').files[0];document.querySelector('#upload-note').textContent=(a?'Sample-status: '+a.name:'No sample-status sheet')+' · '+(b?'Data: '+b.name:'No data file')+'. Preview only: files have not been processed or uploaded.'});document.querySelector('#yscale').onchange=()=>{if(selectedEdge)detail(selectedEdge)};document.querySelector('#disease-color').onchange=()=>{document.querySelector('#status-legend').style.display=document.querySelector('#disease-color').value==='off'?'none':'';if(selectedEdge)detail(selectedEdge)};document.querySelector('#distance').oninput=()=>{document.querySelector('#distance-value').textContent=kb();render()};document.querySelector('#enrichment').oninput=()=>{document.querySelector('#enrichment-value').textContent=document.querySelector('#enrichment').value;render()};document.querySelector('#cell').onchange=render;document.querySelector('#reset').onclick=()=>{selected=null;selectedEdge=null;query='';document.querySelector('#q').value='';document.querySelector('#direction').value='all';render()};document.querySelector('#sort').onchange=render;document.querySelector('#direction').onchange=render;document.querySelector('#q').oninput=e=>{query=e.target.value;render()};render();</script>'''.replace('DATA',data).replace('MAP_KIND_TOKEN',map_kind).replace('TOTAL_TOKEN',str(encode_total if map_kind=='ENCODE_RBPs' else len(sig)))
   for logo_name in ('dong','yale'):
    logo_path=a.logo_dir/f'juncBinder_{logo_name}_logo.png'
    if not logo_path.is_file(): raise FileNotFoundError(f'Logo missing: {logo_path}')
    html=html.replace('LOGO_'+logo_name.upper()+'_TOKEN',base64.b64encode(logo_path.read_bytes()).decode('ascii'))
   (out/f'{tissue_name}_{map_kind}_matching_map.html').write_text(html)
  (out/'analysis_summary.json').write_text(json.dumps(dict(cohort=cohort,tissue=tissue.name,samples=len(samples),complete_cases=int(valid.sum()),covariates=covused,tested_events=tested_events,tested_pairs=total_pairs,significant_pairs=len(sig),fdr_threshold=a.fdr,shared_cluster='junctions connected by shared splice site; pooled junction reads >= 5',coordinate_convention='junc end + 1; compare exon-end to next exon-start',map_edges=min(len(sig),a.max_map_edges)),indent=2))
  print(cohort,tissue.name,'tested pairs',total_pairs,'significant',len(sig),flush=True)
  marker.write_text(json.dumps({'settings':fingerprint,'tested_pairs':total_pairs,'significant_pairs':len(sig)}))
for cohort in (['target','answer'] if a.cohort=='both' else [a.cohort]): run(cohort)
print('Outputs:',a.outdir,flush=True)
PY
