#!/bin/bash
#SBATCH --job-name=tdp43_cryptic_splicing
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/tdp43_cryptic_splicing_events.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/tdp43_cryptic_splicing_events.err

set -euo pipefail
module purge

module load R

unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
module load deepTools
export TARGET_ROOT="${TARGET_ROOT:-$HOME/donglab/data/target_ALS}"
export ANSWER_ROOT="${ANSWER_ROOT:-$HOME/donglab/data/answer_ALS}"
export OUTDIR="${OUTDIR:-$TARGET_ROOT/QTL/tdp43_cryptic_splicing_events}"
export GTF="${GTF:-$HOME/donglab/references/genome/Homo_sapiens/UCSC/hg38/Annotation/gencode/gencode.v49.annotation.gtf}"
export TDP_PATHOLOGY="${TDP_PATHOLOGY:-$TARGET_ROOT/collections.postmortem_tissue_core.semiquantitative_tdp43_data.csv}"
export TARGET_METADATA="${TARGET_METADATA:-$TARGET_ROOT/targetALS_rnaseq_metadata.csv}"
export MIN_CIRC_READS="${MIN_CIRC_READS:-2}"
export MIN_JUNCTION_READS="${MIN_JUNCTION_READS:-5}"
python - <<'PYTHON'
import csv, os, re, math, statistics, gzip, bisect
from pathlib import Path
from collections import Counter, defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

out=Path(os.environ['OUTDIR']); out.mkdir(parents=True,exist_ok=True)
mincirc=int(os.environ['MIN_CIRC_READS']); minj=int(os.environ['MIN_JUNCTION_READS'])
pattern=re.compile(r'(chr[^:\s]+):(\d+)-(\d+):([+-])')
def normalize_id(value):
  value=str(value or '').strip()
  chrom=r'(?:chr)?([0-9]+|X|Y|M|MT)'
  patterns=[(rf'^{chrom}:(\d+)[-:](\d+):([+-])$',False), (rf'^{chrom}:([+-]):(\d+)-(\d+)$',True), (rf'^{chrom}:(\d+)[-:](\d+)$',False)]
  for pat,first in patterns:
    m=re.fullmatch(pat,value,re.I)
    if m:
      parts=m.groups(); c=parts[0].upper(); c='M' if c=='MT' else c
      if first: strand,start,end=parts[1:]
      else: start,end=parts[1:3]; strand=parts[3] if len(parts)>3 else ''
      if int(start)>=int(end): return None
      return f'chr{c}:{int(start)}-{int(end)}'+(':'+strand if strand else '')
  return None

roots=[('target_ALS',Path(os.environ['TARGET_ROOT'])),('answer_ALS',Path(os.environ['ANSWER_ROOT']))]
events={'unc13a_128':('chr19',17642541,17642844,'-'),'unc13a_178':('chr19',17642591,17642844,'-'),'unc13a_skip':('chr19',17641556,17642844,'-'),'stmn2_cryptic':('chr8',79611214,79616821,'+'),'stmn2_canonical':('chr8',79611214,79636801,'+'),'synj2_cryptic':('chr6',158017290,158019983,'+'),'synj2_canonical':('chr6',158017290,158028755,'+'),'phf2_cryptic':('chr9',93660560,93661347,'+'),'phf2_canonical':('chr9',93660560,93662906,'+')}
def write(name,rows,fields):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
remap={}
for x in ['Motor Cortex Lateral','Motor Cortex Medial','Lateral Motor Cortex','Medial Motor Cortex','Primary Motor Cortex L','Primary Motor Cortex M','Cortex_Motor_Unspecified','Cortex_Motor_BA4','BA4 Motor Cortex','Lateral_motor_cortex','Motor_Cortex_Lateral','Motor_Cortex_Medial','Lateral_Motor_Cortex','Medial_Motor_Cortex','Primary_Motor_Cortex_L','Primary_Motor_Cortex_M','Motor_Cortex']: remap[x]='Motor_Cortex'
for x in ['Spinal_Cord_Cervical','Cervical Spinal Cord','Cervical_spinal_cord','Spinal_cord_Cervical','Cervical_Spinal_Cord']: remap[x]='Cervical_Spinal_Cord'
for x in ['Lumbar Spinal Cord','Spinal_Cord_Lumbosacral','Lumbosacral_Spinal_Cord','Lumbar_spinal_cord','Lumbar_Spinal_Cord']: remap[x]='Lumbar_Spinal_Cord'
remap.update({'Frontal Cortex':'Frontal_Cortex','Frontal_Cortex':'Frontal_Cortex','Cerebellum':'Cerebellum'})
# Match directory names regardless of capitalization, spaces, or underscores.
remap.update({
  'Spinal_Cord_Lumbar':'Lumbar_Spinal_Cord',
  'Thoracic_Spinal_Cord':'Thoracic_Spinal_Cord',
  'Spinal_Cord_Thoracic':'Thoracic_Spinal_Cord',
  'Cortex_Occipital':'Cortex_Occipital',
  'Occipital_Cortex':'Cortex_Occipital',
  'Cortex_Temporal':'Cortex_Temporal',
  'Temporal_Cortex':'Cortex_Temporal',
  'Cortex_Sensory':'Cortex_Sensory',
  'Sensory_Cortex':'Cortex_Sensory',
  'Cortex_Unspecified':'Cortex_Unspecified',
})
def tissue_directory_key(value):
  return re.sub(r'[^a-z0-9]+', ' ', str(value).lower()).strip()
normalized_remap = {}
for alias, canonical in remap.items():
  key = tissue_directory_key(alias)
  if key in normalized_remap and normalized_remap[key] != canonical:
    raise SystemExit(f'Conflicting tissue aliases for {alias}')
  normalized_remap[key] = canonical

issues=[]; rows=[]; stats=[]
for dataset,root in roots:
  for processed in sorted(root.glob('*/RNAseq/Processed')):
    original_tissue=processed.parents[1].name
    if dataset=='answer_ALS':
      if original_tissue!='iPSC_Motor_Neuron': continue
      tissue=original_tissue
    else:
      tissue=normalized_remap.get(tissue_directory_key(original_tissue))
      if tissue is None: continue
    for sd in sorted(x for x in processed.iterdir() if x.is_dir()):
      row={'dataset':dataset,'tissue':tissue,'original_tissue':original_tissue,'sample':sd.name}; junctions=list((sd/'leafcutter'/'juncs').glob('*.junc')); counts=Counter(); jstatus='ok'
      if len(junctions)!=1: jstatus='missing' if not junctions else 'multiple_files'
      else:
        try:
          with junctions[0].open() as f:
            for line in f:
              a=line.split()
              if len(a)<6: continue
              chrom='chr'+re.sub(r'^chr','',a[0],flags=re.I)
              if chrom not in ('chr6','chr8','chr9','chr19'): continue
              try: key=(chrom,int(a[1]),int(a[2]),a[5]); n=int(a[4])
              except ValueError: continue
              for name,coord in events.items():
                if key==coord: counts[name]+=n
        except OSError as e: jstatus='read_error';issues.append([str(junctions[0]),str(e)])
      row['junction_status']=jstatus
      for name in events: row[name+'_reads']=counts[name] if jstatus=='ok' else ''
      if jstatus=='ok':
        for gene,crypt,canonical in [('unc13a',counts['unc13a_128']+counts['unc13a_178'],counts['unc13a_skip']),('stmn2',counts['stmn2_cryptic'],counts['stmn2_canonical']),('synj2',counts['synj2_cryptic'],counts['synj2_canonical']),('phf2',counts['phf2_cryptic'],counts['phf2_canonical'])]:
          depth=crypt+canonical;row[gene+'_junction_depth']=depth;row[gene+'_cryptic_fraction']=crypt/depth if depth>=minj and depth>0 else ''
      rows.append(row)
fields=['dataset','tissue','original_tissue','sample','junction_status']+[k+'_reads' for k in events]+[item for gene in ['unc13a','stmn2','synj2','phf2'] for item in (gene+'_junction_depth',gene+'_cryptic_fraction')]
write('sample_cryptic_splicing.tsv',rows,fields)
for dataset,tissue in sorted({(r['dataset'],r['tissue']) for r in rows}):
  tissue_rows=[r for r in rows if r['dataset']==dataset and r['tissue']==tissue]
  # Three views: cryptic splicing, sample-median span, sample-median exon count.
  fig,axes=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
  for ax,gene in zip(axes.flat,['unc13a','stmn2','synj2','phf2']):
    fractions=[float(r[gene+'_cryptic_fraction']) for r in tissue_rows if r.get(gene+'_cryptic_fraction','')!='']
    if fractions:
      # Zero is a discrete category; positive fractions use explicit unequal-width bins.
      bins=[0,0.1,0.5,1,5,10,25,50,75,100]
      labels=['0','>0–0.1','>0.1–0.5','>0.5–1','>1–5','>5–10','>10–25','>25–50','>50–75','>75–100']
      counts=[sum(v==0 for v in fractions)]
      percentages=[v*100 for v in fractions if v>0]
      counts.extend(sum(lo < v <= hi for v in percentages) for lo,hi in zip(bins[:-1],bins[1:]))
      ax.bar(range(len(labels)),counts,color=['#c44e52']+['#426d89']*(len(labels)-1),edgecolor='white')
      ax.set_xticks(range(len(labels)));ax.set_xticklabels(labels,rotation=45,ha='right',fontsize=8)
      ax.set_xlabel('Cryptic junction fraction (%)');ax.set_ylabel('Samples'); ax.set_title(gene.upper()+f' | n={len(fractions)}')
    else:
      ax.axis('off');ax.text(.5,.5,'No samples with sufficient junction coverage',ha='center',va='center',wrap=True,transform=ax.transAxes);ax.set_title(gene.upper()+' | n=0')
  fig.suptitle(dataset+' | '+tissue+' — cryptic splicing');fig.savefig(out/f'{dataset}_{tissue}_splicing_histogram.png',dpi=170);plt.close(fig)
# Link RNA samples to TDP-43 pathology using the RNA metadata subject ID and the same tissue region. An exact pathology sample ID is preferred. Subject + region matches may represent different specimens and are labelled accordingly.
def canonical_pathology_tissue(value):
  text=re.sub(r'[^a-z0-9]+',' ',str(value).lower()).strip()
  if 'cerebell' in text: return 'Cerebellum'
  if 'frontal' in text: return 'Frontal_Cortex'
  if 'motor' in text and ('cortex' in text or 'ba4' in text): return 'Motor_Cortex'
  if ('spinal' in text or 'cord' in text) and 'cervical' in text: return 'Cervical_Spinal_Cord'
  if ('spinal' in text or 'cord' in text) and ('lumbar' in text or 'lumbosacral' in text): return 'Lumbar_Spinal_Cord'
  return ''
def normid(value): return str(value or '').strip().upper()
def normsample(value): return normid(value).replace('_','-')
def read_csv_checked(path):
  with path.open(newline='',encoding='utf-8-sig') as f:
    reader=csv.DictReader(f)
    return list(reader),reader.fieldnames or []
pathology_path=Path(os.environ['TDP_PATHOLOGY']); metadata_path=Path(os.environ['TARGET_METADATA'])
path_index=defaultdict(list); meta_index=defaultdict(set)
if not pathology_path.is_file(): issues.append([str(pathology_path),'TDP-43 pathology CSV missing'])
else:
  pathology,columns=read_csv_checked(pathology_path)
  required={'Subject ID','Sample ID','Tissue Source','P Tdp 43 Inclusions Neuronal','P Tdp 43 Inclusions Glial'}
  if not required.issubset(columns): issues.append([str(pathology_path),'missing pathology columns: '+', '.join(sorted(required-set(columns)))])
  else:
    for record in pathology:
      subject=normid(record['Subject ID']); tissue=canonical_pathology_tissue(record['Tissue Source'])
      if subject and tissue: path_index[(subject,tissue)].append(record)
if not metadata_path.is_file(): issues.append([str(metadata_path),'Target ALS RNA metadata missing; pathology matching unavailable'])
else:
  meta,columns=read_csv_checked(metadata_path)
  lower={k.strip().lower():k for k in columns}
  samplecol=lower.get('externalsampleid'); subjectcol=lower.get('externalsubjectid')
  if not samplecol or not subjectcol: issues.append([str(metadata_path),'missing externalsampleid or externalsubjectid; available columns: '+', '.join(columns)])
  else:
    for record in meta:
      sample=normid(record.get(samplecol)); subject=normid(record.get(subjectcol))
      if sample and subject: meta_index[normsample(sample)].add((sample,subject))
missing_labels={'','N/D','NA','N/A','NOT AVAILABLE','UNKNOWN','NOT DONE'}
def score(value):
  value=str(value or '').strip()
  if value.upper() in missing_labels: return ''
  allowed={'absent':'Absent','sparse':'Sparse','moderate':'Moderate','frequent':'Frequent'}
  if value.lower() not in allowed:
    issues.append([str(pathology_path),'Unrecognized inclusion score: '+value]); return ''
  return allowed[value.lower()]
linked=[]
for row in rows:
  if row['dataset']!='target_ALS': continue
  sample=normid(row['sample']); entries=meta_index.get(normsample(sample),set()); status=''; record=None
  subjects={subject for metadata_sample,subject in entries}; metadata_ids={metadata_sample for metadata_sample,subject in entries}
  if not entries: status='rna_sample_not_in_metadata'
  elif len(subjects)>1: status='ambiguous_rna_subject'
  elif len(metadata_ids)>1: status='ambiguous_normalized_rna_sample'
  else:
    subject=next(iter(subjects)); candidates=path_index.get((subject,row['tissue']),[])
    exact=[r for r in candidates if normsample(r['Sample ID'])==normsample(sample)]
    if len(exact)==1: record=exact[0];status='exact_sample'
    elif len(exact)>1: status='ambiguous_exact_sample'
    elif len(candidates)==1: record=candidates[0];status='subject_tissue_different_specimen'
    elif len(candidates)>1: status='ambiguous_subject_tissue'
    else: status='no_pathology_for_subject_tissue'
  result=dict(row);result.update(metadata_sample_id=next(iter(metadata_ids)) if len(metadata_ids)==1 else '',subject_id=next(iter(subjects)) if len(subjects)==1 else '',pathology_match=status,pathology_sample_id='',pathology_tissue_source='',tdp43_neuronal='',tdp43_glial='')
  if record:
    result.update(pathology_sample_id=record['Sample ID'],pathology_tissue_source=record['Tissue Source'],tdp43_neuronal=score(record['P Tdp 43 Inclusions Neuronal']),tdp43_glial=score(record['P Tdp 43 Inclusions Glial']))
  linked.append(result)
linkfields=['dataset','tissue','original_tissue','sample','metadata_sample_id','subject_id','pathology_match','pathology_sample_id','pathology_tissue_source','tdp43_neuronal','tdp43_glial']+[x for x in fields if x not in ('dataset','tissue','original_tissue','sample')]
write('tdp43_pathology_sample_matches.tsv',linked,linkfields)
audit=Counter((r['tissue'],r['pathology_match']) for r in linked)
write('tdp43_match_summary.tsv',[dict(tissue=t,match_status=status,n=n) for (t,status),n in sorted(audit.items())],['tissue','match_status','n'])
# Select one sample per subject, tissue, gene and pathology-score type.
# Among eligible repeats, retain the sample with greatest competing-junction depth; ties use sample ID. This avoids counting a subject more than once per panel.
summary=[]; selected_samples=[]
markers=[('unc13a','UNC13A','#487895'),('stmn2','STMN2','#df8855'),('synj2','SYNJ2','#9d72af'),('phf2','PHF2','#c6a345')]
def event_reads(r,g):
 if g=='unc13a': return int(r['unc13a_128_reads'])+int(r['unc13a_178_reads'])
 return int(r[g+'_cryptic_reads'])
# Correlation of subject-level measurements with ordered pTDP-43 categories.
# Spearman treats Absent < Sparse < Moderate < Frequent as ordered labels.
ordinal_correlations=[]
def ordinal_stats(values,labels):
  if len(values)<3 or len(set(values))<2 or len(set(labels))<2: return None,None
  res=spearmanr(values,labels)
  if not math.isfinite(float(res.statistic)) or not math.isfinite(float(res.pvalue)): return None,None
  return float(res.statistic),float(res.pvalue)
def ordinal_legend(tissue,cell,selected,measure):
  result=[]; mapping={'Absent':0,'Sparse':1,'Moderate':2,'Frequent':3}
  for gene,label,color in markers:
    rr=selected[gene]; raw=[event_reads(r,gene) for r in rr]
    values=raw if measure=='cryptic_reads' else ([float(r[gene+'_cryptic_fraction']) for r in rr] if measure=='cryptic_fraction' else [int(x>0) for x in raw])
    labels=[mapping[r['tdp43_'+cell]] for r in rr];rho,p=ordinal_stats(values,labels)
    ordinal_correlations.append(dict(tissue=tissue,cell_type=cell,gene=label,measure=measure,n=len(rr),rho=rho if rho is not None else '',pvalue=p if p is not None else '',method='Spearman correlation with ordered pathology; subject-level'))
    rho_text=f'{rho:.2f}' if rho is not None else 'NA'
    result.append(Patch(color=color,label=label+'  ρ='+rho_text+'  n: '+', '.join(c+' '+str(sum(r['tdp43_'+cell]==c for r in rr)) for c in categories)))
  return result
for tissue in sorted({r['tissue'] for r in linked}):
 for cell in ['neuronal','glial']:
  eligible=[r for r in linked if r['tissue']==tissue and r['tdp43_'+cell] and r['subject_id']]
  if not eligible: continue
  categories=['Absent','Sparse','Moderate','Frequent']; selected={}
  for gene,label,color in markers:
    candidates=defaultdict(list)
    for r in eligible:
      if r.get(gene+'_cryptic_fraction','')!='': candidates[r['subject_id']].append(r)
    selected[gene]=[]
    for subject,rr in sorted(candidates.items()):
      # Do not silently pick between conflicting pathology groups.
      if len({r['tdp43_'+cell] for r in rr})!=1:
        issues.append([subject,f'conflicting {cell} pathology scores for {tissue}; excluded for {gene}']);continue
      chosen=sorted(rr,key=lambda r:(-int(r[gene+'_junction_depth']),r['sample']))[0]
      selected[gene].append(chosen)
      selected_samples.append(dict(tissue=tissue,original_tissue=chosen['original_tissue'],cell_type=cell,gene=gene,subject_id=subject,sample=chosen['sample'],category=chosen['tdp43_'+cell],junction_depth=chosen[gene+'_junction_depth'],pathology_match=chosen['pathology_match'],candidate_samples=len(rr)))
  junction_key=('Junction coordinates (.junc):\n'
    'UNC13A: cryptic chr19:17642541–17642844 + 17642591–17642844; canonical chr19:17641556–17642844\n'
    'STMN2: cryptic chr8:79611214–79616821; canonical chr8:79611214–79636801\n'
    'SYNJ2: cryptic chr6:158017290–158019983; canonical chr6:158017290–158028755\n'
    'PHF2: cryptic chr9:93660560–93661347; canonical chr9:93660560–93662906')
  def add_junction_key(fig): fig.text(.08,.015,junction_key,ha='left',va='bottom',fontsize=7,linespacing=1.3)
  fig,ax=plt.subplots(figsize=(12,8));fig.subplots_adjust(bottom=.43);width=.15
  for j,(gene,label,color) in enumerate(markers):
    for i,category in enumerate(categories):
      rr=[r for r in selected[gene] if r['tdp43_'+cell]==category];vals=[event_reads(r,gene) for r in rr];mean=statistics.mean(vals) if vals else None
      summary.append(dict(tissue=tissue,cell_type=cell,category=category,gene=gene,n=len(vals),mean_cryptic_reads=mean if mean is not None else '',sum_cryptic_reads=sum(vals) if vals else ''))
      if mean is not None:
        ax.bar(i+(j-1.5)*width,mean,width,color=color)
        ax.annotate(f'{mean:.2f}',(i+(j-1.5)*width,mean),xytext=(0,3),textcoords='offset points',ha='center',fontsize=7)
  from matplotlib.patches import Patch
  ax.set_xticks(range(4));ax.set_xticklabels(categories);ax.set_xlabel(cell.title()+' pTDP-43 inclusions');ax.set_ylabel('Mean event-supporting junction reads per subject');ax.set_title('Target ALS | '+tissue)
  handles=[Patch(color=color,label=label+'  n: '+', '.join(c+' '+str(sum(r['tdp43_'+cell]==c for r in selected[gene])) for c in categories)) for gene,label,color in markers]
  ax.legend(handles=ordinal_legend(tissue,cell,selected,'cryptic_reads'),loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,fontsize=8,ncol=1)
  add_junction_key(fig)
  fig.savefig(out/f'target_ALS_{tissue}_tdp43_{cell}_mean_cryptic_reads.png',dpi=170,bbox_inches='tight');plt.close(fig)
  fig,ax=plt.subplots(figsize=(12,8));fig.subplots_adjust(bottom=.43)
  for j,(gene,label,color) in enumerate(markers):
    for i,category in enumerate(categories):
      vals=[100*float(r[gene+'_cryptic_fraction']) for r in selected[gene] if r['tdp43_'+cell]==category]
      if vals: ax.boxplot([vals],positions=[i+(j-1.5)*width],widths=.12,patch_artist=True,boxprops=dict(facecolor=color,alpha=.65),medianprops=dict(color='black'),showfliers=True)
  ax.set_xticks(range(4));ax.set_xticklabels(categories);ax.set_xlabel(cell.title()+' pTDP-43 inclusions');ax.set_ylabel('Event junction fraction (%)');ax.set_title('Target ALS | '+tissue)
  ax.legend(handles=ordinal_legend(tissue,cell,selected,'cryptic_fraction'),loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,fontsize=8,ncol=1)
  add_junction_key(fig)
  fig.savefig(out/f'target_ALS_{tissue}_tdp43_{cell}_combined_splicing.png',dpi=170,bbox_inches='tight');plt.close(fig)
  fig,ax=plt.subplots(figsize=(12,8));fig.subplots_adjust(bottom=.43)
  for j,(gene,label,color) in enumerate(markers):
    for i,category in enumerate(categories):
      rr=[r for r in selected[gene] if r['tdp43_'+cell]==category]; positive=sum(event_reads(r,gene)>0 for r in rr)
      ax.bar(i+(j-1.5)*width,len(rr)-positive,width,color=color,alpha=.25)
      ax.bar(i+(j-1.5)*width,positive,width,bottom=len(rr)-positive,color=color)
      if rr: ax.annotate(str(positive),(i+(j-1.5)*width,len(rr)),xytext=(0,3),textcoords='offset points',ha='center',fontsize=7)
  ax.set_xticks(range(4));ax.set_xticklabels(categories);ax.set_xlabel(cell.title()+' pTDP-43 inclusions');ax.set_ylabel('Subjects (solid = event detected)');ax.set_title('Target ALS | '+tissue)
  ax.legend(handles=ordinal_legend(tissue,cell,selected,'cryptic_detected_gt0'),loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,fontsize=8,ncol=1)
  add_junction_key(fig)
  fig.savefig(out/f'target_ALS_{tissue}_tdp43_{cell}_combined_detection.png',dpi=170,bbox_inches='tight');plt.close(fig)
write('tdp43_selected_subject_samples.tsv',selected_samples,['tissue','original_tissue','cell_type','gene','subject_id','sample','category','junction_depth','pathology_match','candidate_samples'])
write('tdp43_mean_cryptic_reads.tsv',summary,['tissue','cell_type','category','gene','n','mean_cryptic_reads','sum_cryptic_reads'])
# Brown-style exploratory burden: standardize each gene within dataset/tissue
# using neuronal pTDP-43 absent samples (iPSC: all samples); sum only complete event profiles: two for Answer ALS iPSC motor neurons, four otherwise.
# These cohort-derived scores are descriptive, not a held-out prediction model. Means and sample SDs are exported for audit.
genes=['unc13a','stmn2','synj2','phf2']
reference=[]; score_rows=[]
def score_fraction(r,gene):
  depth=r.get(gene+'_junction_depth','')
  if depth=='' or int(depth)<=0: return ''
  if gene=='unc13a': crypt=int(r['unc13a_128_reads'])+int(r['unc13a_178_reads'])
  else: crypt=int(r[gene+'_cryptic_reads'])
  return crypt/int(depth)
path_lookup={(r['dataset'],r['tissue'],r['original_tissue'],r['sample']):r for r in linked}
for dataset,tissue in sorted({(r['dataset'],r['tissue']) for r in rows}):
  rr=[r for r in rows if r['dataset']==dataset and r['tissue']==tissue]
  panel=['unc13a','stmn2'] if dataset=='answer_ALS' and tissue=='iPSC_Motor_Neuron' else genes
  reference_kind='all_samples_no_pathology' if dataset=='answer_ALS' and tissue=='iPSC_Motor_Neuron' else 'neuronal_ptdp43_absent'
  ref_rows=rr if reference_kind=='all_samples_no_pathology' else [r for r in rr if path_lookup.get((dataset,tissue,r['original_tissue'],r['sample']),{}).get('tdp43_neuronal')=='Absent']
  params={}
  for gene in genes:
    values=[score_fraction(r,gene) for r in ref_rows if score_fraction(r,gene)!='']
    mean=statistics.mean(values) if values else None
    sd=statistics.stdev(values) if len(values)>=2 else None
    usable=sd is not None and math.isfinite(sd) and sd>0
    params[gene]=(mean,sd,usable)
    reference.append(dict(dataset=dataset,tissue=tissue,gene=gene,reference_group=reference_kind,n_reference=len(values),mean_fraction=mean if mean is not None else '',sd_fraction=sd if sd is not None else '',status='ok' if usable else ('no_values' if not values else 'insufficient_or_zero_variance')))
  for r in rr:
    matched=path_lookup.get((dataset,tissue,r['original_tissue'],r['sample']),{})
    rec=dict(dataset=dataset,tissue=tissue,original_tissue=r['original_tissue'],sample=r['sample'],subject_id=matched.get('subject_id',''),pathology_match=matched.get('pathology_match',''),tdp43_neuronal=matched.get('tdp43_neuronal',''),tdp43_glial=matched.get('tdp43_glial',''))
    zs=[]; missing=[]
    for gene in genes:
      fraction=score_fraction(r,gene); mean,sd,usable=params[gene]
      z=(float(fraction)-mean)/sd if gene in panel and fraction!='' and usable else None
      rec[gene+'_junction_depth']=r.get(gene+'_junction_depth','')
      rec[gene+'_cryptic_fraction']=fraction
      rec[gene+'_z']=z if z is not None else ''
      if gene in panel:
        if z is None: missing.append(gene)
        else: zs.append(z)
    rec.update(reference_group=reference_kind,score_panel=','.join(panel),panel_size=len(panel),n_events=len(zs),missing_events=','.join(missing),tdp43_lof_zsum=sum(zs) if len(zs)==len(panel) else '',tdp43_lof_zmean=sum(zs)/len(zs) if zs else '',score_status='complete' if len(zs)==len(panel) else ('partial' if zs else 'unavailable'))
    score_rows.append(rec)
write('tdp43_lof_zscore_reference.tsv',reference,['dataset','tissue','gene','reference_group','n_reference','mean_fraction','sd_fraction','status'])
score_fields=['dataset','tissue','original_tissue','sample','subject_id','pathology_match','tdp43_neuronal','tdp43_glial']+[x for g in genes for x in (g+'_junction_depth',g+'_cryptic_fraction',g+'_z')]+['reference_group','score_panel','panel_size','n_events','missing_events','tdp43_lof_zsum','tdp43_lof_zmean','score_status']
write('tdp43_lof_zscores.tsv',score_rows,score_fields)
# Show the score distribution across all samples and by neuronal pathology.
# Each point is an RNA sample; multiple samples may come from one subject.
import random
rng=random.Random(43)
for dataset,tissue in sorted({(r['dataset'],r['tissue']) for r in score_rows}):
  cohort=[r for r in score_rows if r['dataset']==dataset and r['tissue']==tissue]
  complete=[r for r in cohort if r['score_status'] in ('complete','partial')]
  # STMN2 uses every sample with a valid STMN2 Z score, independently of
  # whether the other panel events are measurable.
  stmn=[r for r in cohort if r['stmn2_z']!='']
  fig_st,ax_st=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
  if stmn:
    vals_st=[r['stmn2_z'] for r in stmn]
    ax_st[0].hist(vals_st,bins=min(20,max(5,int(math.sqrt(len(vals_st))))),color='#487895',edgecolor='white')
    ax_st[0].axvline(0,color='black',lw=1,ls='--')
  else: ax_st[0].text(.5,.5,'STMN2 Z scores unavailable: check reference table',ha='center',va='center',wrap=True,transform=ax_st[0].transAxes)
  ax_st[0].set_xlabel('STMN2 Z score');ax_st[0].set_ylabel('RNA samples');ax_st[0].set_title(f'Measurable STMN2 Z scores: {len(stmn)}/{len(cohort)} samples')
  has_path=False
  for k,cat in enumerate(['Absent','Sparse','Moderate','Frequent']):
    v=[r['stmn2_z'] for r in stmn if r['tdp43_neuronal']==cat]
    if v:
      has_path=True
      ax_st[1].boxplot([v],positions=[k],widths=.5,showfliers=False,patch_artist=True,boxprops=dict(facecolor='#9bbacb'),medianprops=dict(color='black'))
      ax_st[1].scatter([k+rng.uniform(-.12,.12) for _ in v],v,s=14,alpha=.55,color='#31566c')
    ax_st[1].text(k,1.02,'n='+str(len(v)),ha='center',transform=ax_st[1].get_xaxis_transform(),fontsize=9)
  if not has_path: ax_st[1].text(.5,.5,'No matched neuronal pTDP-43 scores',ha='center',va='center',wrap=True,transform=ax_st[1].transAxes)
  ax_st[1].set_xticks(range(4));ax_st[1].set_xticklabels(['Absent','Sparse','Moderate','Frequent'],rotation=20);ax_st[1].set_xlabel('Neuronal pTDP-43 inclusions');ax_st[1].set_ylabel('STMN2 Z score');ax_st[1].axhline(0,color='black',lw=.8,ls='--')
  ref_label='all-sample reference' if dataset=='answer_ALS' and tissue=='iPSC_Motor_Neuron' else 'neuronal pTDP-43 absent reference'
  fig_st.suptitle(dataset+' | '+tissue+' — STMN2 ('+ref_label+')')
  fig_st.savefig(out/f'{dataset}_{tissue}_stmn2_zscore.png',dpi=170);plt.close(fig_st)
  # Two views of identical scores: a readable central range and the full range.
  # Limits are determined per tissue using the 2.5th and 97.5th percentiles,
  # with zero included. Box statistics always use all observations.
  vals=[r['tdp43_lof_zmean'] for r in complete]
  ipsc=dataset=='answer_ALS' and tissue=='iPSC_Motor_Neuron'
  if vals:
    sv=sorted(vals)
    def quantile(q):
      pos=(len(sv)-1)*q; lo=int(pos); hi=min(lo+1,len(sv)-1)
      return sv[lo]+(sv[hi]-sv[lo])*(pos-lo)
    low=min(0.0,quantile(.025)); high=max(0.0,quantile(.975))
    if high<=low: low-=.5;high+=.5
    pad=(high-low)*.05; low-=pad;high+=pad
  else: low,high=-1.0,1.0
  for full in (False,True):
    fig,axes=plt.subplots(1,1 if ipsc else 2,figsize=(7 if ipsc else 12,4.8),constrained_layout=True)
    if ipsc: axes=[axes]
    shown=vals if full else [v for v in vals if low<=v<=high]
    below=sum(v<low for v in vals); above=sum(v>high for v in vals)
    if shown:
      axes[0].hist(shown,bins=min(20,max(5,int(math.sqrt(len(shown))))),color='#487895',edgecolor='white')
      axes[0].axvline(0,color='black',lw=1,ls='--')
    else: axes[0].text(.5,.5,'No available event Z scores in displayed range',ha='center',va='center',wrap=True,transform=axes[0].transAxes)
    if not full: axes[0].set_xlim(low,high)
    axes[0].set_xlabel('Mean of available event Z scores');axes[0].set_ylabel('RNA samples')
    axes[0].set_title(f'Scored: {len(complete)}/{len(cohort)} samples'+(' | full range' if full else f' | outside view: {below} below, {above} above'),fontsize=10)
    if not ipsc:
      categories=['Absent','Sparse','Moderate','Frequent']; has_groups=False
      for i,category in enumerate(categories):
        v=[r['tdp43_lof_zmean'] for r in complete if r['tdp43_neuronal']==category]
        if v:
          has_groups=True
          axes[1].boxplot([v],positions=[i],widths=.5,showfliers=False,patch_artist=True,boxprops=dict(facecolor='#9bbacb'),medianprops=dict(color='black'))
          axes[1].scatter([i+rng.uniform(-.12,.12) for _ in v],v,s=14,alpha=.55,color='#31566c')
        outside=sum(x<low or x>high for x in v)
        axes[1].text(i,1.02,f'n={len(v)}'+('' if full else f' | outside={outside}'),ha='center',transform=axes[1].get_xaxis_transform(),fontsize=8)
      if not has_groups: axes[1].text(.5,.5,'No matched neuronal pathology for scored samples',ha='center',va='center',wrap=True,transform=axes[1].transAxes)
      if not full: axes[1].set_ylim(low,high)
      axes[1].set_xticks(range(4));axes[1].set_xticklabels(categories,rotation=20);axes[1].set_xlabel('Neuronal pTDP-43 inclusions');axes[1].set_ylabel('Mean of available event Z scores');axes[1].axhline(0,color='black',lw=.8,ls='--')
    reference='all-sample reference; two-event panel' if ipsc else 'neuronal pTDP-43 absent reference'
    fig.suptitle(dataset+' | '+tissue+' — available-event cryptic burden ('+reference+')',fontsize=11)
    suffix='_full_range' if full else ''
    fig.savefig(out/f'{dataset}_{tissue}_tdp43_lof_zscore{suffix}.png',dpi=170);plt.close(fig)
# Compare cryptic junction fraction and cryptic RPM against ordered pTDP-43.
# RPM_TOTALS optional TSV original_tissue, sample, mapped_reads. Otherwise
# use flagstat primary + supplementary (samtools view -F 0x100 convention).
# Missing or invalid denominators are audited.
rpm_file=os.environ.get('RPM_TOTALS','')
rpm_index={}; rpm_errors=[]
if rpm_file:
  with open(rpm_file,newline='',encoding='utf-8-sig') as f:
    reader=csv.DictReader(f,delimiter='\t')
    required={'original_tissue','sample','mapped_reads'}
    if not required.issubset(reader.fieldnames or []): raise ValueError('RPM_TOTALS needs TSV columns: original_tissue, sample, mapped_reads')
    for row in reader:
      key=(row['original_tissue'].strip(),row['sample'].strip())
      if key in rpm_index: raise ValueError('Duplicate RPM denominator key: '+str(key))
      try: value=float(row['mapped_reads'])
      except (ValueError,TypeError): raise ValueError('Invalid mapped_reads for '+str(key))
      if not math.isfinite(value) or value<=0: raise ValueError('mapped_reads must be finite and positive for '+str(key))
      rpm_index[key]=value
else:
  # Match existing QTL convention: samtools view -F 0x100 -c counts
  # primary plus supplementary records, excluding secondary alignments.
  # samtools flagstat reports primary and supplementary separately.
  for item in linked:
    key=(item['original_tissue'],item['sample'])
    if key in rpm_index: continue
    report=Path(os.environ['TARGET_ROOT'])/item['original_tissue']/'RNAseq'/'Processed'/item['sample']/'bam.stat'
    try:
      lines=report.read_text().splitlines(); primary=None; supplementary=None
      for line in lines:
        m=re.match(r'^\s*(\d+)\s*\+\s*(\d+)\s+(primary|supplementary)\s*$',line)
        if m:
          number=int(m.group(1))+int(m.group(2))
          if m.group(3)=='primary': primary=number
          else: supplementary=number
      if primary is None or supplementary is None or primary+supplementary<=0: raise ValueError('missing primary or supplementary flagstat counts')
      rpm_index[key]=primary+supplementary
    except (OSError,ValueError) as e:
      issues.append([str(report),'RPM denominator unavailable: '+str(e)])
linked_key={(r['tissue'],r['original_tissue'],r['sample']):r for r in linked}
correlation_rows=[]; corr_input=[]; categories=['Absent','Sparse','Moderate','Frequent']; order={v:i for i,v in enumerate(categories)}
for sel in selected_samples:
  key=(sel['tissue'],sel['original_tissue'],sel['sample']); r=linked_key[key]; g=sel['gene']; cell=sel['cell_type']
  denom=rpm_index.get((sel['original_tissue'],sel['sample']))
  crypt=event_reads(r,g)
  corr_input.append(dict(tissue=sel['tissue'],cell_type=cell,gene=g.upper(),subject_id=sel['subject_id'],sample=sel['sample'],original_tissue=sel['original_tissue'],pathology_match=sel['pathology_match'],category=sel['category'],junction_depth=sel['junction_depth'],cryptic_reads=crypt,cryptic_fraction=float(r[g+'_cryptic_fraction']),mapped_reads=denom if denom is not None else '',cryptic_rpm=crypt*1e6/denom if denom is not None else '',rpm_status=('provided_table' if rpm_file else 'flagstat_primary_plus_supplementary') if denom is not None else 'missing_denominator'))
write('psi_rpm_subjects.tsv',corr_input,['tissue','cell_type','gene','subject_id','sample','original_tissue','pathology_match','category','junction_depth','cryptic_reads','cryptic_fraction','mapped_reads','cryptic_rpm','rpm_status'])
# RPM means computed from the same event-selected subjects with valid library totals.
rpm_summary=[]
for tissue,cell in sorted({(r['tissue'],r['cell_type']) for r in corr_input}):
  fig,ax=plt.subplots(figsize=(12,8));fig.subplots_adjust(bottom=.39);width=.15
  legend=[]
  for j,(g,label,color) in enumerate(markers):
    rr=[r for r in corr_input if r['tissue']==tissue and r['cell_type']==cell and r['gene']==label and r['cryptic_rpm']!='']
    rho,p=ordinal_stats([r['cryptic_rpm'] for r in rr],[order[r['category']] for r in rr])
    ordinal_correlations.append(dict(tissue=tissue,cell_type=cell,gene=label,measure='cryptic_rpm',n=len(rr),rho=rho if rho is not None else '',pvalue=p if p is not None else '',method='Spearman correlation with ordered pathology; subject-level'))
    rho_text=f'{rho:.2f}' if rho is not None else 'NA'
    legend.append(Patch(color=color,label=label+'  ρ='+rho_text+'  n: '+', '.join(c+' '+str(sum(r['category']==c for r in rr)) for c in categories)))
    for i,c in enumerate(categories):
      vals=[r['cryptic_rpm'] for r in rr if r['category']==c]
      mean=statistics.mean(vals) if vals else None
      rpm_summary.append(dict(tissue=tissue,cell_type=cell,category=c,gene=label,n=len(vals),mean_cryptic_rpm=mean if mean is not None else ''))
      if mean is not None:
        x=i+(j-1.5)*width;ax.bar(x,mean,width,color=color);ax.annotate(f'{mean:.3g}',(x,mean),xytext=(0,3),textcoords='offset points',ha='center',fontsize=7)
  ax.set_xticks(range(4));ax.set_xticklabels(categories);ax.set_xlabel(cell.title()+' pTDP-43 inclusions');ax.set_ylabel('Mean cryptic junction reads per million nonsecondary alignments');ax.set_title('Target ALS | '+tissue)
  ax.legend(handles=legend,loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,fontsize=8,ncol=1)
  fig.savefig(out/f'target_ALS_{tissue}_tdp43_{cell}_mean_cryptic_rpm.png',dpi=170,bbox_inches='tight');plt.close(fig)
write('tdp43_mean_cryptic_rpm.tsv',rpm_summary,['tissue','cell_type','category','gene','n','mean_cryptic_rpm'])
write('tdp43_ordinal_correlations.tsv',ordinal_correlations,['tissue','cell_type','gene','measure','n','rho','pvalue','method'])
for tissue,cell,gene in sorted({(r['tissue'],r['cell_type'],r['gene']) for r in corr_input}):
  group=[r for r in corr_input if r['tissue']==tissue and r['cell_type']==cell and r['gene']==gene]
  paired=[r for r in group if r['cryptic_rpm']!='']
  # Paired samples ensure a fair within-sample comparison of the correlations.
  for measure in ('cryptic_fraction','cryptic_rpm'):
    values=[r[measure] for r in paired]; labels=[order[r['category']] for r in paired]
    rho,pvalue=('', '')
    if len(values)>=3 and len(set(values))>1 and len(set(labels))>1:
      result=spearmanr(values,labels);rho=float(result.statistic);pvalue=float(result.pvalue)
    correlation_rows.append(dict(tissue=tissue,cell_type=cell,gene=gene,measure=measure,n_selected=len(group),n_paired=len(paired),rho=rho,pvalue=pvalue,n_absent=sum(r['category']=='Absent' for r in paired),n_sparse=sum(r['category']=='Sparse' for r in paired),n_moderate=sum(r['category']=='Moderate' for r in paired),n_frequent=sum(r['category']=='Frequent' for r in paired),method='Spearman; ordinal categories; same paired samples'))
  from matplotlib.ticker import MaxNLocator, ScalarFormatter
  plot_rng=random.Random(43)
  gene_color={'UNC13A':'#487895','STMN2':'#df8855','SYNJ2':'#9d72af','PHF2':'#c6a345'}[gene]
  fig,axes=plt.subplots(1,2,figsize=(12,5),constrained_layout=True)
  for ax,measure,title,label,factor in zip(axes,['cryptic_fraction','cryptic_rpm'],['Cryptic junction fraction','Cryptic junction RPM'],['Cryptic fraction (%)','Cryptic junction reads per million\nnonsecondary alignments'],[100,1]):
    record=next(x for x in correlation_rows[-2:] if x['measure']==measure)
    rho=record['rho']; pvalue=record['pvalue']
    stats=f'Spearman ρ = {rho:.2f}  |  p = {pvalue:.3g}' if rho!='' and pvalue!='' else 'Spearman ρ unavailable'
    ax.set_title(title+'\n'+stats,fontsize=11,pad=10)
    for i,cat in enumerate(categories):
      values=[r[measure]*factor for r in paired if r['category']==cat]
      if values:
        ax.boxplot([values],positions=[i],widths=.5,showfliers=False,patch_artist=True,boxprops=dict(facecolor=gene_color,edgecolor=gene_color,alpha=.65),medianprops=dict(color='black'),whiskerprops=dict(color=gene_color),capprops=dict(color=gene_color))
        ax.scatter([i+plot_rng.uniform(-.11,.11) for _ in values],values,s=18,color=gene_color,alpha=.55,zorder=3)
    if not paired: ax.text(.5,.5,'No samples with both measures',ha='center',va='center',transform=ax.transAxes,wrap=True)
    ax.set_xticks(range(4));ax.set_xticklabels([cat+'\n(n='+str(sum(r['category']==cat for r in paired))+')' for cat in categories],fontsize=9)
    ax.set_xlabel(cell.title()+' pTDP-43 inclusions');ax.set_ylabel(label)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5));fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);ax.yaxis.set_major_formatter(fmt)
    ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
  fig.suptitle(tissue.replace('_',' ')+' | '+cell.title()+' | '+gene+'\nSame subjects for both measures (n='+str(len(paired))+')',fontsize=13)
  fig.savefig(out/f'{tissue}_{cell}_{gene}_psi_vs_rpm.png',dpi=170);plt.close(fig)
write('psi_rpm_correlations.tsv',correlation_rows,['tissue','cell_type','gene','measure','n_selected','n_paired','rho','pvalue','n_absent','n_sparse','n_moderate','n_frequent','method'])
with (out/'issues.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['file','issue']);w.writerows(issues)
print('Output:',out,'samples:',len(rows),'issues:',len(issues),'minimum circ reads:',mincirc,'minimum competing junction reads:',minj)
PYTHON

# Regression inputs: three clean tables (Target ALS samples only).
#   1. ce_usage_matrix.tsv  rows = samples, columns = CE usage % (NA if < MIN_JUNCTION_READS reads)
#   2. CE.bed               BED6 (chrom, 0-based start, end, name, score, strand) of the cryptic junctions, hg38; UCSC-ready
#   3. samplesheet.tsv      one row per sample: IDs, tissue, diagnosis, covariates, pTDP-43 grades
export COVARIATES="${COVARIATES:-$TARGET_ROOT/QTL/covariates.tsv}"
export PREP_OUTDIR="${PREP_OUTDIR:-$OUTDIR/regression_inputs}"
python - <<'PREP_TABLES'
import csv, os
from pathlib import Path
root=Path(os.environ['OUTDIR']); out=Path(os.environ['PREP_OUTDIR']); out.mkdir(parents=True,exist_ok=True)
def read(path):
  with open(path,newline='') as f: return [{k.strip():(v or '').strip() for k,v in r.items() if k} for r in csv.DictReader(f,delimiter='\t')]
def clean(v): return v if v not in ('','nan','NaN','NA','None') else 'NA'
key=lambda s: s.replace('-','_').upper()
genes=['unc13a','stmn2','synj2','phf2']
rows=[r for r in read(root/'sample_cryptic_splicing.tsv') if r['dataset']=='target_ALS' and r['junction_status']=='ok']
# A sample can sit in two folders whose names differ only by case (e.g. Cervical_spinal_cord); keep one copy if identical.
seen={}; uniq=[]
for r in rows:
  vals={k:v for k,v in r.items() if k!='original_tissue'}
  if r['sample'] in seen:
    if seen[r['sample']]!=vals: raise SystemExit('Conflicting duplicate sample ID in sample_cryptic_splicing.tsv: '+r['sample'])
    print('Dropped identical duplicate sample:',r['sample'],'('+r['original_tissue']+')'); continue
  seen[r['sample']]=vals; uniq.append(r)
rows=uniq
# 1. CE usage matrix (% of competing junction reads).
with (out/'ce_usage_matrix.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['sample_id']+[g.upper() for g in genes])
  for r in rows: w.writerow([r['sample']]+[('%.4f'%(100*float(r[g+'_cryptic_fraction']))) if r[g+'_cryptic_fraction']!='' else 'NA' for g in genes])
# 2. CE.bed: .junc coordinates are already BED intron coordinates (0-based start, exclusive end).
bed=[('chr19',17642541,17642844,'UNC13A_CE_128','-'),('chr19',17642591,17642844,'UNC13A_CE_178','-'),
     ('chr8',79611214,79616821,'STMN2_CE','+'),('chr6',158017290,158019983,'SYNJ2_CE','+'),('chr9',93660560,93661347,'PHF2_CE','+')]
with (out/'CE.bed').open('w') as f:
  f.write('track name="TDP43_CE_junctions" description="TDP-43 cryptic exon splice junctions (hg38)" visibility=pack\n')
  for c,s,e,n,st in sorted(bed): f.write(f'{c}\t{s}\t{e}\t{n}\t0\t{st}\n')
# 3. Samplesheet: grades from tdp43_lof_zscores.tsv; diagnosis/covariates from covariates.tsv.
path={r['sample']:r for r in read(root/'tdp43_lof_zscores.tsv') if r['dataset']=='target_ALS'}
cov_rows=read(os.environ['COVARIATES']); by_sample={key(r['externalsampleid']):r for r in cov_rows}
by_subject={}
for r in cov_rows: by_subject.setdefault(r['externalsubjectid'],r)
fields=['sample_id','subject_id','tissue','diagnosis','diagnosis_subcategory','sex','age_at_death','post_mortem_interval_in_hours','ptdp43_grade_neuronal','ptdp43_grade_glial','pathology_match']
miss=0
with (out/'samplesheet.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(fields)
  for r in rows:
    p=path.get(r['sample'],{}); c=by_sample.get(key(r['sample']))
    subj=p.get('subject_id') or (c or {}).get('externalsubjectid','')
    c=c or by_subject.get(subj,{})
    if not c: miss+=1
    w.writerow([clean(x) for x in [r['sample'],subj,r['tissue'],c.get('subject_group',''),c.get('subject_group_subcategory',''),c.get('sex',''),('' if c.get('age_at_death','').strip() in ('0','0.0','0.00') else c.get('age_at_death','')),c.get('post_mortem_interval_in_hours',''),p.get('tdp43_neuronal',''),p.get('tdp43_glial',''),p.get('pathology_match','')]])
print('Regression inputs:',out,'| samples:',len(rows),'| samples without covariates:',miss)
PREP_TABLES

# Matched LeafViz plots: reuse the original R plotting code with .junc fractions.
export PLOT_SCRIPT="${PLOT_SCRIPT:-$HOME/donglab/pipelines/scripts/QTL/plot_sQTL_leafviz_PSI.R}"
export PLOT_OUTDIR="${PLOT_OUTDIR:-$OUTDIR/leafviz_tdp43}"
mkdir -p "$PLOT_OUTDIR"
[[ -r "$PLOT_SCRIPT" ]] || { echo "Missing LeafViz script: $PLOT_SCRIPT" >&2; exit 1; }
python - <<'MATCHED_DATA'
import csv, os
from collections import defaultdict
from pathlib import Path
root=Path(os.environ['OUTDIR']); out=Path(os.environ['PLOT_OUTDIR'])
def read(name):
 with (root/name).open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
selected=read('tdp43_selected_subject_samples.tsv'); linked=read('tdp43_pathology_sample_matches.tsv')
if selected and 'original_tissue' not in selected[0]: raise ValueError('Selection table needs original_tissue; rerun the full analysis')
lookup={}
for r in linked:
 k=(r['tissue'],r['original_tissue'],r['sample'])
 if k in lookup: raise ValueError('Duplicate sample key: '+str(k))
 lookup[k]=r
spec={'unc13a':('chr19','-', [('unc13a_128_reads',17642541,17642844),('unc13a_178_reads',17642591,17642844),('unc13a_skip_reads',17641556,17642844)]),'stmn2':('chr8','+',[('stmn2_cryptic_reads',79611214,79616821),('stmn2_canonical_reads',79611214,79636801)]),'synj2':('chr6','+',[('synj2_cryptic_reads',158017290,158019983),('synj2_canonical_reads',158017290,158028755)]),'phf2':('chr9','+',[('phf2_cryptic_reads',93660560,93661347),('phf2_canonical_reads',93660560,93662906)])}
fields=['tissue','cell_type','gene','group','subject','sample','original_tissue','chrom','strand','start','end','reads','depth','fraction']
with (out/'matched_leafviz_input.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
 for s in selected:
  gene=s['gene']; cell=s['cell_type']; k=(s['tissue'],s['original_tissue'],s['sample']); r=lookup[k]
  if r['subject_id']!=s['subject_id'] or r['tdp43_'+cell]!=s['category'] or int(r[gene+'_junction_depth'])!=int(s['junction_depth']): raise ValueError('Selected sample mismatch: '+str(k))
  chrom,strand,events=spec[gene]; depth=int(s['junction_depth'])
  for col,start,end in events:
   count=int(r[col]); w.writerow(dict(tissue=s['tissue'],cell_type=cell,gene=gene.upper(),group=s['category'],subject=s['subject_id'],sample=s['sample'],original_tissue=s['original_tissue'],chrom=chrom,strand=strand,start=start,end=end+1,reads=count,depth=depth,fraction=count/depth))
print('Prepared matched LeafViz input:',out/'matched_leafviz_input.tsv')
MATCHED_DATA
# Switch to a clean R module environment after all Python work is finished.
module purge
module load R
Rscript - <<'MATCHED_R'
suppressPackageStartupMessages({library(ggplot2);library(gridExtra);library(grid)})
infile <- file.path(Sys.getenv('PLOT_OUTDIR'),'matched_leafviz_input.tsv')
x <- read.delim(infile,check.names=FALSE,stringsAsFactors=FALSE)
source_lines <- readLines(Sys.getenv('PLOT_SCRIPT'),warn=FALSE)
start <- grep('^# GTF annotation and local exon model\\.',source_lines)
if (length(start)!=1) stop('Original LeafViz plotting section not found uniquely; check plot_sQTL_leafviz_PSI.R version')
# Include the existing GTF annotation, coordinate compression, panels, and exports.
plot_code <- paste(source_lines[start:length(source_lines)],collapse='\n')
plot_code <- gsub('Original junction PSI (%)','Mean competing-junction fraction (%)',plot_code,fixed=TRUE)
plot_code <- gsub('Neuronal TDP43 score','pTDP43 score',plot_code,fixed=TRUE)
keys <- unique(x[,c('tissue','cell_type','gene'),drop=FALSE])
for (i in seq_len(nrow(keys))) {
 tissue <- keys$tissue[i]; cell <- keys$cell_type[i]; gene <- keys$gene[i]
 y <- x[x$tissue==tissue & x$cell_type==cell & x$gene==gene,,drop=FALSE]
 event <- unique(y[,c('chrom','strand','start','end'),drop=FALSE]); event <- event[order(event$start,event$end),,drop=FALSE]
 event$junction_id <- paste(event$chrom,event$strand,paste0(event$start,'-',event$end),sep=':')
 group_levels <- c('Absent','Sparse','Moderate','Frequent'); pathology_mode <- TRUE
 group_mean <- matrix(NA_real_,length(group_levels),nrow(event),dimnames=list(group_levels,event$junction_id))
 junction_n <- matrix(0L,length(group_levels),nrow(event),dimnames=list(group_levels,event$junction_id)); group_n <- setNames(integer(length(group_levels)),group_levels)
 for (g in group_levels) {
  z <- y[y$group==g,,drop=FALSE]; group_n[g] <- length(unique(z$subject))
  for (j in seq_len(nrow(event))) { v <- z$fraction[z$start==event$start[j] & z$end==event$end[j]]; if(length(v)) {group_mean[g,j] <- mean(v); junction_n[g,j] <- length(v)} }
 }
 anchor_chr <- event$chrom[1]; anchor_strand <- event$strand[1]; anchor <- event$junction_id[nrow(event)]
 a <- list(gene=gene,anchor=anchor,gtf=Sys.getenv('GTF'),outdir=Sys.getenv('PLOT_OUTDIR'),prefix=paste('target_ALS',tissue,gene,'tdp43',cell,'matched',sep='_'))
 psi_source <- rep('competing_junction_fraction',nrow(event))
 usage_long <- do.call(rbind,lapply(group_levels,function(g) data.frame(group=g,n=as.integer(junction_n[g,]),anchor_group_n=group_n[g],PSI_source=psi_source,junction_id=event$junction_id,chrom=event$chrom,strand=event$strand,start=event$start,end=event$end,mean_PSI=as.numeric(group_mean[g,]))))
 eval(parse(text=plot_code),envir=environment())
}
MATCHED_R

# Simple per-tissue CE regression (no cross-validation, no model selection), from the 3 regression input files above.
# One ordinal regression (MASS::polr; plain logistic if a tissue has only 2 grades) per tissue x pathology (neuronal, glial):
#   - each CE alone:     grade ~ CE usage %
#   - all CEs together:  grade ~ UNC13A % + STMN2 % + SYNJ2 % + PHF2 %   (people with a value for every CE)
# Inputs:  $PREP_OUTDIR/{ce_usage_matrix.tsv, samplesheet.tsv, CE.bed}
# Outputs: $OUTDIR/CE_regression_results_all_tissues.tsv, $OUTDIR/CE_regression_subject_counts_all_tissues.tsv,
#          $OUTDIR/<tissue>/ with that tissue's tables, CE_usage_by_grade_<cell>.png and odds_ratios_<cell>.png
export CE_REG_PATHOLOGY_MATCHES="${CE_REG_PATHOLOGY_MATCHES:-exact_sample,subject_tissue_different_specimen}"
# Filters are OFF for now. To turn them back on, uncomment these 2 lines and the 2 lines marked "FILTER (off)" in the R code.
# export MIN_SUBJECTS="${MIN_SUBJECTS:-20}"     # fewest subjects (with a value) needed to fit a model
# export MIN_NONZERO="${MIN_NONZERO:-5}"        # fewest subjects with usage > 0 needed to use a CE
Rscript - <<'CE_REGRESSION'
suppressPackageStartupMessages(library(MASS))
IN  <- Sys.getenv("PREP_OUTDIR"); OUT <- Sys.getenv("OUTDIR")
MATCHES <- strsplit(Sys.getenv("CE_REG_PATHOLOGY_MATCHES"), ",")[[1]]
# MIN_N <- as.integer(Sys.getenv("MIN_SUBJECTS")); MIN_NZ <- as.integer(Sys.getenv("MIN_NONZERO"))   # filters off
grades <- c("Absent", "Sparse", "Moderate", "Frequent")

# ---- read the 3 input files
usage <- read.delim(file.path(IN, "ce_usage_matrix.tsv"), check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
sheet <- read.delim(file.path(IN, "samplesheet.tsv"), check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
bed   <- read.delim(file.path(IN, "CE.bed"), header = FALSE, comment.char = "", stringsAsFactors = FALSE,
                    col.names = c("chrom", "start", "end", "name", "score", "strand"))
bed   <- bed[!grepl("^(track|browser|#)", bed$chrom), ]

# CEs to model = genes named in CE.bed (UNC13A_CE_128 and UNC13A_CE_178 are one column, UNC13A, in the matrix).
bed$gene <- sub("_CE.*$", "", bed$name)
ces <- unique(bed$gene)
miss <- setdiff(ces, names(usage)); if (length(miss)) stop("CE.bed genes missing from ce_usage_matrix.tsv: ", paste(miss, collapse = ", "))
coords <- tapply(paste0(bed$chrom, ":", bed$start, "-", bed$end), bed$gene, paste, collapse = ";")

x <- merge(sheet, usage[c("sample_id", ces)], by = "sample_id")
x <- x[x$pathology_match %in% MATCHES & !is.na(x$subject_id), ]
message(nrow(x), " samples with usable pathology (", paste(MATCHES, collapse = ", "), ")")

# ---- fit one ordinal model and return one row per CE term
fit_one <- function(d, terms, tissue, cell, model) {
  f <- as.formula(paste("grade ~", paste(terms, collapse = " + ")))
  # 3+ grades present: ordinal (polr). Only 2 grades present: plain logistic regression (glm).
  two <- nlevels(d$grade) == 2
  m <- tryCatch(if (two) glm(f, data = transform(d, grade = as.integer(grade) - 1L), family = binomial) else polr(f, data = d, Hess = TRUE),
                error = function(e) NULL)
  if (is.null(m)) return(data.frame(tissue = tissue, pathology = cell, model = model, ce = terms, n_subjects = nrow(d), regression = NA,
                                    odds_ratio_per_pct = NA, ci_low = NA, ci_high = NA, p_value = NA, status = "fit_failed"))
  # A CE with no variation (e.g. everyone at 0%) or one that duplicates another gets no coefficient: report it as not estimable.
  co <- tryCatch(coef(summary(m)), error = function(e) NULL)
  ok <- if (is.null(co)) rep(FALSE, length(terms)) else terms %in% rownames(co)
  b <- se <- rep(NA_real_, length(terms))
  if (any(ok)) { b[ok] <- co[terms[ok], 1]; se[ok] <- co[terms[ok], 2] }
  data.frame(tissue = tissue, pathology = cell, model = model, ce = terms, n_subjects = nrow(d),
             regression = if (two) paste0("logistic: ", paste(levels(d$grade), collapse = " vs ")) else "ordinal",
             odds_ratio_per_pct = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
             p_value = 2 * pnorm(-abs(b / se)), status = ifelse(ok & is.finite(se), "ok", "not_estimable"))
}

res <- list(); counts <- list(); dsets <- list()
for (cell in c("neuronal", "glial")) {
  gcol <- paste0("ptdp43_grade_", cell)
  for (tissue in sort(unique(x$tissue))) {
    d <- x[x$tissue == tissue & x[[gcol]] %in% grades, ]
    if (!nrow(d)) next
    # One sample per subject: drop subjects whose samples disagree on grade; else keep the sample with most CEs measured.
    bad <- tapply(d[[gcol]], d$subject_id, function(v) length(unique(v)) > 1)
    d <- d[!bad[d$subject_id], ]
    d <- d[order(d$subject_id, -rowSums(!is.na(d[ces])), d$sample_id), ]
    d <- d[!duplicated(d$subject_id), ]
    d$grade <- factor(d[[gcol]], levels = grades, ordered = TRUE)
    d$grade <- droplevels(d$grade)
    dsets[[paste(tissue, cell)]] <- d
    counts[[length(counts) + 1]] <- data.frame(tissue = tissue, pathology = cell, t(as.matrix(table(factor(d[[gcol]], levels = grades)))))

    # FILTER (off): usable <- ces[sapply(ces, function(g) sum(!is.na(d[[g]])) >= MIN_N && sum(d[[g]] > 0, na.rm = TRUE) >= MIN_NZ)]
    usable <- ces[sapply(ces, function(g) sum(!is.na(d[[g]])) > 0)]   # no filter: any CE with at least one value
    if (nlevels(d$grade) < 2) next
    for (g in ces) {   # each CE alone
      dd <- d[!is.na(d[[g]]), ]
      if (!(g %in% usable) || nlevels(droplevels(dd$grade)) < 2) {
        res[[length(res) + 1]] <- data.frame(tissue = tissue, pathology = cell, model = "single", ce = g, n_subjects = nrow(dd), regression = NA,
          odds_ratio_per_pct = NA, ci_low = NA, ci_high = NA, p_value = NA, status = "no_values_or_one_grade")
        next }
      dd$grade <- droplevels(dd$grade)
      res[[length(res) + 1]] <- fit_one(dd, g, tissue, cell, "single")
    }
    if (length(usable) >= 2) {   # all usable CEs together, complete cases only
      dd <- d[complete.cases(d[usable]), ]; dd$grade <- droplevels(dd$grade)
      # FILTER (off): if (nrow(dd) >= MIN_N && nlevels(dd$grade) >= 2) res[[length(res) + 1]] <- fit_one(dd, usable, tissue, cell, "all_together")
      if (nrow(dd) > 0 && nlevels(dd$grade) >= 2) res[[length(res) + 1]] <- fit_one(dd, usable, tissue, cell, "all_together")
    }
  }
}
res <- do.call(rbind, res); res$ce_coordinates <- coords[res$ce]
counts <- do.call(rbind, counts)
wt <- function(df, f) write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
wt(res, file.path(OUT, "CE_regression_results_all_tissues.tsv"))
wt(counts, file.path(OUT, "CE_regression_subject_counts_all_tissues.tsv"))

# ---- one folder per tissue: its tables + plots
fmt <- function(r) if (nrow(r) && r$status[1] == "ok") sprintf("OR %.2f, p = %.2g, n = %d", r$odds_ratio_per_pct[1], r$p_value[1], r$n_subjects[1]) else "not fit"
for (tissue in sort(unique(c(res$tissue, counts$tissue)))) {
  tdir <- file.path(OUT, tissue); dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
  wt(res[res$tissue == tissue, ], file.path(tdir, "CE_regression_results.tsv"))
  wt(counts[counts$tissue == tissue, ], file.path(tdir, "CE_regression_subject_counts.tsv"))
  for (cell in c("neuronal", "glial")) {
    d <- dsets[[paste(tissue, cell)]]; if (is.null(d)) next
    # Plot 1: CE usage % by pTDP-43 grade, one panel per CE (box + each person as a dot), single-CE model stats in the title.
    png(file.path(tdir, paste0("CE_usage_by_grade_", cell, ".png")), width = 1000 * length(ces) / 2, height = 1000, res = 150)
    par(mfrow = c(2, ceiling(length(ces) / 2)), mar = c(4, 4, 4, 1), oma = c(0, 0, 2, 0))
    for (g in ces) {
      v <- d[[g]]   # CE usage %
      grp <- factor(d[[paste0("ptdp43_grade_", cell)]], levels = grades)
      r <- res[res$tissue == tissue & res$pathology == cell & res$model == "single" & res$ce == g, ]
      if (all(is.na(v))) { plot.new(); title(main = paste0(g, "\nno values")); next }
      boxplot(v ~ grp, outline = FALSE, col = "grey90", border = "grey40", xlab = paste(cell, "pTDP-43"), ylab = "CE usage (%)",
              ylim = range(v, na.rm = TRUE), main = paste0(g, "\n", fmt(r)), cex.main = 0.9)
      ok <- !is.na(v); stripchart(v[ok] ~ grp[ok], vertical = TRUE, method = "jitter", jitter = 0.15, pch = 16,
                                  col = adjustcolor("#2a6fdb", 0.6), add = TRUE, cex = 0.7)
    }
    mtext(paste(tissue, "|", cell, "pTDP-43 | one dot = one person"), outer = TRUE, font = 2)
    dev.off()
    # Plot 2: odds ratio per 1% usage with 95% CI, single vs all-together models.
    r <- res[res$tissue == tissue & res$pathology == cell & res$status == "ok" & is.finite(res$ci_low) & is.finite(res$ci_high), ]
    if (!nrow(r)) next
    r <- r[order(r$ce, r$model), ]; yy <- rev(seq_len(nrow(r)))
    png(file.path(tdir, paste0("odds_ratios_", cell, ".png")), width = 1200, height = 250 + 90 * nrow(r), res = 150)
    par(mar = c(4, 12, 3, 1))
    xl <- range(c(r$ci_low, r$ci_high, 1)); 
    plot(r$odds_ratio_per_pct, yy, log = "x", xlim = xl, ylim = c(0.5, nrow(r) + 0.5), yaxt = "n", pch = ifelse(r$model == "single", 16, 17),
         col = ifelse(r$p_value < 0.05, "#c0392b", "grey30"), xlab = "Odds ratio per +1% CE usage (log scale)", ylab = "",
         main = paste(tissue, "|", cell, "pTDP-43"))
    segments(r$ci_low, yy, r$ci_high, yy, col = ifelse(r$p_value < 0.05, "#c0392b", "grey30"))
    abline(v = 1, lty = 2)
    axis(2, at = yy, labels = paste0(r$ce, ifelse(r$model == "single", " (alone)", " (together)")), las = 1, cex.axis = 0.8)
    legend("bottomright", c("alone", "together", "p < 0.05"), pch = c(16, 17, 15), col = c("grey30", "grey30", "#c0392b"), bty = "n", cex = 0.7)
    dev.off()
  }
}
message("Wrote results to ", OUT, " (one folder per tissue)")
print(res[c("tissue", "pathology", "model", "ce", "n_subjects", "odds_ratio_per_pct", "p_value", "status")], digits = 3, row.names = FALSE)
CE_REGRESSION
