from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import binomtest,spearmanr
import xml.etree.ElementTree as ET
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import hashlib, json
ROOT=Path(__file__).resolve().parent.parent
OUT=Path(__file__).resolve().parent
K='sequence_key'
sources=[]
def read(p):
 sources.append(p)
 return pd.read_csv(ROOT/p,low_memory=False)
def save(d,name): d.to_csv(OUT/name,index=False,encoding='utf-8-sig')
def uniq(d): assert d[K].is_unique;return d
a=uniq(read('digestive_overlay/123_models_with_digestive_overlay.csv'))
v=uniq(read('distant_species/455_models_distance_screen.csv'))
m=read('distant_species/897_memberships_distant_audit.csv')
p=uniq(read('pocket30_properties/target_models_455_complete.csv'))
assert len(a)==123 and len(v)==455 and len(m)==897 and set(a[K])<=set(v[K])
assert a.strict_mapping.all()
ref=read('pocket30_main/reference_30_contact_definition.csv')
sites=ref.label.tolist(); assert len(sites)==30
# Orders for vertebrates, phyla for other animals. Keep ambiguous multi-clade models
# in descriptive statistics, but exclude from approximate block inference.
taxonomy={}
for f in sorted((ROOT/'gene_tree_v2').glob('taxonomy_*.xml')):
 sources.append(str(f.relative_to(ROOT)))
 for t in ET.parse(f).getroot().findall('Taxon'):
  lineage=t.findall('LineageEx/Taxon')+[t]
  taxonomy[t.findtext('TaxId')]={x.findtext('Rank'):x.findtext('ScientificName') for x in lineage}
def getblock(r):
 tax=taxonomy.get(str(r.taxid).split('.')[0],{})
 if r.taxonomic_group=='Vertebrata':
  return 'V:'+tax['order'] if 'order' in tax else None
 return 'N:'+str(r.taxonomic_group) if pd.notna(r.taxonomic_group) and r.taxonomic_group not in ['Unknown','Other','Unclassified'] else None
m['block']=m.apply(getblock,axis=1)
def concat(s): return '; '.join(sorted(set(s.dropna().astype(str))))
meta=m.groupby(K).agg(species_all=('species',concat),protein_names=('protein_name',concat),taxids=('taxid',concat),locus_groups=('locus_group',concat),tree_tips=('placement_tip',concat),distance_scopes=('distance_scope',concat),taxonomic_blocks=('block',concat),block_missing=('block',lambda s:s.isna().any()),n_blocks=('block','nunique')).reset_index()
meta['block']=meta.taxonomic_blocks.where((meta.n_blocks==1)&~meta.block_missing)
exact=m[(m.distance_scope=='EXACT_REP_SEQUENCE') & m.aug_d_BTRC.notna()].groupby(K).agg(exact_tip_n=('placement_tip','nunique'),exact_tip=('placement_tip',concat),exact_distance=('aug_d_BTRC','median')).reset_index()
exact.loc[exact.exact_tip_n!=1,'exact_distance']=np.nan
master=v.merge(p[[K]+[c for c in p if c not in v]],on=K,validate='1:1').merge(meta,on=K,validate='1:1').merge(exact,on=K,how='left',validate='1:1').merge(a[[K,'research_group','digestive_state','anatomical_comparison','anatomy_source']],on=K,how='left',validate='1:1')
master['included_primary_or_sensitivity']=master.research_group.notna()
master['analysis_status']=master.research_group.fillna('NOT_IN_123')
master.loc[master.final_model_class.eq('PRIMARY_FBXW11'),'analysis_status']='FBXW11_COMPARATOR'
master['inclusion_reason']=np.select([master.research_group.notna(),master.final_model_class.eq('PRIMARY_FBXW11'),~master.strict_mapping],['Selected evidence stratum; strict mapping','Separate paralog comparison','Strict residue mapping failed'],default='Not selected under current orthology/evidence criteria; see final_model_class')
save(master,'master_455_models.csv')
sel=master[master.included_primary_or_sensitivity].copy()
assert len(sel)==123
save(sel,'final_123_models.csv')
save(m.merge(master[[K,'analysis_status','inclusion_reason']],on=K,validate='m:1'),'membership_897_audit.csv')
groups={g:sel[sel.research_group.eq(g)] for g in ['CORE_BTRC','EXTENDED_BTRC','EXTERNAL_FAMILY','TOPOLOGY_ONLY_FAMILY']}
groups['BTRC_CORE_PLUS_EXTENDED']=sel[sel.research_group.isin(['CORE_BTRC','EXTENDED_BTRC'])]
groups['FAMILY_ALL']=sel[sel.research_group.isin(['EXTERNAL_FAMILY','TOPOLOGY_ONLY_FAMILY'])]
groups['ALL_123_DESCRIPTIVE']=sel
groups['FBXW11_COMPARATOR']=master[master.analysis_status.eq('FBXW11_COMPARATOR') & master.strict_mapping]
metrics=['identity_pct','chemical_class_pct','charge_class_pct','polarity_class_pct','hydropathy_KD_absdelta','residue_volume_A3_absdelta','user30_RMSD','user30_free_Jaccard','user30_free_volume_ratio','SASA_ratio','TM_reference','domain_RMSD_A']
rows=[]
for name,g in groups.items():
 for metric in metrics:
  x=g[metric].dropna()
  rows.append(dict(group=name,metric=metric,n=len(x),mean=x.mean(),median=x.median(),q25=x.quantile(.25),q75=x.quantile(.75),min=x.min(),max=x.max()))
save(pd.DataFrame(rows),'group_descriptive_statistics.csv')
# Matched control pairs; positive delta always denotes greater target conservation.
props=read('pocket30_properties/matched_properties_by_model.csv')
props=props[props['mode'].eq('DUAL_AGREE')].copy()
props=props[props.metric.isin(['identity_pct','chemical_class_pct','charge_class_pct','polarity_class_pct','hydropathy_KD_absdelta','residue_volume_A3_absdelta'])]
props['delta']=np.where(props.metric.str.endswith('absdelta'),props.controls_mean-props.target,props.target-props.controls_mean)
pairs=props[[K,'metric','target','controls_mean','delta']]
geo=read('pocket30_main/matched_geometry_by_model.csv')
sasa=read('pocket30_properties/matched_SASA_by_model.csv')
def pairframe(d,metric,t,c,lower=False):
 z=d[[K,t,c]].rename(columns={t:'target',c:'controls_mean'}).copy()
 z['metric']=metric; z['delta']=(z.controls_mean-z.target) if lower else (z.target-z.controls_mean)
 return z
for th in [70,90]:
 q=geo[(geo.spacing_A==1)&(geo.threshold==th)]
 pairs=pd.concat([pairs,pairframe(q,f'Jaccard_1A_p{th}','target_Jaccard','control_Jaccard'),pairframe(q,f'free_volume_abslog_p{th}','target_volume_closeness','control_volume_closeness',True),pairframe(sasa[sasa.threshold.eq(th)],f'SASA_abslog_p{th}','target_abs_log_ratio','control_abs_log_ratio',True)],ignore_index=True)
# Contact split, reference peptide heavy-atom distance < or = cutoff. Positive means noncontact better.
cs=read('pocket30_main/contact_split_sequence_by_model.csv')
cg=read('pocket30_main/contact_split_geometry_by_model.csv')
for cutoff in [4,4.5,5]:
 for metric in ['identity','chemical_class']:
  z=cs[(cs.cutoff_A==cutoff)&(cs.metric==metric)].pivot(index=K,columns='site_set',values='value').reset_index()
  pairs=pd.concat([pairs,pairframe(z,f'noncontact_vs_contact_{metric}_{cutoff}A','other','contact')],ignore_index=True)
 z=cg[(cg.contact_cutoff_A==cutoff)&cg.all30_p70].pivot(index=K,columns='site_set',values='RMSD_same30fit_A').reset_index()
 pairs=pd.concat([pairs,pairframe(z,f'noncontact_vs_contact_RMSD_{cutoff}A','other','contact',True)],ignore_index=True)
assert not pairs.duplicated([K,'metric']).any()
pairs=pairs.merge(master[[K,'analysis_status','block']],on=K,validate='m:1')
save(pairs,'matched_pairs_all_models.csv')
wide=pairs.pivot(index=K,columns='metric',values=['target','controls_mean','delta'])
wide.columns=['paired_'+metric+'_'+field for field,metric in wide.columns]
master=master.merge(wide.reset_index(),on=K,how='left',validate='1:1')
save(master,'master_455_models.csv')
save(master[master.included_primary_or_sensitivity],'final_123_models.csv')
save(read('orthology_final/final_654_locus_ledger.csv'),'locus_654_audit.csv')
save(read('orthology_final/final_BTRC_study_population.csv'),'BTRC_loci_study_population.csv')
save(read('distant_species/84_family_loci_two_evidence_tiers.csv'),'distant_84_family_loci.csv')
# Block median sign test: approximate taxonomy-based sensitivity, not full phylogenetic model.
# Holm adjustment across two primary outcomes in core; all other tests exploratory.
out=[]; blocks=[]
for name,g in groups.items():
 for metric,q in pairs[pairs[K].isin(g[K])].groupby('metric'):
  q=q.dropna(subset=['target','controls_mean','delta'])
  if q.empty: continue
  d=q.delta.to_numpy(); bm=q.dropna(subset=['block']).groupby('block').delta.median()
  for b,y in bm.items(): blocks.append(dict(group=name,metric=metric,block=b,median_delta=y,n_models=int((q.block==b).sum())))
  tol=1e-8; bp=int((bm>tol).sum()); bn=int((bm<-tol).sum())
  out.append(dict(group=name,metric=metric,n_pairs=len(q),target_median=q.target.median(),control_median=q.controls_mean.median(),mean_delta=q.delta.mean(),median_delta=q.delta.median(),positive=int((d>tol).sum()),ties=int((abs(d)<=tol).sum()),negative=int((d<-tol).sum()),n_models_with_block=q.block.notna().sum(),n_blocks=len(bm),block_median_delta=bm.median(),block_positive=bp,block_ties=len(bm)-bp-bn,block_negative=bn,block_sign_p=binomtest(bp,bp+bn,.5).pvalue if bp+bn else np.nan))
stats=pd.DataFrame(out)
stats['primary_Holm_p']=np.nan
ix=stats.index[(stats.group=='CORE_BTRC') & stats.metric.isin(['identity_pct','Jaccard_1A_p70'])]
vals=stats.loc[ix,'block_sign_p'].sort_values()
if len(vals)==2 and vals.notna().all(): stats.loc[vals.index,'primary_Holm_p']=np.minimum(1,np.maximum.accumulate(vals.to_numpy()*np.array([2,1])))
save(stats,'paired_control_and_contact_statistics.csv');save(pd.DataFrame(blocks),'taxonomy_block_medians.csv')
# Exact representative sequences, collapse identical tips. Spearman descriptive only.
dist=[]
for name,g in groups.items():
 for metric in ['identity_pct','user30_RMSD','user30_free_volume_ratio','user30_free_Jaccard']:
  x=g.dropna(subset=['exact_distance',metric]).groupby('exact_tip').agg(distance=('exact_distance','median'),value=(metric,'median'))
  rho=spearmanr(x.distance,x.value).statistic if len(x)>=3 and x.distance.nunique()>1 and x.value.nunique()>1 else np.nan
  dist.append(dict(group=name,metric=metric,n_models=g.dropna(subset=['exact_distance',metric]).shape[0],n_exact_tips=len(x),spearman_rho=rho))
save(pd.DataFrame(dist),'distance_exact_tip_descriptive.csv')
# Per-residue counts and explicit substitutions.
rr=[];sub=[]
for name,g in groups.items():
 for s in sites:
  valid=g[s].isin(list('ACDEFGHIKLMNPQRSTVWY'))
  rr.append(dict(group=name,residue=s,n_valid=int(valid.sum()),n_identical=int((g[s]==s[0]).sum()),identity_pct=100*(g[s]==s[0]).sum()/valid.sum() if valid.any() else np.nan))
  if name in ['CORE_BTRC','EXTENDED_BTRC','EXTERNAL_FAMILY','TOPOLOGY_ONLY_FAMILY']:
   for _,r in g[valid&(g[s]!=s[0])].iterrows(): sub.append(dict(group=name,accession=r.model_accession,species=r.species_all,residue=s,observed=r[s],strict_structure_QC70=r.strict_structure_QC70))
save(pd.DataFrame(rr),'per_residue_conservation.csv');save(pd.DataFrame(sub,columns=['group','accession','species','residue','observed','strict_structure_QC70']),'substitutions_123.csv')
# Historical scores and paralog sensitivity remain separately labelled.
hist=read('pocket30_properties/historical_ConSurf_region_summary.csv');save(hist,'historical_ConSurf_not_reclassified.csv')
fb=read('pocket30_properties/FBXW11_reference_matched_by_model.csv')
fb=fb[fb[K].isin(groups['FBXW11_COMPARATOR'][K])]
save(fb,'FBXW11_native_reference_pairs.csv')
save(read('pocket30_main/reference_regions.csv'),'reference_regions_and_controls.csv');save(ref,'reference_contact_definition.csv')
# Main figures with paired metrics comparable per model and sample counts.
names=list(groups)[:4]+['FBXW11_COMPARATOR']; labels=['Core BTRC','Extended BTRC','External family','Topology-only family','FBXW11']
fig,ax=plt.subplots(1,2,figsize=(12,5.8))
for axy,metric,title in zip(ax,['identity_pct','Jaccard_1A_p70'],['Pocket identity vs matched controls','Free-space overlap vs matched controls']):
 for i,(name,label) in enumerate(zip(names,labels)):
  q=pairs[(pairs.metric==metric)&pairs[K].isin(groups[name][K])].dropna(subset=['delta'])
  y=q.delta.to_numpy(); jitter=np.linspace(-.14,.14,len(y))
  axy.scatter(np.full(len(y),i)+jitter,y,s=11,alpha=.55,color='#347c91')
  if len(y): axy.plot([i-.23,i+.23],[np.median(y)]*2,color='#c45d35',lw=3)
 axy.axhline(0,color='#888',lw=1);axy.set_xticks(range(len(labels)),labels,rotation=28,ha='right');axy.set_title(title);axy.set_ylabel('Target − controls (percentage points)' if metric=='identity_pct' else 'Target − controls (Jaccard)')
fig.tight_layout();fig.savefig(OUT/'Figure_matched_controls.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(11,4.6))
for name,label in zip(names,labels):
 g=groups[name].dropna(subset=['exact_distance']); g=g.groupby('exact_tip',as_index=False).agg(exact_distance=('exact_distance','median'),user30_RMSD=('user30_RMSD','median'),user30_free_volume_ratio=('user30_free_volume_ratio','median'))
 for axy,metric in zip(ax,['user30_RMSD','user30_free_volume_ratio']): axy.scatter(g.exact_distance,g[metric],s=20,alpha=.7,label=label)
ax[0].set_ylabel('30-site local CA RMSD (Å)');ax[1].set_ylabel('Free-volume ratio to reference');ax[1].axhline(1,color='gray',lw=1)
for axy in ax: axy.set_xlabel('Exact tree-tip distance to human BTRC')
ax[0].legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'Figure_distance.png',dpi=180);plt.close(fig)
# QC and hashes
qc={'models':len(master),'memberships':len(m),'selected':len(sel),'selected_identity_100':int(sel.identity_pct.eq(100).sum()),'selected_structure_QC70':int(sel.strict_structure_QC70.sum()),'group_counts':sel.research_group.value_counts().to_dict(),'block_coverage':sel.groupby('research_group').block.count().to_dict(),'source_sha256':{f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in sorted(set(sources))}}
(OUT/'QC.json').write_text(json.dumps(qc,indent=2))
print(json.dumps({k:v for k,v in qc.items() if k!='source_sha256'},indent=2))
