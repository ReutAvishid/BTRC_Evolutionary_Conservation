#!/usr/bin/env python3
"""Reconcile conservation metrics using the frozen locus/branch decisions."""
import pandas as pd
import numpy as np
from pathlib import Path
import json
P=Path('conservation_final')
def load(f): return pd.read_csv(f)
def out(d,f): d.to_csv(P/f,index=False,encoding='utf-8-sig')
K='sequence_key'
a=load('fragment_rescue/BTRC_455_model_coverage_audit.csv')
m=load('gene_species_reconciliation/structure_897_membership_reconciliation.csv')
st=load('fragment_rescue/core_654_stability_audit.csv').set_index('candidate_id')
al=load('pocket30_alignment/BTRC_30_residue_alignment_455.csv')
sites=list(al.columns[6:36]); five=['R410','R431','G432','A434','L472']; other=[s for s in sites if s not in five]
ref=al[al[K].isna()].iloc[0]; al=al[al[K].notna()].copy()
assert len(a)==len(al)==455 and len(m)==897 and len(sites)==30
assert set(a[K])==set(al[K])==set(m[K])
props=load('physchem/amino_acid_property_definitions.csv').set_index('aa')
m['unchanged_augmented']=m.tree_representative.map(st.unchanged).eq(True)
m['stable_link']=m.stable_preferred_trees.eq(True)&m.unchanged_augmented
m['reference_member']=m.reconciliation_status.fillna('').str.startswith('REFERENCE_')
mg=m.groupby(K).agg(all_members_stable=('stable_link','all'),reference_anchor=('reference_member','any'),all_exact_full=('tree_representative_exact_full_sequence',lambda x:x.eq(True).all()),taxa=('taxid','nunique'))
a=a.merge(mg,on=K,validate='one_to_one').merge(al[[K]+sites+['gaps','unknown']],on=K,validate='one_to_one')
a['strict_mapping']=a.mapping_agree_of_30.eq(30)&a.previous_mapping_QC.eq('CORE_23_agree')&a.gaps.eq(0)&a.unknown.eq(0)
linked=a.coverage_cohort.eq('PREVIOUS_LOCUS_LINKED')&a.all_members_stable&~a.reference_anchor
fragment=a.coverage_cohort.eq('NEW_BRANCH_SENSITIVITY')&a.new_strict_domain_QC.eq(True)&a.new_stable_branch.eq(True)&~a.reference_anchor
a['exclusive_evidence']=np.select([a.reference_anchor,linked&a.evidence_tier.eq('EXTERNAL_CORROBORATED_BTRC_CANDIDATE'),linked&a.evidence_tier.eq('SUPPORTED_PARALOG_TO_BTRC'),linked,fragment],['REFERENCE_ANCHOR','PRIMARY_BTRC','PRIMARY_FBXW11','STABLE_LINKED_OTHER','FRAGMENT_SENSITIVITY'],default='REVIEW_OR_UNSTABLE')
for label,subset in [('30',sites),('5',five),('25',other)]:
 for prop in ['exact','chemical_class','charge_class','polarity_class']:
  z=pd.DataFrame({s:a[s].eq(ref[s]) if prop=='exact' else a[s].map(props[prop]).eq(props.loc[ref[s],prop]) for s in subset})
  a[f'{prop}_{label}_pct']=z.mean(axis=1)*100
a['exact_5_minus_25_pp']=a.exact_5_pct-a.exact_25_pct
a['chemical_5_minus_25_pp']=a.chemical_class_5_pct-a.chemical_class_25_pct
t=load('tmresults/TM_align_integrated_models.csv')
g=load('georesults/geometry_integrated_models.csv')
a=a.merge(t[[K,'TM_reference','domain_RMSD_A','prior_local_pocket_RMSD70_A','new_domainfit_pocket_RMSD_70_A','new_n_70','status']].rename(columns={'status':'tm_status'}),on=K,validate='one_to_one')
a=a.merge(g[[K,'free_Jaccard','free_volume_ratio','status','n_mapped_ge70']].rename(columns={'status':'roi_status'}),on=K,validate='one_to_one')
l=load(P/'local_geometry_30_5_25_by_model.csv')
geo=[c for c in l if c.endswith('_A')]
for threshold in [70,90]:
 a=a.merge(l[l.threshold.eq(threshold)][[K,'full30']+geo].rename(columns={c:f'{c}_p{threshold}' for c in ['full30']+geo}),on=K,validate='one_to_one')
 a[f'5_minus_25_RMSD_p{threshold}']=a[f'Simonetta5_RMSD_same30fit_A_p{threshold}']-a[f'Other25_RMSD_same30fit_A_p{threshold}']
a.loc[~a.tm_status.eq('PASS'),['TM_reference','domain_RMSD_A']]=np.nan
a.loc[~(a.tm_status.eq('PASS')&a.new_n_70.eq(23)),['prior_local_pocket_RMSD70_A','new_domainfit_pocket_RMSD_70_A']]=np.nan
a.loc[~(a.roi_status.eq('PASS')&a.n_mapped_ge70.eq(23)),['free_Jaccard','free_volume_ratio']]=np.nan
groups={'PRIMARY_BTRC':a.exclusive_evidence.eq('PRIMARY_BTRC'),'PRIMARY_FBXW11':a.exclusive_evidence.eq('PRIMARY_FBXW11')}
groups.update({key+'_EXACT_LINK':mask&a.all_exact_full for key,mask in list(groups.items())})
for branch,name in [('BTRC_SIDE','BTRC'),('FBXW11_SIDE','FBXW11'),('OUTSIDE','OUTSIDE')]:
 for cohort,mask in [('STABLE_LINKED',linked),('FRAGMENT_ONLY',fragment),('AUGMENTED_BRANCH',linked|fragment)]:
  groups[cohort+'_'+name]=mask&a.branch.eq(branch)
for group in ['A','B','C','D','A+B']:
 groups['ORIGINAL_'+group]=a.original_study_group.eq(group)&~a.reference_anchor
groups['REVIEW_OR_UNSTABLE']=a.exclusive_evidence.eq('REVIEW_OR_UNSTABLE')
metrics=[c for c in a if c.endswith('_pct') and c!='identity_pct_all30']+['exact_5_minus_25_pp','chemical_5_minus_25_pp','TM_reference','domain_RMSD_A','prior_local_pocket_RMSD70_A','new_domainfit_pocket_RMSD_70_A','free_Jaccard','free_volume_ratio']+[c for c in a if c.endswith(('_p70','_p90')) and not c.startswith('full30')]
def stats(s):
 s=pd.to_numeric(s,errors='coerce').dropna()
 return dict(n=len(s),mean=s.mean(),median=s.median(),q1=s.quantile(.25),q3=s.quantile(.75),minimum=s.min(),maximum=s.max())
sitegeo=load(P/'local_geometry_30_site_displacements70.csv')
siteaudit=load('simonetta5_analysis/Simonetta_30_mapping_audit.csv')
sub=load('subresults/fixed_local_geometry.csv')
ctrl=load('controlresults/paired_model_effects.csv')
summary=[];counts=[];res=[];ss=[];cs=[];assign=[]
for name,mask in groups.items():
 x=a[mask&a.strict_mapping]; ids=set(x[K])
 counts.append(dict(group=name,before_QC=int(mask.sum()),strict_mapping=len(x),full30_p70=int(x.full30_p70.sum()),full30_p90=int(x.full30_p90.sum())))
 assign.extend(dict(group=name,sequence_key=k,strict_mapping=q) for k,q in a.loc[mask,[K,'strict_mapping']].itertuples(index=False,name=None))
 for metric in metrics: summary.append(dict(group=name,metric=metric,**stats(x[metric])))
 for site in sites:
  v=x[site]; p=props.loc[ref[site]]; d=sitegeo[(sitegeo.reference_label.eq(site))&sitegeo[K].isin(ids)]
  res.append(dict(group=name,site=site,site_set='Simonetta_5' if site in five else 'Other_25',n=len(v),identical_pct=100*v.eq(ref[site]).mean(),chemical_pct=100*v.map(props.chemical_class).eq(p.chemical_class).mean(),charge_pct=100*v.map(props.charge_class).eq(p.charge_class).mean(),polarity_pct=100*v.map(props.polarity_class).eq(p.polarity_class).mean(),observed_aa_counts=json.dumps(v.value_counts().to_dict()),geometry_n=len(d),median_displacement_A=d.displacement_after_30fit_A.median()))
 for (pocket,spacing),d in sub[sub[K].isin(ids)&sub.mapping_coverage.eq(1)&sub.lining_plddt_ge70_fraction.eq(1)].groupby(['ref_pocket','spacing_A']):
  for metric in ['fixed_free_Jaccard','fixed_volume_ratio','lining_identity','lining_chemical_class']: ss.append(dict(group=name,pocket=pocket,spacing_A=spacing,metric=metric,**stats(d[metric])))
 for (pocket,spacing,metric),d in ctrl[ctrl[K].isin(ids)&ctrl.all_lining_QC.eq(True)].groupby(['target_pocket','spacing_A','metric']):
  d=d.dropna(subset=['target','control_mean','delta'])
  cs.append(dict(group=name,pocket=pocket,spacing_A=spacing,metric=metric,median_target=d.target.median(),median_control=d.control_mean.median(),positive_pct=d.delta.gt(0).mean()*100,**stats(d.delta)))
out(a,'model_metrics_455.csv');out(pd.DataFrame(assign),'group_assignments.csv');out(pd.DataFrame(counts),'group_QC.csv');out(pd.DataFrame(summary),'group_metric_summary.csv');out(pd.DataFrame(res),'per_residue_summary.csv');out(pd.DataFrame(ss),'subpocket_summary.csv');out(pd.DataFrame(cs),'matched_control_summary.csv')
# Species-matched descriptive pairs: only pure primary models and valid linked memberships.
b=m.merge(a[[K,'exclusive_evidence','strict_mapping']+metrics],on=K,validate='many_to_one')
b=b[b.strict_mapping&b.exclusive_evidence.isin(['PRIMARY_BTRC','PRIMARY_FBXW11'])&b.stable_link].drop_duplicates(['taxid',K])
paired=[]
for taxid,d in b.groupby('taxid'):
 if set(d.exclusive_evidence)!= {'PRIMARY_BTRC','PRIMARY_FBXW11'}:continue
 u=d[d.exclusive_evidence.eq('PRIMARY_BTRC')];v=d[d.exclusive_evidence.eq('PRIMARY_FBXW11')]
 for met in metrics:
  uu=u[met].dropna();vv=v[met].dropna()
  if len(uu) and len(vv):paired.append(dict(taxid=taxid,species=d.species.iloc[0],metric=met,n_BTRC=len(uu),n_FBXW11=len(vv),BTRC_model_keys=';'.join(u[K]),FBXW11_model_keys=';'.join(v[K]),BTRC_median=uu.median(),FBXW11_median=vv.median(),BTRC_minus_FBXW11=uu.median()-vv.median()))
out(pd.DataFrame(paired,columns=['taxid','species','metric','n_BTRC','n_FBXW11','BTRC_model_keys','FBXW11_model_keys','BTRC_median','FBXW11_median','BTRC_minus_FBXW11']),'taxon_matched_descriptive.csv')
print(pd.DataFrame(counts).to_string(index=False))
print('Common taxa',len({r['taxid'] for r in paired}))
