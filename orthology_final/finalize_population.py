"""Freeze evidence-stratified cohorts: no pocket outcome used to select orthologs."""
import pandas as pd,numpy as np
from pathlib import Path
P=Path('orthology_final')
def read(f):return pd.read_csv(f,low_memory=False)
def save(d,f):d.to_csv(P/f,index=False,encoding='utf-8-sig')
R=read('orthology_locus_corrected/revised_654_locus_classification.csv')
O=read(P/'39_mrca_node_audit.csv');T=read(P/'sensitivity_candidate_tree_audit.csv')
R['final_locus_class']='OTHER_OR_UNRESOLVED'
primary=R.reconciliation_status.isin(['EXTERNAL_CORROBORATED_BTRC_CANDIDATE','LOCUS_EXTERNALLY_CORROBORATED_BTRC_CANDIDATE'])
R.loc[primary,'final_locus_class']='CORE_EXTERNAL_SUPPORTED'
R.loc[R.reconciliation_status.eq('SUPPORTED_PARALOG_TO_BTRC'),'final_locus_class']='PARALOG_SUPPORTED'
R.loc[R.reconciliation_status.eq('FBXW11_PARALOG_CANDIDATE'),'final_locus_class']='PARALOG_CANDIDATE'
R.loc[R.reconciliation_status.str.startswith('REFERENCE_'),'final_locus_class']='REFERENCE_ANCHOR'
x=R[R.reconciliation_status.eq('REVIEW_BTRC_LOCUS_DUPLICATION_CONFLICT')]
a=O.groupby('candidate_id').agg(original_trees=('method','size'),original_overlap_trees=('n_overlap',lambda s:(s>0).sum()),candidate_own_taxid_overlap=('candidate_taxid_overlap','any'),human_overlap=('anchor_taxid_overlap','any')).reset_index()
for mask in ['CATTLE_ONLY','CATTLE_FERRET','ALL_FOUR']:
 s=T[(T.analysis=='FIXED_TOPOLOGY_MASK')&(T['mask']==mask)].groupby('candidate_id').agg(n=('method','size'),stable=('side',lambda s:s.eq('BTRC_SIDE').all()),overlap_trees=('n_overlap',lambda s:(s>0).sum())).add_prefix(mask+'_fixed_').reset_index()
 a=a.merge(s,on='candidate_id',validate='one_to_one')
for mask in ['CATTLE_FERRET','ALL_FOUR']:
 s=T[(T.analysis=='REESTIMATED_FASTTREE')&(T['mask']==mask)].groupby('candidate_id').agg(n=('method','size'),stable=('side',lambda s:s.eq('BTRC_SIDE').all()),overlap_trees=('n_overlap',lambda s:(s>0).sum())).add_prefix(mask+'_new_').reset_index()
 a=a.merge(s,on='candidate_id',how='left',validate='one_to_one')
a=x.merge(a,on='candidate_id',validate='one_to_one')
assert len(a)==39 and a.original_trees.eq(6).all()
# The bat genomic locus remains unresolved. Keep these separately even if masking removes all flags.
# Exclusion of an annotation for sensitivity is not proof that the locus is duplicated or identical.
ok=a.ALL_FOUR_fixed_n.eq(6)&a.ALL_FOUR_fixed_stable&a.ALL_FOUR_fixed_overlap_trees.eq(0)&~a.candidate_own_taxid_overlap&~a.human_overlap
# If any reestimated tree conflicts, do not include that candidate in expanded BTRC set.
if 'ALL_FOUR_new_n' in a:
 ok=ok&(~a.ALL_FOUR_new_n.fillna(0).gt(0)|(a.ALL_FOUR_new_stable.eq(True)&a.ALL_FOUR_new_overlap_trees.eq(0)))
a['final_locus_class']=np.where(ok,'EXTENDED_EXTERNAL_SUPPORTED_SOURCE_CONFLICT','REVIEW_REMAINS')
R.loc[R.candidate_id.isin(a.loc[ok,'candidate_id']),'final_locus_class']='EXTENDED_EXTERNAL_SUPPORTED_SOURCE_CONFLICT'
R.loc[R.candidate_id.isin(a.loc[~ok,'candidate_id']),'final_locus_class']='REVIEW_REMAINS'
# Mark four problematic records separately, rather than merge/delete loci.
R.loc[R.candidate_id.isin(['BTRC_00303','BTRC_02617','BTRC_02599','BTRC_02618']),'final_locus_class']='SOURCE_CONFOUNDED_OVERLAP_RECORD'
save(a,'39_locus_adjudication.csv')
save(R,'final_654_locus_ledger.csv')
core='CORE_EXTERNAL_SUPPORTED'; ext='EXTENDED_EXTERNAL_SUPPORTED_SOURCE_CONFLICT'
population=R[R.final_locus_class.isin([core,ext])].copy()
save(population,'final_BTRC_study_population.csv')
save(population[population.final_locus_class.eq(core)],'core_BTRC_loci.csv')
save(population[population.final_locus_class.eq(ext)],'extended_BTRC_loci.csv')
assert population.taxid.is_unique
m=read('orthology_locus_corrected/revised_897_memberships.csv')
m['final_locus_class']=m.locus_group.map(R.set_index('locus_group').final_locus_class).fillna('NOT_LINKED')
m.loc[~m.link_status.eq('MAPPED_TO_RECONCILED_LOCUS'),'final_locus_class']='NOT_LINKED'
st=read('fragment_rescue/core_654_stability_audit.csv').set_index('candidate_id')
m['stable_link']=m.stable_preferred_trees.eq(True)&m.tree_representative.map(st.unchanged).eq(True)&m.link_status.eq('MAPPED_TO_RECONCILED_LOCUS')
m['core_member']=m.final_locus_class.eq(core)&m.stable_link
m['extended_member']=m.final_locus_class.isin([core,ext])&m.stable_link
save(m,'final_897_membership_ledger.csv')
v=read('orthology_locus_corrected/revised_455_model_classification.csv')
z=m.groupby('sequence_key').agg(all_core=('core_member','all'),all_btrc=('extended_member','all'),n_supported_members=('extended_member','sum'),total_members=('sequence_key','size')).reset_index()
v=v.merge(z,on='sequence_key',validate='one_to_one')
c=v.all_core&~v.reference_anchor&v.coverage_cohort.eq('PREVIOUS_LOCUS_LINKED')
e=v.all_btrc&~v.reference_anchor&v.coverage_cohort.eq('PREVIOUS_LOCUS_LINKED')&~c
assert (v.exclusive_evidence.eq('PRIMARY_BTRC')==c).all()
v['final_model_class']=v.exclusive_evidence
v.loc[c,'final_model_class']='CORE_BTRC'
v.loc[e,'final_model_class']='EXTENDED_BTRC_ONLY'
save(v,'final_455_model_ledger.csv')
# Models are independent unique sequences, not species; enable taxon-level sensitivity via membership.
g=pd.concat([v.loc[c,['sequence_key','strict_mapping']].assign(group='CORE_BTRC'),v.loc[e,['sequence_key','strict_mapping']].assign(group='EXTENDED_ONLY'),v.loc[c|e,['sequence_key','strict_mapping']].assign(group='ALL_SUPPORTED_BTRC'),v.loc[v.exclusive_evidence.eq('PRIMARY_FBXW11'),['sequence_key','strict_mapping']].assign(group='FBXW11_PARALOG')],ignore_index=True)
save(g,'final_group_assignments.csv')
q=read('pocket30_properties/target_models_455_complete.csv')
q=q.merge(v[['sequence_key','final_model_class']],on='sequence_key',validate='one_to_one')
save(q,'final_455_pocket30_properties.csv')
def stat(s):
 s=pd.to_numeric(s,errors='coerce').dropna()
 return dict(n=len(s),mean=s.mean(),median=s.median(),q1=s.quantile(.25),q3=s.quantile(.75))
rows=[]
for name,d in q.merge(g[g.strict_mapping][['sequence_key','group']],on='sequence_key').groupby('group'):
 for met in ['identity_pct','chemical_class_pct','charge_class_pct','polarity_class_pct','fit30_RMSD_A_p70','free_Jaccard','free_volume_ratio','model_free_A3','SASA_ratio']:
  h=d[d.strict_structure_QC70] if met in ['fit30_RMSD_A_p70','free_Jaccard','free_volume_ratio','model_free_A3','SASA_ratio'] else d
  rows.append(dict(group=name,metric=met,**stat(h[met])))
save(pd.DataFrame(rows),'final_pocket30_summary.csv')
rows=[]
for (name,mode,metric),d in read('pocket30_properties/matched_properties_by_model.csv').merge(g[g.strict_mapping][['sequence_key','group']],on='sequence_key').groupby(['group','mode','metric']):
 rows.append(dict(group=name,mode=mode,metric=metric,target_mean=d.target.mean(),control_mean=d.controls_mean.mean(),**stat(d.delta)))
save(pd.DataFrame(rows),'final_matched_properties_summary.csv')
rows=[]
for (name,spacing,threshold),d in read('pocket30_main/matched_geometry_by_model.csv').merge(g[g.strict_mapping][['sequence_key','group']],on='sequence_key').groupby(['group','spacing_A','threshold']):
 for metric in ['target_Jaccard','control_Jaccard','delta_Jaccard','target_volume_ratio','target_volume_closeness','control_volume_closeness']:
  rows.append(dict(group=name,spacing_A=spacing,threshold=threshold,metric=metric,**stat(d[metric])))
save(pd.DataFrame(rows),'final_matched_geometry_summary.csv')
ledger=read('orthology_locus_corrected/revised_9677_record_ledger.csv')
ledger['final_locus_class']=ledger.updated_locus_group.map(R.set_index('locus_group').final_locus_class).fillna('NOT_RECONCILED')
save(ledger,'final_9677_record_context.csv')
print(R.final_locus_class.value_counts().to_string())
print(g.groupby('group').strict_mapping.agg(['size','sum']).to_string())
print(v.groupby('final_model_class').size().to_string())
print('locus counts per original taxonomy rank')
tax=read('gene_tree_v2/species_taxonomy_metadata.csv')
print(population.merge(tax[['taxid','rank']],on='taxid',how='left').groupby(['final_locus_class','rank']).size().to_string())
