import pandas as pd,numpy as np
from pathlib import Path
O=Path('pocket30_main')
def save(d,n):pd.DataFrame(d).to_csv(O/n,index=False,encoding='utf-8-sig')
def stat(v):
 v=pd.Series(v).dropna()
 return dict(n=len(v),mean=v.mean(),median=v.median(),q1=v.quantile(.25),q3=v.quantile(.75))
a=pd.read_csv('conservation_final/model_metrics_455.csv')
g=pd.read_csv('conservation_final/group_assignments.csv')
r=pd.read_csv(O/'reference_30_contact_definition.csv')
p=pd.read_csv('physchem/amino_acid_property_definitions.csv').set_index('aa')
cols=['chemical_class','charge_class','polarity_class']
rows=[]
for h in [4,4.5,5]:
 for typ,mask in [('contact',r.min_peptide_heavy_distance_A<=h),('other',r.min_peptide_heavy_distance_A>h)]:
  ss=r[mask].label.tolist()
  for met in ['identity']+cols:
   val=pd.DataFrame({s:(a[s]==s[0]) if met=='identity' else (a[s].map(p[met])==p.loc[s[0],met]) for s in ss}).mean(axis=1)*100
   rows.extend(dict(sequence_key=x,cutoff_A=h,site_set=typ,metric=met,n_sites=len(ss),value=v) for x,v in zip(a.sequence_key,val))
d=pd.DataFrame(rows);save(d,'contact_split_sequence_by_model.csv')
valid=g[g.strict_mapping].merge(d,on='sequence_key');out=[]
for (group,h,typ,met),x in valid.groupby(['group','cutoff_A','site_set','metric']):
 out.append(dict(group=group,cutoff_A=h,site_set=typ,metric=met,n_sites=x.n_sites.iloc[0],**stat(x.value)))
save(out,'contact_split_sequence_summary.csv')
c=pd.read_csv('simonetta5_analysis/Simonetta_ConSurf_residue_scores.csv').merge(r[['pos','min_peptide_heavy_distance_A']],left_on='pdb_position',right_on='pos')
cs=[]
for h in [4,4.5,5]:
 for typ,mask in [('contact',c.min_peptide_heavy_distance_A<=h),('other',c.min_peptide_heavy_distance_A>h)]:
  for ds,x in c[mask].groupby('dataset'):
   v=x[~x.low_confidence]
   cs.append(dict(dataset=ds,cutoff_A=h,site_set=typ,sites=len(x),reliable_sites=len(v),reliable_grade8_9=v.grade.ge(8).sum(),reliable_mean_grade=v.grade.mean(),reliable_median_grade=v.grade.median()))
save(cs,'historical_ConSurf_contact_split.csv')
if not (O/'geometry_by_model_region.csv').exists():exit()
b=pd.read_csv(O/'geometry_by_model_region.csv')
q=pd.read_csv(O/'contact_split_geometry_by_model.csv')
out=[]
for threshold in [70,90]:
 c=q[q['all30_p'+str(threshold)]].merge(g[g.strict_mapping],on='sequence_key')
 for (group,h,typ),x in c.groupby(['group','contact_cutoff_A','site_set']):
  for met in ['RMSD_same30fit_A','pairwise_distance_RMSE_A']:
   out.append(dict(group=group,threshold=threshold,cutoff_A=h,site_set=typ,metric=met,**stat(x[met])))
save(out,'contact_split_geometry_summary.csv')
rows=[];delta=[]
for t in [70,90]:
 v=b[(b['n'+str(t)]==30)&(b.mapped_n==30)]
 for (key,h),x in v.groupby(['sequence_key','spacing_A']):
  if set(x.region)!=set(b.region.unique()):continue
  z=x.set_index('region');target=z.loc['TARGET'];controls=z.drop('TARGET')
  rows.append(dict(sequence_key=key,spacing_A=h,threshold=t,target_Jaccard=target.free_Jaccard,control_Jaccard=controls.free_Jaccard.mean(),delta_Jaccard=target.free_Jaccard-controls.free_Jaccard.mean(),target_volume_ratio=target.free_volume_ratio,control_volume_closeness=np.abs(np.log(controls.free_volume_ratio)).mean(),target_volume_closeness=abs(np.log(target.free_volume_ratio))))
  for name,r0 in controls.iterrows():
   delta.append(dict(sequence_key=key,spacing_A=h,threshold=t,control=name,target_Jaccard=target.free_Jaccard,control_Jaccard=r0.free_Jaccard,delta_Jaccard=target.free_Jaccard-r0.free_Jaccard))
df=pd.DataFrame(rows);save(df,'matched_geometry_by_model.csv');save(delta,'single_control_geometry_by_model.csv')
summ=[]
for (group,h,t),x in df.merge(g[g.strict_mapping],on='sequence_key').groupby(['group','spacing_A','threshold']):
 for met in ['target_Jaccard','control_Jaccard','delta_Jaccard','target_volume_ratio','control_volume_closeness','target_volume_closeness']:
  summ.append(dict(group=group,spacing_A=h,threshold=t,metric=met,positive_fraction=x[met].gt(0).mean(),**stat(x[met])))
save(summ,'matched_geometry_summary.csv')
print(pd.DataFrame(summ).query("group in ['PRIMARY_BTRC','PRIMARY_FBXW11','AUGMENTED_BRANCH_BTRC','AUGMENTED_BRANCH_FBXW11'] and threshold==70 and spacing_A==1 and metric in ['target_Jaccard','control_Jaccard','delta_Jaccard']").to_string(index=False))
