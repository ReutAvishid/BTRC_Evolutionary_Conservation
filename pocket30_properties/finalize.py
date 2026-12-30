"""Integrate new SASA into 455/897 tables and summarize matched and reference-sensitivity comparisons."""
import pandas as pd,numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('pocket30_properties')
def save(d,n):pd.DataFrame(d).to_csv(O/n,index=False,encoding='utf-8-sig')
def stats(s):return dict(n=len(s),mean=s.mean(),median=s.median(),q1=s.quantile(.25),q3=s.quantile(.75))
g=pd.read_csv('conservation_final/group_assignments.csv');g=g[g.strict_mapping]
s=pd.read_csv(O/'region_SASA_by_model.csv')
p=pd.read_csv(O/'matched_properties_by_model.csv');ok=set(p[(p['mode']=='DUAL_AGREE')&(p.metric=='identity_pct')].sequence_key)
rows=[]
for t in [70,90]:
 x=s[(s.n_mapped==30)&(s['n'+str(t)]==30)&s.sequence_key.isin(ok)]
 for k,v in x.groupby('sequence_key'):
  if set(v.region)!=set(['TARGET','C1','C2','C3']):continue
  u=v.set_index('region');a=u.loc['TARGET'];b=u.drop('TARGET')
  rows.append(dict(sequence_key=k,threshold=t,target_SASA_ratio=a.SASA_ratio,mean_control_ratio=b.SASA_ratio.mean(),target_abs_log_ratio=abs(np.log(a.SASA_ratio)),control_abs_log_ratio=np.abs(np.log(b.SASA_ratio)).mean(),delta_abs_log_ratio=abs(np.log(a.SASA_ratio))-np.abs(np.log(b.SASA_ratio)).mean()))
r=pd.DataFrame(rows);save(r,'matched_SASA_by_model.csv')
out=[]
for (group,t),v in r.merge(g,on='sequence_key').groupby(['group','threshold']):
 for m in ['target_SASA_ratio','mean_control_ratio','target_abs_log_ratio','control_abs_log_ratio','delta_abs_log_ratio']:
  out.append(dict(group=group,threshold=t,metric=m,**stats(v[m])))
save(out,'matched_SASA_summary.csv')
# Consolidated outputs include site/sequence properties and structurally measured SASA; preserve separate QC flags.
v=pd.read_csv(O/'target_models_455.csv');v=v.merge(s[s.region=='TARGET'][['sequence_key','SASA_A2','reference_SASA_A2','SASA_ratio']],on='sequence_key',validate='one_to_one');v=v.rename(columns={'mapped_n_x':'MSA_mapped_n','mapped_n_y':'TM_mapped_n'});v['strict_structure_QC70']=v.strict_mapping&v.TM_mapped_n.eq(30)&v.n70.eq(30);v['SASA_partial_or_complete_A2']=v.SASA_A2;v.loc[~v.TM_mapped_n.eq(30),['SASA_A2','SASA_ratio']]=np.nan;save(v,'target_models_455_complete.csv')
member=pd.read_csv('gene_species_reconciliation/structure_897_membership_reconciliation.csv');save(member.merge(v,on='sequence_key',validate='many_to_one',suffixes=('','_model')),'target_memberships_897_complete.csv')
# Report count of mappings for each region.
m=pd.read_csv(O/'region_properties_by_model.csv');m=m[m.method=='MSA'];mapping=m.groupby('region').agg(models=('sequence_key','size'),all30_MSA=('mapped_n',lambda a:(a==30).sum()),all30_agree=('agreement_n',lambda a:(a==30).sum())).reset_index();save(mapping,'mapping_QC_by_region.csv')
cs=pd.read_csv(O/'historical_ConSurf_region_summary.csv')
sub=pd.read_csv(O/'target_substitutions_with_species.csv')
sub=sub.merge(v[['sequence_key','strict_mapping','exclusive_evidence','branch']],on='sequence_key',suffixes=('','_model'));save(sub,'target_substitutions_species_with_QC.csv')
# Visualization: exact identity within the primary cohorts and reference sensitivity; grade proportions from historical runs.
a=pd.read_csv(O/'matched_properties_summary.csv');f=pd.read_csv(O/'FBXW11_reference_sensitivity_summary.csv')
fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout='constrained')
u=a[(a['mode']=='DUAL_AGREE')&(a.metric=='identity_pct')].set_index('group')
vals=[[u.loc['PRIMARY_BTRC','target_mean'],u.loc['PRIMARY_BTRC','control_mean']],[u.loc['PRIMARY_FBXW11','target_mean'],u.loc['PRIMARY_FBXW11','control_mean']]]
z=f[(f.group=='PRIMARY_FBXW11')&(f.metric=='identity')].iloc[0];vals.append([z.target_mean,z.control_mean])
v=np.array(vals);xx=np.arange(3)
axs[0].bar(xx-.18,v[:,0],.36,label='30-site pocket',color='#197D82');axs[0].bar(xx+.18,v[:,1],.36,label='Mean controls',color='#C3A264')
axs[0].set_xticks(xx,['BTRC vs BTRC','FBXW11 vs BTRC','FBXW11 vs FBXW11'],rotation=18,ha='right');axs[0].set_ylim(0,105);axs[0].set_ylabel('Mean sequence identity (%)');axs[0].legend(fontsize=8);axs[0].set_title('Effect of reference choice')
for i in range(3):
 for k in range(2):axs[0].text(i+(k-.5)*.36,v[i,k]+1,f'{v[i,k]:.1f}',ha='center',fontsize=8)
u=cs.pivot(index='dataset',columns='region',values='fraction_grade8_9').reindex(['A','AB','ABC','D','DB'])*100
xx=np.arange(len(u))
for j,(region,color) in enumerate(zip(['TARGET','C1','C2','C3'],['#197D82','#D3AB73','#AFB9C4','#9E8AAD'])):axs[1].bar(xx+(j-1.5)*.2,u[region],.2,label=region,color=color)
axs[1].set_xticks(xx,u.index);axs[1].set_ylabel('Reliable sites with grade 8–9 (%)');axs[1].set_ylim(0,105);axs[1].set_title('Historical ConSurf runs (within-run comparisons)');axs[1].legend(fontsize=8)
fig.savefig(O/'matched_properties_ConSurf.png',dpi=180)
print(mapping.to_string(index=False));print(pd.DataFrame(out).query("group in ['PRIMARY_BTRC','PRIMARY_FBXW11'] and threshold==70").to_string(index=False))
print(sub[sub.strict_mapping].groupby(['exclusive_evidence','label','msa_aa']).sequence_key.nunique().to_string())
