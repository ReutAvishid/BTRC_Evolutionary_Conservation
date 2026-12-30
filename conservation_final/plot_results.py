import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
P=Path('conservation_final')
a=pd.read_csv(P/'model_metrics_455.csv')
g=pd.read_csv(P/'group_assignments.csv')
c=pd.read_csv(P/'matched_control_summary.csv')
r=pd.read_csv(P/'per_residue_summary.csv')
groups=['PRIMARY_BTRC','PRIMARY_FBXW11','AUGMENTED_BRANCH_BTRC','AUGMENTED_BRANCH_FBXW11','AUGMENTED_BRANCH_OUTSIDE']
labels=['BTRC candidates','Supported FBXW11','BTRC branch','FBXW11 branch','Outside branches']
colors=['#0B716A','#4067A6','#81B8AC','#A4BCE5','#A6A6A6']
data=[a[a.sequence_key.isin(g.loc[(g.group==x)&g.strict_mapping,'sequence_key'])] for x in groups]
fig,ax=plt.subplots(1,3,figsize=(15,5.5),layout='constrained')
for p,metric,title,ylabel in zip(ax,['exact_30_pct','fit30_RMSD_A_p70','free_Jaccard'],['30-site sequence identity','30-site local Cα geometry','Original substrate-interface ROI'],['Identity (%)','RMSD (Å)','Free-volume Jaccard']):
 v=[d[metric].dropna() for d in data]
 bp=p.boxplot(v,patch_artist=True,showfliers=True,tick_labels=[f'{s}\nn={len(x)}' for s,x in zip(labels,v)])
 for box,col in zip(bp['boxes'],colors):box.set_facecolor(col)
 p.tick_params(axis='x',rotation=35,labelsize=8);p.set_title(title);p.set_ylabel(ylabel);p.grid(axis='y',alpha=.2)
fig.suptitle('β-TrCP pocket conservation by evidence group (nested sensitivity cohorts)',fontsize=14)
fig.savefig(P/'conservation_by_evidence.png',dpi=190);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
for ax,spacing in zip(axs,[.75,1.]):
 u=c[(c.spacing_A==spacing)&(c.metric=='fixed_free_Jaccard')];xx=np.arange(3);width=.19
 for i,(grp,label,col) in enumerate(zip(groups[:4],labels[:4],colors[:4])):
  d=u[u.group==grp].set_index('pocket').reindex([1,5,11])
  ax.bar(xx+(i-1.5)*width,d['median']*100,width,label=label,color=col)
  ax.errorbar(xx+(i-1.5)*width,d['median']*100,yerr=[(d['median']-d.q1)*100,(d.q3-d['median'])*100],fmt='none',ecolor='#333333',capsize=2,lw=.7)
 ax.axhline(0,color='#333333',lw=.8);ax.set_xticks(xx,['P1','P5','P11']);ax.set_title(f'Grid spacing {spacing:g} Å');ax.set_ylabel('Target − matched controls (percentage points)');ax.grid(axis='y',alpha=.2)
axs[0].legend(fontsize=8);fig.suptitle('Local free-volume Jaccard: median paired difference, IQR')
fig.savefig(P/'local_cavity_matched_controls.png',dpi=190);plt.close(fig)
d=r[r.group.isin(groups)].pivot(index='group',columns='site',values='identical_pct').reindex(groups);sites=[s for s in a.columns if s in d.columns];d=d[sites]
fig,ax=plt.subplots(figsize=(15,4),layout='constrained');im=ax.imshow(d,vmin=90,vmax=100,cmap='viridis',aspect='auto');ax.set_xticks(range(len(sites)),sites,rotation=60,ha='right');ax.set_yticks(range(len(labels)),labels)
for i in range(len(groups)):
 for j in range(len(sites)):
  val=d.iloc[i,j]
  if val<100:ax.text(j,i,f'{val:.1f}',fontsize=7,ha='center',va='center',color='white' if val<95 else 'black')
for j,s in enumerate(sites):
 if s in ['R410','R431','G432','A434','L472']:ax.get_xticklabels()[j].set_color('#AD3B24');ax.get_xticklabels()[j].set_fontweight('bold')
fig.colorbar(im,ax=ax,label='Exact identity (%)');ax.set_title('Per-residue sequence conservation (Simonetta 5 highlighted in red)')
fig.savefig(P/'residue_conservation_heatmap.png',dpi=190);plt.close(fig)
