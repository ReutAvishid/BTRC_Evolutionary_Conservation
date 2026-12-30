import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
P=Path('pocket30_main')
g=pd.read_csv('conservation_final/group_assignments.csv')
x=pd.read_csv(P/'matched_geometry_by_model.csv').merge(g[g.strict_mapping],on='sequence_key')
y=pd.read_csv(P/'contact_split_geometry_by_model.csv').merge(g[g.strict_mapping],on='sequence_key')
groups=['PRIMARY_BTRC','PRIMARY_FBXW11','AUGMENTED_BRANCH_BTRC','AUGMENTED_BRANCH_FBXW11']
labels=['BTRC candidates','FBXW11 supported','BTRC branch','FBXW11 branch']
fig,axes=plt.subplots(1,2,figsize=(13,5),layout='constrained')
for j,ax in enumerate(axes):
 for i,(group,label) in enumerate(zip(groups,labels)):
  if j==0:
   d=y[(y.group==group)&(y.contact_cutoff_A==4)&y.all30_p70]
   arr=[d[d.site_set==s].RMSD_same30fit_A for s in ['contact','other']]
  else:
   d=x[(x.group==group)&(x.spacing_A==1)&(x.threshold==70)]
   arr=[d.target_Jaccard*100,d.control_Jaccard*100]
  for k,values in enumerate(arr):
   box=ax.boxplot(values,positions=[i*3+k],widths=.75,patch_artist=True,showfliers=False)
   box['boxes'][0].set_facecolor(['#197D82','#C3A264'][k])
  ax.text(i*3+.5,0.98,f'n={len(arr[0])}',transform=ax.get_xaxis_transform(),ha='center',va='top',fontsize=8)
 ax.set_xticks(np.arange(4)*3+.5,labels,rotation=25,ha='right');ax.grid(axis='y',alpha=.2)
 ax.set_ylabel(['RMSD (Å), same 30-site fit','Free-volume Jaccard (%)'][j]);ax.set_title(['21 contact vs 9 other residues','User-defined 30-site region vs matched controls'][j])
 from matplotlib.patches import Patch
 ax.legend(handles=[Patch(color='#197D82',label=['Contact ≤4 Å','Target'][j]),Patch(color='#C3A264',label=['Other sites','Mean of 3 controls'][j])],loc='lower right',fontsize=8)
fig.savefig(P/'primary_results.png',dpi=180)
