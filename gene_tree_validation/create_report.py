import csv,json,html
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
P=Path('gene_tree_validation')
q=json.load((P/'validation_QC.json').open())
rows=q['methods'];colors=['#15867e','#7054a0','#808b98','#d9dfe4']
fig,ax=plt.subplots(figsize=(10,4.3))
labels=[x['method'] for x in rows]; bottom=np.zeros(len(rows))
for k,c,n in zip(['BTRC_side','FBXW11_side','outside','excluded'],colors,['BTRC side','FBXW11 side','Outside split','Excluded']):
 vals=np.array([x[k] for x in rows]);ax.barh(labels,vals,left=bottom,color=c,label=n)
 for i,v in enumerate(vals):
  if v>20:ax.text(bottom[i]+v/2,i,str(v),va='center',ha='center',color='white' if k!='excluded' else '#45505b',fontsize=10)
 bottom+=vals
ax.invert_yaxis();ax.set_xlim(0,654);ax.set_xlabel('Locus representatives');ax.set_title('WD40 tree topology sensitivity (not final orthology)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=4,frameon=False);ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(P/'tree_sensitivity.png',dpi=160,bbox_inches='tight');plt.close(fig)
bs=[x for x in q['branches'] if x['method'] in ['IQ_fixed_SH','IQ_snapshot_SH']]
fig,ax=plt.subplots(figsize=(7,4))
keys=['BTRC_SIDE','FBXW11_SIDE','ANCHOR_MRCA'];names=['BTRC branch','FBXW11 branch','Shared anchor MRCA']
for i,(m,c) in enumerate([('IQ_fixed_SH','#26877d'),('IQ_snapshot_SH','#466bad')]):
 v=[next(x['SH_aLRT'] for x in bs if x['method']==m and x['branch']==k) for k in keys];xx=np.arange(3)+(i-.5)*.32;ax.bar(xx,v,width=.32,color=c,label=m)
 for x,y in zip(xx,v):ax.text(x,y+1,str(y),ha='center',fontsize=10)
ax.axhline(80,ls='--',color='#707070',lw=1);ax.set_xticks(np.arange(3),names);ax.set_ylim(0,110);ax.set_ylabel('SH-aLRT support (%)');ax.set_title('Support on fixed candidate tree topologies');ax.legend(frameon=False,loc='lower right');ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(P/'branch_SH_support.png',dpi=160);plt.close(fig)
print('charts created')
