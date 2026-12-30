import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path('gene_species_reconciliation')
q=json.load((P/'reconciliation_QC.json').open()); s=json.load((P/'structure_link_QC.json').open())
fig,axes=plt.subplots(1,2,figsize=(11,4.7),gridspec_kw={'width_ratios':[1.6,1]})
labels=['BTRC reference','External-supported BTRC candidates','Supported FBXW11 paralogs (incl. ref.)','FBXW11 candidates','Event unresolved','Topology/QC review']
vals=[1,22,163,4,422,42]
colors=['#13867b','#5ba99d','#7355a4','#b4a4cf','#8492a2','#d49a44']
ax=axes[0];ax.barh(labels,vals,color=colors)
for i,v in enumerate(vals):ax.text(v+4,i,str(v),va='center',fontsize=11)
ax.invert_yaxis();ax.set_xlim(0,455);ax.set_xlabel('Locus representatives (n=654)');ax.set_title('Reconciliation evidence tiers');ax.spines[['top','right']].set_visible(False)
ax=axes[1];ax.barh(['Mapped to tree locus','No tree locus link'],[302,153],color=['#13867b','#b9c2ce'])
for i,v in enumerate([302,153]):ax.text(v+5,i,str(v),va='center',fontsize=11)
ax.invert_yaxis();ax.set_xlim(0,350);ax.set_xlabel('Unique structural models (n=455)');ax.set_title('Structure linkage');ax.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(P/'reconciliation_summary.png',dpi=180,bbox_inches='tight');plt.close(fig)
