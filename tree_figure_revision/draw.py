import sys
sys.path.insert(0,'gene_tree_v2/vendor')
from Bio import Phylo
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
from pathlib import Path

F=Path('final_research')
data=pd.read_csv(F/'final_123_models.csv')
reference=pd.read_csv('pocket30_alignment/BTRC_reference_30_positions.csv')
assert len(reference)==30
ref_ident=100*(reference.BTRC_aa==reference.FBXW11_aa).mean()
selected={
'HUMAN_BTRC':('Human BTRC (reference)','Q9Y297','REFERENCE',100),
'HUMAN_FBXW11':('Human FBXW11 (anchor)','Q9UKB1','PARALOG',ref_ident),
'WD0168':('Chinchilla lanigera','A0A8C2UJ29'),
'WD0041':('Loxodonta africana','G3TI97'),
'WD0187':('Saimiri boliviensis','A0A2K6UY65'),
'WD0324':('Laticauda laticaudata','A0A8C5SUD6'),
'WD0008':('Junco hyemalis','A0A8C5IFZ7'),
'WD0312':('Latimeria chalumnae','H3A8H2'),
'WD0272':('Drosophila melanogaster','Q9VDE3'),
'WD0133':('Ridgeia piscesae','A0AAD9UH61'),
'WD0006':('Candidula unifasciata','A0A8S3ZMW2'),
'WD0032':('Brachionus calyciflorus','A0A813Q613'),
'WD0172':('Trichuris trichiura','A0A077Z9N3'),
}
tree=Phylo.read('fragment_rescue/augmented_all.nwk','newick')
for t in list(tree.get_terminals()):
 if t.name not in selected:tree.prune(t)
tips=tree.get_terminals()
assert len(tips)==13
meta={}
for t in tips:
 name,acc,*rest=selected[t.name]
 if rest:g,p=rest
 else:
  r=data[(data.exact_tip==t.name)&(data.model_accession==acc)]
  assert len(r)==1,(t.name,acc)
  assert name in r.iloc[0].species_all
  g,p=r.iloc[0].research_group,float(r.iloc[0].identity_pct)
 meta[t.name]=(name,acc,g,p)
print(pd.DataFrame(meta,index=['species','accession','group','identity']).T.to_string())
colors={'REFERENCE':'#B92236','PARALOG':'#B76112','CORE_BTRC':'#234D84',
'EXTENDED_BTRC':'#17818F','EXTERNAL_FAMILY':'#268346','TOPOLOGY_ONLY_FAMILY':'#7651A1'}
groups={'REFERENCE':'Human BTRC reference','PARALOG':'Human FBXW11 anchor',
'CORE_BTRC':'Core BTRC','EXTENDED_BTRC':'Extended BTRC',
'EXTERNAL_FAMILY':'β-TrCP family: external evidence','TOPOLOGY_ONLY_FAMILY':'β-TrCP family: topology/domain only'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(13,7.3),facecolor='white')
ax=fig.add_axes([.065,.25,.43,.57])
info=fig.add_axes([.505,.25,.46,.57],sharey=ax)
# draw rectangular phylogram with selected tips retaining original cumulative branch lengths
x=tree.depths()
y={t:float(i) for i,t in enumerate(tips)}
for cl in tree.get_nonterminals(order='postorder'):
 y[cl]=(y[cl.clades[0]]+y[cl.clades[-1]])/2
end=max(x[t] for t in tips)
maxx=np.ceil(end*10)/10
for cl in tree.find_clades(order='preorder'):
 if cl.clades:
  ymin,ymax=min(y[c] for c in cl.clades),max(y[c] for c in cl.clades)
  ax.plot([x[cl],x[cl]],[ymin,ymax],c='#303b45',lw=1.5,solid_capstyle='butt')
  for ch in cl.clades:
   ax.plot([x[cl],x[ch]],[y[ch],y[ch]],c='#303b45',lw=1.5,solid_capstyle='butt')
for t in tips:
 name,acc,g,p=meta[t.name];c=colors[g]; yy=y[t]
 ax.plot([x[t],maxx],[yy,yy],c='#B6BDC5',lw=.7,ls=(0,(1.8,3)),zorder=0)
 ax.scatter(x[t],yy,c=c,s=50 if g in ['REFERENCE','PARALOG'] else 32,marker='D' if g in ['REFERENCE','PARALOG'] else 'o',zorder=3,edgecolor='white',lw=.5)
 info.scatter(.015,yy,c=c,s=40,marker='D' if g in ['REFERENCE','PARALOG'] else 'o',clip_on=False)
 info.text(.045,yy,name,va='center',ha='left',color=c,fontsize=11,fontweight='bold' if g in ['REFERENCE','PARALOG'] else 'normal',fontstyle='normal' if g in ['REFERENCE','PARALOG'] else 'italic')
 info.text(.67,yy,acc,va='center',ha='left',fontsize=9.5,color='#404850')
 info.text(.98,yy,f'{p:.2f}%' if p!=100 else '100%',va='center',ha='right',fontsize=11,fontweight='bold' if g=='REFERENCE' or p!=100 else 'normal',color=c if p!=100 or g=='REFERENCE' else '#1F2933')
 if g=='REFERENCE':
  info.axhspan(yy-.40,yy+.40,color='#FCE8EB',zorder=-1)
ax.set_xlim(-.012,maxx+.003);ax.set_ylim(len(tips)-.45,-.7)
ax.set_yticks([]);ax.set_xlabel('Branch length (substitutions/site)',labelpad=9)
ax.xaxis.set_major_locator(MultipleLocator(.1));ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
ax.spines[['left','top','right']].set_visible(False);ax.spines['bottom'].set_color('#5b6874')
ax.tick_params(axis='x',labelsize=10,color='#5b6874')
info.set_xlim(0,1);info.set_axis_off()
info.text(.045,1.035,'Species / protein',transform=info.transAxes,fontsize=11,weight='bold',color='#273542')
info.text(.67,1.035,'UniProt ID',transform=info.transAxes,fontsize=10,weight='bold',color='#273542')
info.text(.98,1.077,'Pocket',transform=info.transAxes,fontsize=10,ha='right',weight='bold',color='#273542')
info.text(.98,1.035,'identity (%)',transform=info.transAxes,fontsize=10,ha='right',weight='bold',color='#273542')
fig.text(.065,.96,'Representative β-TrCP WD40 phylogeny',fontsize=18,fontweight='bold',color='#202B37')
fig.text(.065,.915,'Selected tips from the existing tree; pocket sequence identity relative to human BTRC (30 residues)',fontsize=11,color='#526170')
handles=[Line2D([0],[0],marker='D' if k in ['REFERENCE','PARALOG'] else 'o',color='none',markerfacecolor=colors[k],markeredgecolor='none',markersize=7,label=groups[k]) for k in groups]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.51,.10),ncol=3,frameon=False,fontsize=10,columnspacing=1.6,handletextpad=.35)
fig.text(.065,.056,'Representative tips only; identical WD40 sequences can share a tip. Colors denote the selected representative’s evidence group.',fontsize=9.5,color='#526170')
fig.text(.065,.028,'Identity = percentage of the 30 mapped pocket residues identical to the human BTRC reference.',fontsize=9.5,color='#526170')
out=Path('tree_figure_revision/BTRC_Phylogenetic_Tree_Annotated.png')
fig.savefig(out,dpi=400,facecolor='white')
plt.close(fig)
