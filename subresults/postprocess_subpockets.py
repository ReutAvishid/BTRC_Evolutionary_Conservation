import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from analyze_BTRC_subpocket_conservation import groups
p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--geometry',type=Path,required=True);a=p.parse_args();O=a.out
R=pd.read_csv(O/'reference_alpha_spheres.csv');L=pd.read_csv(O/'lining_residue_mapping.csv');M=pd.read_csv(O/'subpocket_matches.csv');F=pd.read_csv(O/'fixed_local_geometry.csv');D=pd.read_csv(O/'subpocket_group_summary.csv')
# Annotate the reference cavity positions with the reference contact peptide coordinates.
pep=pd.read_csv(a.geometry/'reference_contact_peptide_atoms.csv')
colors={1:'#0072B2',5:'#E69F00',11:'#009E73'}
fig,axes=plt.subplots(1,3,figsize=(13,4.2))
for ax,(x,y) in zip(axes,[('x','y'),('x','z'),('y','z')]):
    for i,s in R.groupby('ref_pocket'):
        for q in s.itertuples():
            ax.add_patch(Circle((getattr(q,x),getattr(q,y)),q.radius,color=colors[i],alpha=.055))
        ax.scatter(s[x],s[y],s=10,color=colors[i],alpha=.85)
    ax.scatter(pep[x],pep[y],s=13,c='#444444',marker='x',alpha=.8);ax.autoscale();ax.set_aspect('equal');ax.set_xlabel(x+' (Å)');ax.set_ylabel(y+' (Å)')
fig.legend([Line2D([],[],marker='o',linestyle='',color=c) for c in colors.values()]+[Line2D([],[],marker='x',linestyle='',color='#444444')],[f'Pocket {i}' for i in colors]+['Peptide contact atoms'],loc='upper center',ncol=4,frameon=False);fig.tight_layout(rect=[0,0,1,.87]);fig.savefig(O/'reference_subpocket_locations.png',dpi=180);plt.close(fig)
# Map all lining positions, including high-confidence denominator.
S=M.drop_duplicates('sequence_key');rows=[]
for g,s in groups(S).items():
    l=L[L.sequence_key.isin(s.sequence_key)]
    for (i,pos),q in l.groupby(['ref_pocket','ref_position']):
        known=q.target_position.notna();h=known&(q.plddt>=70)
        rows.append(dict(group=g,ref_pocket=i,position=pos,ref_aa=q.ref_aa.iloc[0],n_total=len(q),n_mapped=int(known.sum()),n_ge70=int(h.sum()),identity_fraction=q.loc[known,'identity'].astype(float).mean(),chemical_fraction=q.loc[known,'chemical_class_same'].astype(float).mean(),identity_fraction_ge70=q.loc[h,'identity'].astype(float).mean(),chemical_fraction_ge70=q.loc[h,'chemical_class_same'].astype(float).mean()))
pd.DataFrame(rows).to_csv(O/'lining_conservation_by_group_residue.csv',index=False)
labels=['CORE421','REVIEW34','C_outlier','C_other']
fig,axes=plt.subplots(1,3,figsize=(12,4.2),sharey=True)
for ax,i in zip(axes,[1,5,11]):
    d=D[D.ref_pocket==i].set_index('group').loc[labels];x=np.arange(len(labels))
    for k,(c,lab) in enumerate([('lenient_match_n','Lenient'),('n_match','Primary'),('strict_match_n','Strict')]):
        ax.bar(x+(k-1)*.25,d[c]/d.n_expected,.24,label=lab)
    ax.set_title(f'Pocket {i}');ax.set_xticks(x,labels,rotation=35,ha='right');ax.set_ylim(0,1.04)
axes[0].set_ylabel('Detection fraction');axes[-1].legend(loc='upper right');fig.tight_layout();fig.savefig(O/'matching_threshold_sensitivity.png',dpi=180);plt.close(fig)
