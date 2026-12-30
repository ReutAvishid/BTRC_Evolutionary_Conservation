#!/usr/bin/env python3
"""Illustrative fixed-grid slices: representative by nearest group median, not cherry-picked."""
import argparse,zipfile
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from analyze_BTRC_pocket_geometry import heavy,transform,coords,clearance

def main():
 p=argparse.ArgumentParser()
 for k in ["structures","tm","out"]:p.add_argument("--"+k,type=Path,required=True)
 a=p.parse_args();O=a.out
 J=pd.read_csv(O/"geometry_integrated_models.csv"); S=pd.read_csv(O/"geometry_all_models.csv")
 with zipfile.ZipFile(a.tm) as z: t=pd.read_csv(z.open("TM_align_integrated_models.csv"))
 d=np.load(O/"reference_grid.npz");g=d["coords"];rc=d["clearance"];dst=d["anchor_distance"]
 pep=pd.read_csv(O/"reference_contact_peptide_atoms.csv")
 targetz=float(np.median(pep[pep.pos==33].z)); zz=min(np.unique(g[:,2]),key=lambda value:abs(value-targetz))
 mask=(dst<=4)&np.isclose(g[:,2],zz)
 v=g[mask];ref=rc[mask]>=1.4
 groups={"A":J[(J.A==1)&(J.pocket_agree_n==23)&(J.status=="PASS")],"C prior outliers":J[(J.C==1)&(J.review_flag==True)&(J.status=="PASS")]}
 fig,axs=plt.subplots(1,3,figsize=(13,5),sharex=True,sharey=True)
 cmap=ListedColormap(["#d0d0d0","#246b9b","#e29649","#398d83"]);norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],cmap.N)
 axs[0].scatter(v[:,0],v[:,1],c=np.where(ref,1,0),cmap=cmap,norm=norm,s=30,marker="s");axs[0].set_title("Reference 1P22")
 chosen=[]
 with zipfile.ZipFile(a.structures) as z, zipfile.ZipFile(a.tm) as tm:
  members={Path(n).stem:n for n in z.namelist() if n.endswith(".cif")}
  for ax,(label,df) in zip(axs[1:],groups.items()):
   med=df.free_Jaccard.median();row=df.assign(diff=(df.free_Jaccard-med).abs()).sort_values(["diff","sequence_key"]).iloc[0]
   key=row.sequence_key;meta=t[t.sequence_key==key].iloc[0];at=heavy(z.read(members[key]),"A");at[["x","y","z"]]=transform(coords(at),tm.read("TM_align_raw/"+key+".txt").decode());at=at[at.pos.between(meta.domain_start,meta.domain_end)]
   new=clearance(v,at)>=1.4
   cls=np.select([ref&new,ref&~new,~ref&new],[1,2,3],default=0)
   ax.scatter(v[:,0],v[:,1],c=cls,cmap=cmap,norm=norm,s=30,marker="s")
   ax.set_title(f"{label}\n{row.accession}, J={row.free_Jaccard:.3f}")
   chosen.append(dict(group=label,accession=row.accession,sequence_key=key,model_Jaccard=row.free_Jaccard,group_median=med,slice_z_A=zz))
 for ax in axs:ax.set_aspect("equal");ax.set_xlabel("X (Å)")
 axs[0].set_ylabel("Y (Å)")
 fig.legend(handles=[Patch(color="#d0d0d0",label="Blocked in both"),Patch(color="#246b9b",label="Reference free / retained"),Patch(color="#e29649",label="Reference free, model blocked"),Patch(color="#398d83",label="New free space")],loc="lower center",ncol=4,fontsize=9)
 fig.suptitle("Illustrative section through phosphoserine-33 contact zone; same reference frame")
 fig.tight_layout(rect=[0,.07,1,.93]);fig.savefig(O/"fixed_ROI_geometry_section.png",dpi=200);plt.close(fig)
 pd.DataFrame(chosen).to_csv(O/"geometry_section_representatives.csv",index=False)
if __name__=="__main__":main()
