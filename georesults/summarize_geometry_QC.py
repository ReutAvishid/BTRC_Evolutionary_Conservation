#!/usr/bin/env python3
"""Secondary sensitivity checks and contact-zone analysis of the geometry outputs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main():
 p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();O=a.out
 J=pd.read_csv(O/"geometry_integrated_models.csv");F=pd.read_csv(O/"fpocket_all_candidates.csv");Z=pd.read_csv(O/"grid_sensitivity_and_peptide_zones.csv");P=pd.read_csv(O/"mapped_residue_SASA.csv")
 G=J[J.status=="PASS"].copy(); assert len(J)==455 and J.sequence_key.is_unique
 assert not F.duplicated(["sequence_key","pocket_id"]).any()
 assert not P.duplicated(["sequence_key","pdb_position"]).any()
 assert len(P)==G.n_mapped.sum()
 assert Z[Z.zone=="ALL"].groupby("sequence_key").size().eq(8).all()
 assert G.free_Jaccard.between(0,1).all()
 assert G.reference_free_retained.between(0,1).all()
 assert np.allclose(G.free_A3,G.reference_free_A3-G.reference_free_lost_A3+G.new_free_gained_A3)
 groups={k:G[G[k]==1] for k in "ABCD"};groups.update(ALL=G,CORE421=G[G.mapping_set=="all23_agree"],REVIEW34=G[G.mapping_set=="mapping_review"],C_outlier=G[(G.C==1)&(G.review_flag==True)],C_other=G[(G.C==1)&(G.review_flag==False)])
 sens=[];details=[]; correlations=[]; sar=[]; fp_geometry=[]
 for k,z in groups.items():
  keys=set(z.sequence_key); f=F[F.sequence_key.isin(keys)]
  match=z[z.fpocket_status=="MATCH"]
  for field in ["Volume","Total SASA","Polar SASA","Apolar SASA","Mean alpha sphere radius","Mean alp. sph. solvent access","Cent. of mass - Alpha Sphere max dist","Number of Alpha Spheres","Druggability Score"]:
   col="fpocket_"+field
   if col in match:
    vals=match[col].dropna()
    fp_geometry.append(dict(group=k,metric=field,n=len(vals),median=vals.median(),q25=vals.quantile(.25),q75=vals.quantile(.75)))
  for n,frac in [(3,0),(3,.25),(6,.25),(6,.5),(10,.25)]:
   q=f[(f.n_contact_overlap>=n)&(f.vertex_near_fraction>0)&(f.vertex_near_fraction>=frac)]
   sens.append(dict(group=k,n_structures=len(z),min_overlap=n,min_vertex_near_fraction=frac,n_with_match=q.sequence_key.nunique(),n_multiple_matches=int((q.groupby("sequence_key").size()>1).sum())))
  for pos,q in P[P.sequence_key.isin(keys)].groupby("pdb_position"):
   sar.append(dict(group=k,pdb_position=pos,n=len(q),median_SASA_A2=q.SASA_A2.median(),reference_SASA_A2=q.reference_SASA_A2.iloc[0],median_SASA_delta_A2=q.SASA_delta_A2.median(),n_ge70=int((q.plddt>=70).sum()),median_SASA_ge70_A2=q[q.plddt>=70].SASA_A2.median()))
  for metric in ["TM_reference","CA_pair_distance_RMSE_A","mapped_SASA_ratio","free_volume_ratio"]:
   q=z[["free_Jaccard",metric]].dropna()
   rho=spearmanr(q.free_Jaccard,q[metric]).statistic if len(q)>2 and q[metric].nunique()>1 else np.nan
   correlations.append(dict(group=k,metric=metric,n=len(q),rho=rho))
 for key,f in F[F.eligible].groupby("sequence_key"):
  primary=f.sort_values(["match_score","n_contact_overlap","pocket_id"],ascending=[False,False,True]).iloc[0]
  alt=f.sort_values(["n_contact_overlap","residue_jaccard","vertex_near_fraction","pocket_id"],ascending=[False,False,False,True]).iloc[0]
  details.append(dict(sequence_key=key,n_eligible=len(f),score_selected_pocket=int(primary.pocket_id),overlap_selected_pocket=int(alt.pocket_id),same_selection=primary.pocket_id==alt.pocket_id,score_selected_volume=primary.Volume,overlap_selected_volume=alt.Volume,score_selected_overlap=primary.n_contact_overlap,overlap_selected_overlap=alt.n_contact_overlap))
 alt=pd.DataFrame(details)
 # Ranking rule must reproduce the primary selection exactly.
 q=alt.merge(G[G.fpocket_status=="MATCH"][["sequence_key","fpocket_pocket_id"]],on="sequence_key",validate="one_to_one");assert len(q)==(G.fpocket_status=="MATCH").sum() and (q.score_selected_pocket==q.fpocket_pocket_id).all()
 alt.to_csv(O/"fpocket_selection_sensitivity_by_model.csv",index=False)
 pd.DataFrame(sens).to_csv(O/"fpocket_matching_threshold_sensitivity.csv",index=False)
 pd.DataFrame(correlations).to_csv(O/"geometry_correlations_descriptive.csv",index=False)
 pd.DataFrame(sar).to_csv(O/"SASA_by_group_residue.csv",index=False)
 pd.DataFrame(fp_geometry).to_csv(O/"fpocket_geometry_summary.csv",index=False)
 z=pd.read_csv(O/"peptide_contact_zone_summary.csv")
 fig,ax=plt.subplots(figsize=(10,4))
 sel=z[z.group.isin(["A","B","C","D","C_outlier"])]; mat=sel.pivot(index="group",columns="peptide_residue",values="median_Jaccard").loc[["A","B","C","D","C_outlier"]]
 im=ax.imshow(mat,vmin=0,vmax=1,cmap="viridis",aspect="auto");ax.set_xticks(range(len(mat.columns)),[str(x)+("*" if int(x) in (33,37) else "") for x in mat.columns]);ax.set_yticks(range(len(mat.index)),mat.index);ax.set_xlabel("1P22 peptide residue (* phosphoserine)");fig.colorbar(im,ax=ax,label="Median free-space Jaccard");ax.set_title("Shape conservation by substrate-contact zone");fig.tight_layout();fig.savefig(O/"peptide_contact_zone_heatmap.png",dpi=180);plt.close(fig)
 print("Geometry QC pass",len(G),"of",len(J),"eligible cavities",len(alt),"multiple",int((alt.n_eligible>1).sum()),"alternative changes",int((~alt.same_selection).sum()))
 print(pd.DataFrame(sens).query("min_overlap==6 and min_vertex_near_fraction==0.25").to_string(index=False))
if __name__=="__main__":main()
