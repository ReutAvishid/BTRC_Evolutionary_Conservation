#!/usr/bin/env python3
"""Analyze position-level chemical conservation and triage structural outliers.
Uses prior validated ConSurf integration ZIP and raw QC/RMSD ZIPs. No network.
"""
import argparse, hashlib, io, zipfile, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

AA="ACDEFGHIKLMNPQRSTVWY"
KD=dict(zip(AA,[1.8,2.5,-3.5,-3.5,2.8,-0.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-0.8,-0.7,4.2,-0.9,-1.3]))
VOL=dict(zip(AA,[88.6,108.5,111.1,138.4,189.9,60.1,153.2,166.7,168.6,166.7,162.9,114.1,112.7,143.8,173.4,89,116.1,140,227.8,193.6]))
def assign(groups):
    d={a:k for k,v in groups.items() for a in v}
    assert set(d)==set(AA) and sum(map(len,groups.values()))==20
    return d
CLASS=assign(dict(aliphatic="AVLIM",aromatic="FWY",hydroxyl="ST",amide="NQ",acidic="DE",basic="KR",histidine="H",thiol="C",glycine="G",proline="P"))
CHARGE=assign(dict(negative="DE",positive="KR",titratable="H",nominal_neutral="ACFGILMNPQSTVWY"))
POLAR=assign(dict(charged_or_titratable="DEKRH",polar_uncharged="NQSTYC",nonpolar="AFGILMPVW"))
DONOR=set("RKNQSTYWH") # conventional side-chain potential; Cys excluded
ACCEPTOR=set("DENQSTYH") # conventional side-chain potential; Cys excluded
METRICS=["identity","chemical_class_match","charge_class_match","polarity_class_match","aromaticity_match","hbond_donor_match","hbond_acceptor_match","hydropathy_delta_le1","hydropathy_delta_le2","volume_delta_le20","volume_delta_le30","mean_abs_hydropathy_delta","mean_abs_volume_delta"]
def pair(a,b):
    assert a in AA and b in AA
    hd=abs(KD[a]-KD[b]); vd=abs(VOL[a]-VOL[b])
    return dict(identity=a==b,chemical_class_match=CLASS[a]==CLASS[b],charge_class_match=CHARGE[a]==CHARGE[b],polarity_class_match=POLAR[a]==POLAR[b],aromaticity_match=(a in "FWYH")== (b in "FWYH"),hbond_donor_match=(a in DONOR)==(b in DONOR),hbond_acceptor_match=(a in ACCEPTOR)==(b in ACCEPTOR),hydropathy_delta_le1=hd<=1+1e-9,hydropathy_delta_le2=hd<=2+1e-9,volume_delta_le20=vd<=20+1e-9,volume_delta_le30=vd<=30+1e-9,mean_abs_hydropathy_delta=hd,mean_abs_volume_delta=vd)
def read(z,name):
    with zipfile.ZipFile(z) as f:
        ns=[n for n in f.namelist() if n.split("/")[-1]==name]
        if len(ns)!=1: raise ValueError(f"{z}: {name} {ns}")
        return pd.read_csv(io.BytesIO(f.read(ns[0])))
def output(df,out,name):
    df.to_csv(out/name,index=False)
def counts(s):
    c={}
    for item in str(s).split(";"):
        k,v=item.split(":")
        c[k]=int(v)
    return c
def metrics(c,ref,n,total):
    valid={a:v for a,v in c.items() if a in AA and v}
    assert sum(valid.values())==n and sum(c.values())==total,(c,n,total)
    assert n>0 and ref in AA
    pairs={a:pair(ref,a) for a in valid}
    d={k:sum(valid[a]*pairs[a][k] for a in valid)/n for k in METRICS}
    changed=n-valid.get(ref,0)
    d.update(n_valid=n,n_total=total,occupancy=n/total,n_changed=changed,
       changed_same_class_fraction=(sum(valid[a]*pairs[a]["chemical_class_match"] for a in valid if a!=ref)/changed if changed else np.nan),
       changed_charge_preserved_fraction=(sum(valid[a]*pairs[a]["charge_class_match"] for a in valid if a!=ref)/changed if changed else np.nan))
    return d,pairs,valid
def main():
    p=argparse.ArgumentParser(); p.add_argument("--integrated",type=Path,required=True); p.add_argument("--qc",type=Path,required=True); p.add_argument("--rmsd",type=Path,required=True); p.add_argument("--orthology",type=Path,required=True); p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    O=a.out; O.mkdir(parents=True,exist_ok=True)
    pocket=read(a.integrated,"pocket_consurf_long.csv"); mapping=read(a.integrated,"residue_mapping.csv")
    group=read(a.integrated,"sequence_identity_by_study_group.csv"); structure=read(a.integrated,"structure_metrics_by_group.csv")
    assert len(pocket)==115 and len(mapping)==23 and mapping.pdb_position.is_unique
    assert mapping.same_aa.all() and (mapping.BTRC_aa==mapping.FBXW11_aa).all()
    # Unique sequence sets in each original run; independent labels taken from ABC membership only (D from D run).
    group=group[(group.dataset=="ABC") | (group.dataset=="D")].merge(mapping,on="pdb_position",validate="many_to_one")
    group["query_aa"]=np.where(group.study_group=="D",group.FBXW11_aa,group.BTRC_aa)
    group["source_run"]=group.dataset
    group["dataset"]=group.study_group
    group["scope"]="study_label"
    pocket["scope"]="consurf_run"; pocket["source_run"]=pocket.dataset
    rows=[]; changes=[]
    for table in [pocket,group]:
        for r in table.to_dict("records"):
            c=counts(r["counts"]); n=int(r["msa_n"]); total=int(r["msa_total"])
            d,ps,valid=metrics(c,r["query_aa"],n,total)
            assert np.isclose(d["identity"],r["identity"])
            x={k:r.get(k) for k in ["scope","dataset","source_run","pdb_position","BTRC_position","FBXW11_position","query_aa","grade","low_confidence"]}
            rows.append({**x,**d,"counts":r["counts"]})
            for b,v in valid.items():
                if b!=r["query_aa"]:
                    changes.append({**x,"target_aa":b,"count":v,"fraction_nongap":v/n,**ps[b]})
    P=pd.DataFrame(rows); C=pd.DataFrame(changes)
    output(P,O,"physicochemical_by_residue.csv"); output(C,O,"substitution_details.csv")
    summaries=[]
    for (scope,g),z in P.groupby(["scope","dataset"]):
        assert len(z)==23
        summ={k:z[k].mean() for k in METRICS}
        summ.update(n_sites=len(z),n_total_sequences=z.n_total.iloc[0],total_valid_observations=z.n_valid.sum(),total_changed=z.n_changed.sum(),mean_occupancy=z.occupancy.mean())
        cc=C[(C.scope==scope)&(C.dataset==g)]
        for k in ["chemical_class_match","charge_class_match","polarity_class_match","hbond_donor_match","hbond_acceptor_match"]:
            summ["changed_"+k]=np.average(cc[k],weights=cc["count"]) if len(cc) else np.nan
        summaries.append(dict(scope=scope,dataset=g,**summ))
    S=pd.DataFrame(summaries); output(S,O,"physicochemical_group_summary.csv")
    output(pd.DataFrame([dict(aa=x,hydropathy_KD=KD[x],residue_volume_A3=VOL[x],chemical_class=CLASS[x],charge_class=CHARGE[x],polarity_class=POLAR[x],aromatic=x in "FWYH",hbond_donor=x in DONOR,hbond_acceptor=x in ACCEPTOR) for x in AA]),O,"amino_acid_property_definitions.csv")
    # Full per-structure residue data, check actual QC target amino acids against the same human contact map.
    q=read(a.qc,"pocket_residue_QC.csv"); m=read(a.rmsd,"representative_membership.csv"); dev=read(a.rmsd,"residue_deviations.csv")
    assert not q.duplicated(["sequence_key","pdb_position"]).any() and len(q)==455*23
    assert not dev.duplicated(["sequence_key","threshold","pdb_position"]).any()
    q=q.merge(mapping,on="pdb_position",validate="many_to_one")
    assert (q.human_position==q.BTRC_position).all()
    for k in METRICS: q[k]=np.nan
    for idx,r in q.iterrows():
        if isinstance(r.target_aa,str) and r.target_aa in AA:
            for k,v in pair(r.BTRC_aa,r.target_aa).items(): q.at[idx,k]=float(v)
    output(q,O,"structure_residue_chemistry.csv")
    # Each structure is counted once per original study label and confidence threshold; no pooling across labels.
    keys=structure[(structure.dataset.isin(["A","B","C","D"])) & structure.analysis_pass].copy()
    assert not keys.duplicated(["dataset","threshold","sequence_key"]).any()
    join=keys[["dataset","threshold","sequence_key"]].merge(dev,on=["sequence_key","threshold"],validate="many_to_many").merge(q,on=["sequence_key","pdb_position"],validate="many_to_one")
    assert (join.plddt>=join.threshold).all()
    assert join.target_aa.notna().all()
    recon=join.groupby(["dataset","threshold","sequence_key"]).deviation_A.apply(lambda x:np.sqrt(np.mean(x*x))).rename("reconstructed").reset_index().merge(keys,on=["dataset","threshold","sequence_key"],validate="one_to_one")
    assert np.allclose(recon.reconstructed,recon.local_rmsd_A,atol=1e-7)
    scores=join.groupby(["dataset","threshold","pdb_position"]).agg(n=("sequence_key","size"),median_deviation_A=("deviation_A","median"),mean_plddt=("plddt","mean"),**{k:(k,"mean") for k in METRICS}).reset_index()
    output(scores,O,"structure_chemistry_by_residue.csv")
    sc=join.groupby(["dataset","threshold","sequence_key"]).agg(n_sites=("pdb_position","size"),**{k:(k,"mean") for k in METRICS}).reset_index()
    sc=sc.merge(keys,on=["dataset","threshold","sequence_key"],validate="one_to_one")
    output(sc,O,"structure_chemistry_by_model.csv")
    # Outlier triage uses supplied local fit and fit-independent pairwise distances, not new coordinate fits.
    c=sc[sc.dataset=="C"].copy(); cx=c.pivot(index="sequence_key",columns="threshold",values="local_rmsd_A").rename(columns=lambda t:f"RMSD_{t}_A")
    base=c[c.threshold==70].merge(cx,on="sequence_key",validate="one_to_one")
    species=m[m.study_group=="C"].groupby("sequence_key").agg(species=("species",lambda x:";".join(sorted(set(x.astype(str))))),taxonomic_group=("group",lambda x:";".join(sorted(set(x.astype(str))))),representative_accessions=("representative_accession",lambda x:";".join(sorted(set(x.astype(str))))))
    base=base.merge(species,on="sequence_key",how="left",validate="one_to_one")
    base["review_flag"]=base.local_rmsd_A>=1
    base["persists_at_90"]=np.where(base.RMSD_90_A.isna(),"NOT_PASSED_90",np.where(base.RMSD_90_A>=1,"YES","NO"))
    base=base.sort_values("local_rmsd_A",ascending=False)
    # Cross-check previously assigned coordinates against prior orthology/domain mapping
    # and shared MSA. These are related mappings, not independent proof of homology.
    cand=read(a.orthology,"orthology_candidates.csv")
    region=read(a.orthology,"region_audit.csv").set_index("scan_id")
    with zipfile.ZipFile(a.orthology) as zz:
        nm=[n for n in zz.namelist() if n.endswith("/WD40_alignment.fasta")][0]
        seqs={}; name=None
        for line in zz.read(nm).decode().splitlines():
            if line.startswith(">"):
                name=line[1:].split()[0]; assert name not in seqs; seqs[name]=""
            elif line.strip(): seqs[name]+=line.strip().upper()
    ref=seqs["S000002"]; start=int(region.loc["S000002","start"])
    pos=start-1; refcols={}
    for i,aa in enumerate(ref):
        if aa!="-": pos+=1; refcols[pos]=i
    audit=[]
    for r in cand[cand.sequence_hash.isin(base.sequence_key)].itertuples():
        qq=q[q.sequence_key==r.sequence_hash]; target=seqs[r.scan_id]
        st=int(region.loc[r.scan_id,"start"]); en=int(region.loc[r.scan_id,"end"]); assert target.replace("-","")==r.sequence[st-1:en]
        mp={int(x.split(":")[0]):int(x.split(":")[1]) for x in str(r.pocket_mapping).split(";") if ":" in x}
        tpos=st-1; tp={}
        for i,aa in enumerate(target):
            if aa!="-": tpos+=1; tp[i]=tpos
        mismap=msamap=bad_aa=0
        for x in qq.itertuples():
            actual=None if pd.isna(x.target_position) else int(x.target_position)
            mismap+=actual!=mp.get(x.human_position)
            msamap+=actual!=tp.get(refcols[x.human_position])
            bad_aa+=actual is not None and r.sequence[actual-1]!=x.target_aa
        overlap=[(x,y) for x,y in zip(ref,target) if x!="-" and y!="-"]
        audit.append(dict(sequence_key=r.sequence_hash,accession=r.accession,scan_id=r.scan_id,orthology_verdict=r.orthology_verdict,validation_status=r.validation_status,WD40_branch=r.WD40_branch,wd40_identity_aligned=sum(x==y for x,y in overlap)/len(overlap),wd40_aligned_n=len(overlap),prior_mapping_mismatch=mismap,shared_msa_mapping_mismatch=msamap,target_aa_mismatch=bad_aa))
    audit=pd.DataFrame(audit); assert set(audit.sequence_key)==set(base.sequence_key)
    output(audit,O,"group_C_orthology_mapping_audit.csv")
    aaudit=audit.groupby("sequence_key").agg(orthology_verdict=("orthology_verdict",lambda x:";".join(sorted(set(x)))),validation_status=("validation_status",lambda x:";".join(sorted(set(x)))),WD40_branch=("WD40_branch",lambda x:";".join(sorted(set(x)))),wd40_identity_aligned=("wd40_identity_aligned","min"),prior_mapping_mismatch=("prior_mapping_mismatch","max"),shared_msa_mapping_mismatch=("shared_msa_mapping_mismatch","max"),target_aa_mismatch=("target_aa_mismatch","max")).reset_index()
    base=base.merge(aaudit,on="sequence_key",validate="one_to_one")
    base["review_category"]=np.select([(base.prior_mapping_mismatch>0)|(base.shared_msa_mapping_mismatch>0)|(base.target_aa_mismatch>0),base.review_flag],["mapping_disagreement_review","divergent_candidate_review"],default="no_RMSD_or_mapping_flag")
    # No row is discarded. Even the unflagged group C candidates are provisional.
    output(base,O,"group_C_all_models_review.csv")
    outliers=base[base.review_flag].copy()
    detail=join[(join.dataset=="C")&(join.threshold==70)&join.sequence_key.isin(outliers.sequence_key)].copy()
    detail["squared_deviation_fraction"]=detail.deviation_A**2/detail.groupby("sequence_key").deviation_A.transform(lambda v:(v*v).sum())
    detail=detail.sort_values(["sequence_key","deviation_A"],ascending=[True,False])
    tops=detail.groupby("sequence_key").head(3).copy()
    tops["label"]=tops.BTRC_aa+tops.pdb_position.astype(str)+":"+tops.target_aa+" ("+tops.deviation_A.round(2).astype(str)+" A)"
    top=tops.groupby("sequence_key").agg(top_three_deviation_sites=("label",lambda x:"; ".join(x)),top_three_squared_fraction=("squared_deviation_fraction","sum"))
    outliers=outliers.merge(top,on="sequence_key",validate="one_to_one")
    output(outliers,O,"group_C_outliers_priority.csv"); output(detail,O,"group_C_outlier_residue_details.csv")
    # Compare chemical profiles in C flagged vs other C structures on fitted residues; descriptive only.
    comp=base.groupby("review_flag").agg(n=("sequence_key","size"),median_rmsd_A=("local_rmsd_A","median"),median_pairwise_rmse_A=("pairwise_distance_rmse_A","median"),median_min_plddt=("pocket_min_plddt","median"),**{k:(k,"mean") for k in METRICS}).reset_index()
    output(comp,O,"group_C_outliers_vs_other.csv")
    correlations=[]
    for g,z in sc[sc.threshold==70].groupby("dataset"):
        for k in ["identity","chemical_class_match","charge_class_match","mean_abs_hydropathy_delta","mean_abs_volume_delta"]:
            rho=spearmanr(z[k],z.local_rmsd_A).statistic if z[k].nunique()>1 else np.nan
            correlations.append(dict(dataset=g,metric=k,n=len(z),rho=rho))
    output(pd.DataFrame(correlations),O,"structure_chemistry_correlations_descriptive.csv")
    # Figures: no inferential confidence bars; groups overlap.
    fig,ax=plt.subplots(figsize=(10,5))
    z=S[S.scope=="study_label"].set_index("dataset").loc[["A","B","C","D"]]
    z[["identity","chemical_class_match","charge_class_match","polarity_class_match","hydropathy_delta_le1","volume_delta_le20"]].mul(100).plot.bar(ax=ax)
    ax.set_ylim(0,105); ax.set_ylabel("Mean contact-position conservation (%)"); ax.set_xlabel("Study label"); ax.legend(fontsize=8,loc="lower center"); ax.tick_params(axis="x",rotation=0); fig.tight_layout(); fig.savefig(O/"chemical_conservation_by_group.png",dpi=200); plt.close(fig)
    z=P[(P.scope=="study_label")&(P.dataset=="C")].sort_values("pdb_position")
    labs=z.query_aa+z.pdb_position.astype(str)
    fig,ax=plt.subplots(figsize=(13,4))
    cols=["identity","chemical_class_match","charge_class_match","polarity_class_match","hbond_donor_match","hbond_acceptor_match","hydropathy_delta_le1","volume_delta_le20"]
    mat=z[cols].T.to_numpy(); im=ax.imshow(mat,aspect="auto",vmin=0,vmax=1,cmap="viridis")
    ax.set_xticks(range(23),labs,rotation=60); ax.set_yticks(range(len(cols)),cols); fig.colorbar(im,ax=ax,label="Fraction preserved"); ax.set_title("Group C: conservation at 23 reference contacts"); fig.tight_layout(); fig.savefig(O/"group_C_chemical_heatmap.png",dpi=200); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5))
    for flagged,col in [(False,"#377eb8"),(True,"#d95f02")]:
        z=base[base.review_flag==flagged]; ax.scatter(z.identity*100,z.local_rmsd_A,c=col,label=f"RMSD {'≥' if flagged else '<'} 1 Å",alpha=.75)
    ax.set_yscale("log"); ax.set_xlabel("Identity at fitted contacts (%)"); ax.set_ylabel("Local RMSD (Å, log scale)"); ax.legend(); fig.tight_layout(); fig.savefig(O/"group_C_identity_vs_RMSD.png",dpi=200); plt.close(fig)
    manifest=[dict(filename=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in [a.integrated,a.qc,a.rmsd,a.orthology]]
    output(pd.DataFrame(manifest),O,"input_manifest.csv")
    summary=dict(n_structure=455,n_pocket_sites=23,n_structure_fits=len(recon),n_C_70=len(base),n_C_review=len(outliers),n_C_review_persists_90=int((outliers.persists_at_90=="YES").sum()),n_C_review_no_90=int((outliers.persists_at_90=="NOT_PASSED_90").sum()))
    (O/"run_QC.json").write_text(json.dumps(summary,indent=2))
    print(S.to_string(index=False)); print(comp.to_string(index=False)); print(summary)
if __name__=="__main__": main()
