#!/usr/bin/env python3
"""Integrate supplied ConSurf results with precomputed pocket structural metrics."""
import argparse, hashlib, re, tarfile, zipfile, io, json, shutil
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FILES={"A":"1797366828_ConSurf.tar.gz","AB":"1797323930_ConSurf.tar.gz","ABC":"1797367717_ConSurf.tar.gz","D":"1797368687_ConSurf.tar.gz","DB":"1P22_A_ConSurfDB.tar.gz"}
SETS={"A":["A"],"B":["B"],"C":["C"],"D":["D"],"AB":["A","B"],"ABC":["A","B","C"],"ALL":["A","B","C","D"]}
AA3=dict(zip("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),"ACDEFGHIKLMNPQRSTVWY"))
def fasta(t):
    d={}; k=None
    for line in t.splitlines():
        if line.startswith(">"):
            k=line[1:].split()[0]; assert k not in d; d[k]=""
        elif line.strip():
            assert k is not None; d[k]+=line.strip().upper().replace(".","-")
    assert len(set(map(len,d.values())))==1
    return d
def readzip(z, name):
    n=[n for n in z.namelist() if n==name or n.endswith("/"+name)]
    assert len(n)==1,(name,n)
    return z.read(n[0]).decode()
def csv(z,name): return pd.read_csv(io.StringIO(readzip(z,name)))
def readtar(t,suffix):
    n=[n for n in t.getnames() if n.endswith(suffix)]
    assert len(n)==1,(suffix,n)
    return t.extractfile(n[0]).read().decode()
def grades(t):
    rows=[]
    for line in t.splitlines():
        p=[x.strip() for x in line.split("\t")]
        if len(p)!=10 or not p[0].isdigit(): continue
        if not re.fullmatch(r"[1-9]\*?",p[4].replace(" ","")): raise ValueError(p)
        n,N=map(int,p[8].split("/"))
        m=re.fullmatch(r"([A-Z]{3}):(-?\d+):(.+)",p[2])
        rows.append(dict(query_pos=int(p[0]),query_aa=p[1],atom_label=p[2],atom_pos=int(m[2]) if m else np.nan,atom_aa=AA3.get(m[1]) if m else None,atom_chain=m[3] if m else None,score=float(p[3]),grade=int(p[4][0]),low_confidence="*" in p[4],confidence_interval=p[5],exposure=p[6],functional_structural=p[7],server_n=n,server_total=N,server_variety=p[9]))
    df=pd.DataFrame(rows)
    assert df.query_pos.tolist()==list(range(1,len(df)+1))
    return df
def col_stats(aln,col,aa):
    counts=Counter(s[col-1] for s in aln.values())
    n=sum(v for k,v in counts.items() if k in AA3.values())
    return dict(msa_n=n,msa_total=len(aln),identity=counts[aa]/n if n else np.nan,occupancy=n/len(aln),counts=";".join(f"{k}:{v}" for k,v in sorted(counts.items())))
def qmap(seq,start):
    d={}; p=start-1
    for c,a in enumerate(seq,1):
        if a!="-": p+=1; d[p]=(c,a)
    return d
def save(df,out,name): df.to_csv(out/name,index=False)
def describe(x): return dict(n=len(x),mean=x.mean(),median=x.median(),q25=x.quantile(.25),q75=x.quantile(.75),min=x.min(),max=x.max())
def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--inputs",type=Path,required=True); ap.add_argument("--out",type=Path,required=True); args=ap.parse_args()
    I,O=args.inputs,args.out; O.mkdir(parents=True,exist_ok=True)
    Z=lambda n:zipfile.ZipFile(I/n)
    prep=Z("BTRC_ConSurf_inputs_results.zip"); orth=Z("BTRC_orthology_results.zip"); rms=Z("BTRC_RMSD_results.zip"); qc=Z("BTRC_structure_QC_results.zip")
    refs=csv(qc,"reference_mapping.csv"); ct=pd.read_csv(I/"beta_trcp_reference_contacts.csv"); ct=ct[ct.contact_4_5A]
    assert set(ct.residue_number)==set(refs.pdb_position) and len(refs)==23
    refs=refs.merge(ct[["residue_number","residue_name","min_distance_A"]],left_on="pdb_position",right_on="residue_number").drop(columns="residue_number")
    assert all(refs.residue_name.map(AA3)==refs.aa)
    shared=fasta(readzip(orth,"WD40_alignment.fasta")); region=csv(orth,"region_audit.csv").set_index("scan_id"); candidates=csv(orth,"orthology_candidates.csv")
    anchors={}
    for q,accession in [("S000002","Q9Y297"),("S000004","Q9UKB1")]:
        r=region.loc[q]; seq=candidates.loc[(candidates.scan_id==q)&(candidates.accession==accession),"sequence"].iloc[0]
        assert shared[q].replace("-","")==seq[int(r.start)-1:int(r.end)]
        anchors[q]=qmap(shared[q],int(r.start))
    rev={c:(p,a) for p,(c,a) in anchors["S000004"].items()}
    mapping=[]
    for r in refs.itertuples():
        c,a=anchors["S000002"][r.human_position]; assert a==r.aa
        d,da=rev.get(c,(None,None)); assert d is not None
        mapping.append(dict(pdb_position=r.pdb_position,BTRC_position=r.human_position,BTRC_aa=a,FBXW11_position=d,FBXW11_aa=da,shared_alignment_column=c,same_aa=a==da,contact_distance_A=r.min_distance_A))
    mapping=pd.DataFrame(mapping); save(mapping,O,"residue_mapping.csv")
    summ=csv(prep,"summary.csv").set_index("dataset"); alignaudit=[]; allrows=[]; pockets=[]; seq_subset=[]; composition=[]; aligned_sets={}
    audit=csv(prep,"selection_audit.csv").merge(candidates[["candidate_id","accession"]],on="candidate_id",validate="one_to_one")
    for g,fn in FILES.items():
        with tarfile.open(I/fn) as t:
            aln=fasta(readtar(t,"msa_fasta.aln")); gr=grades(readtar(t,"consurf_grades.txt")); tree=readtar(t,"TheTree.txt")
        if g=="DB":
            q="Input_seq_SEQRES_A"; start=1; expected=None
            qm=qmap(aln[q],start)
            assert "".join(gr.query_aa)==aln[q].replace("-","")
            # DB uses original experimental PDB residue numbering.
            match=gr[gr.atom_chain=="A"].merge(mapping,left_on="atom_pos",right_on="pdb_position")
            assert len(match)==23 and (match.query_aa==match.BTRC_aa).all() and (match.atom_aa==match.BTRC_aa).all()
            pmap=dict(zip(match.query_pos,match.pdb_position))
            pos_to_full={p:np.nan for p in qm}; col_by_pos={p:c for p,(c,a) in qm.items()}
            leaves=re.findall(r"(?<=[(,])\s*([^():,]+):",tree)
            tree_match=Counter(leaves)==Counter(aln.keys()); assert tree_match
            exact=None; atom_bad=None
        else:
            q=summ.loc[g,"query_id"]; expected=fasta(readzip(prep,f"{g}/alignment.fasta"))
            assert aln==expected, f"MSA differs {g}"
            assert len(aln)==summ.loc[g,"unique_WD40_sequences"]
            tree_ids=re.findall(r"(?<=[(,])\s*(S\d+)\s*:",tree)
            tree_match=Counter(tree_ids)==Counter(aln.keys()); assert tree_match,(g,len(tree_ids))
            start=int(region.loc[q,"start"]); qm=qmap(aln[q],start)
            rc=csv(prep,f"{g}/reference_columns.csv")
            assert len(rc)==len(aln[q])
            assert list(rc.reference_aa)==list(aln[q])
            assert dict(zip(rc.dropna(subset=["reference_position"]).reference_position.astype(int),rc.dropna(subset=["reference_position"]).alignment_column))=={p:c for p,(c,a) in qm.items()}
            assert aln[q].replace("-","")==shared[q].replace("-","")
            assert "".join(gr.query_aa)==aln[q].replace("-","")
            col_by_pos={i:c for i,(p,(c,a)) in enumerate(qm.items(),1)}
            pos_to_full={i:p for i,p in enumerate(qm,1)}
            lookup=dict(zip(mapping.FBXW11_position if g=="D" else mapping.BTRC_position,mapping.pdb_position))
            pmap={i:lookup[p] for i,p in pos_to_full.items() if p in lookup}
            assert len(pmap)==23
            exact=True
            aligned_sets[g]=set(s.replace("-","") for s in aln.values())
            # Use full candidate identity, not scan_id alone (some sequences recur).
            mem=csv(prep,f"{g}/membership.csv").merge(audit[["scan_id","accession","taxid","group","reason"]],on=["scan_id","accession","taxid"],how="left",validate="one_to_one")
            assert mem.group.notna().all() and (mem.reason=="eligible").all()
            assert set(mem.alignment_id).issubset(aln)
            for label,block in mem.groupby("group"):
                ids=set(block.alignment_id); subaln={i:aln[i] for i in ids}
                composition.append(dict(dataset=g,study_group=label,taxon_members=len(block),n_unique_alignment_ids=len(ids),forced_query_in_subgroup=q in ids))
                for querypos,pdbpos in pmap.items():
                    aa=gr.loc[gr.query_pos==querypos,"query_aa"].iloc[0]
                    seq_subset.append(dict(dataset=g,study_group=label,pdb_position=pdbpos,**col_stats(subaln,col_by_pos[querypos],aa)))
            # Count mismatches vs expected experimental numbering (BTRC) / AF full numbering (D).
            atom_bad=sum(1 for r in gr.itertuples() if pd.notna(r.atom_pos) and (r.atom_pos!=pos_to_full[r.query_pos]-(0 if g=="D" else 36) or r.atom_aa!=r.query_aa))
        for r in gr.to_dict("records"):
            p=r["query_pos"]; col=col_by_pos[p]; stats=col_stats(aln,col,r["query_aa"])
            record=dict(dataset=g,query_id=q,reference_position=pos_to_full[p],alignment_column=col,pdb_position=pmap.get(p,np.nan),**r,**stats)
            allrows.append(record)
            if p in pmap:
                pockets.append(record)
        ar=pd.DataFrame([r for r in allrows if r["dataset"]==g])
        alignaudit.append(dict(dataset=g,query=q,n_sequences=len(aln),alignment_columns=len(aln[q]),query_length=len(gr),exact_input_alignment=exact,tree_leaf_ids_match=tree_match,grades_query_sequence_match=True,pocket_residues_mapped=len(pmap),atom_number_or_aa_mismatch_expected=atom_bad,msa_count_difference_rows=int((ar.msa_n!=ar.server_n).sum()),server_total_match=bool((ar.server_total==len(aln)).all())))
    save(pd.DataFrame(composition),O,"consurf_membership_composition.csv")
    save(pd.DataFrame(seq_subset),O,"sequence_identity_by_study_group.csv")
    save(pd.DataFrame([dict(group1=x,group2=y,shared_unique_regions=len(a&b),group1_unique=len(a),group2_unique=len(b)) for x,a in aligned_sets.items() for y,b in aligned_sets.items()]),O,"consurf_sequence_overlap.csv")
    allrows=pd.DataFrame(allrows); p=pd.DataFrame(pockets).merge(mapping,on="pdb_position",validate="many_to_one")
    assert (p.query_aa==np.where(p.dataset=="D",p.FBXW11_aa,p.BTRC_aa)).all()
    save(pd.DataFrame(alignaudit),O,"alignment_QC.csv"); save(allrows,O,"all_consurf_positions.csv"); save(p,O,"pocket_consurf_long.csv")
    cs=[]
    for g,d in p.groupby("dataset",sort=False):
        reliable=d[~d.low_confidence]; bg=allrows[(allrows.dataset==g)&allrows.pdb_position.isna()&~allrows.low_confidence]
        cs.append(dict(dataset=g,n_sequences=d.msa_total.iloc[0],n_sites=len(d),grade9=int((d.grade==9).sum()),grade8_9=int((d.grade>=8).sum()),mean_grade=d.grade.mean(),low_confidence=int(d.low_confidence.sum()),reliable_n=len(reliable),reliable_grade8_9=int((reliable.grade>=8).sum()),mean_reliable_grade=reliable.grade.mean(),mean_identity=d.identity.mean(),mean_occupancy=d.occupancy.mean(),background_reliable_n=len(bg),background_mean_grade=bg.grade.mean(),background_grade8_9_fraction=(bg.grade>=8).mean()))
    cs=pd.DataFrame(cs); save(cs,O,"consurf_group_summary.csv")
    # Structure metrics: deduplicate sequence keys within each group union; a key can belong to multiple exclusive study labels.
    s=csv(rms,"rmsd_summary.csv"); dev=csv(rms,"residue_deviations.csv"); m=csv(rms,"representative_membership.csv"); qcr=csv(qc,"pocket_residue_QC.csv")
    assert s.sequence_key.nunique()==455 and not s.duplicated(["sequence_key","threshold"]).any()
    assert not dev.duplicated(["sequence_key","threshold","pdb_position"]).any()
    assert not qcr.duplicated(["sequence_key","pdb_position"]).any()
    assert set(s.sequence_key)==set(m.sequence_key)==set(qcr.sequence_key)
    assert set(dev.pdb_position)==set(mapping.pdb_position)
    # Reconstruction crosscheck on every available fit, independently from group aggregation.
    check=dev.groupby(["sequence_key","threshold"]).deviation_A.agg(n="size",rms=lambda x:np.sqrt(np.mean(x*x))).reset_index().merge(s,on=["sequence_key","threshold"])
    err=(check.rms-check.local_rmsd_A).abs(); assert err.max()<1e-7 and (check.n==check.n_residues).all()
    memberships=m[["sequence_key","study_group"]].drop_duplicates()
    wide=memberships.assign(v=1).pivot(index="sequence_key",columns="study_group",values="v").fillna(0).astype(int)
    wide.to_csv(O/"structure_group_membership.csv")
    overlap=wide.T@wide; overlap.to_csv(O/"structure_group_overlap.csv")
    rs=[]; rr=[]; samples=[]
    for g,groups in SETS.items():
        keys=set(memberships[memberships.study_group.isin(groups)].sequence_key)
        for th in [0,70,90]:
            ss=s[(s.threshold==th)&s.sequence_key.isin(keys)]
            good=ss[ss.analysis_pass].copy()
            samples.append(good.assign(dataset=g))
            sub=dev[(dev.threshold==th)&dev.sequence_key.isin(good.sequence_key)].merge(qcr[["sequence_key","pdb_position","plddt","target_aa"]],on=["sequence_key","pdb_position"],validate="many_to_one")
            if th: assert (sub.plddt>=th).all()
            rs.append(dict(dataset=g,threshold=th,n_total=len(ss),n_pass=len(good),mean_pocket_plddt=good.pocket_mean_plddt.mean(),**describe(good.local_rmsd_A),pairwise_rmse_median=good.pairwise_distance_rmse_A.median()))
            for pos,d in sub.groupby("pdb_position"):
                a=mapping.set_index("pdb_position").loc[pos,"BTRC_aa"]
                rr.append(dict(dataset=g,threshold=th,pdb_position=pos,coverage=len(d)/len(good),mean_plddt=d.plddt.mean(),structural_identity_to_BTRC=(d.target_aa==a).mean(),**describe(d.deviation_A)))
    rs=pd.DataFrame(rs); rr=pd.DataFrame(rr); save(rs,O,"rmsd_group_summary.csv"); save(rr,O,"residue_deviation_summary.csv"); save(pd.concat(samples),O,"structure_metrics_by_group.csv")
    save(pd.concat(samples).query("dataset == 'ALL' and local_rmsd_A >= 1").sort_values(["threshold","local_rmsd_A"],ascending=[True,False]).merge(memberships.groupby("sequence_key").study_group.agg(";".join).rename("study_labels"),on="sequence_key"),O,"structural_outliers_review.csv")
    # Primary integration is same group label, pLDDT70; DB is compared to ABC descriptively only.
    integ=p[p.dataset!="DB"].merge(rr[rr.threshold==70],on=["dataset","pdb_position"],validate="one_to_one",suffixes=("","_deviation"))
    db=p[p.dataset=="DB"][["pdb_position","grade","score","low_confidence"]].rename(columns={"grade":"DB_grade","score":"DB_score","low_confidence":"DB_low_confidence"})
    integ=integ.merge(db,on="pdb_position",validate="many_to_one"); integ["grade_minus_DB"]=integ.grade-integ.DB_grade
    save(integ,O,"integrated_residue_table.csv")
    metrics=[]
    for th in [0,70,90]:
        j=p[p.dataset!="DB"].merge(rr[rr.threshold==th],on=["dataset","pdb_position"])
        for g,d in j.groupby("dataset"):
            for filt in ["all","reliable"]:
                x=d if filt=="all" else d[~d.low_confidence]
                for metric in ["grade","score","identity"]:
                    rho=spearmanr(x[metric],x["median"]).statistic if x[metric].nunique()>1 else np.nan
                    metrics.append(dict(dataset=g,threshold=th,filter=filt,metric=metric,n=len(x),spearman_rho=rho))
    save(pd.DataFrame(metrics),O,"descriptive_correlations.csv")
    # Compare grade changes, avoid significance claims for nested groups.
    w=p.pivot(index="pdb_position",columns="dataset",values="grade").reset_index().merge(mapping,on="pdb_position")
    for g in ["A","AB","ABC","D"]:
        w[g+"_minus_DB"]=w[g]-w.DB
    w["ABC_minus_A"]=w.ABC-w.A; w["D_minus_ABC"]=w.D-w.ABC
    save(w,O,"grade_comparison.csv")
    # Visualizations.
    labels=[f"{a}{i}" for a,i in zip(mapping.BTRC_aa,mapping.pdb_position)]
    order=["DB","A","AB","ABC","D"]
    mat=p.pivot(index="dataset",columns="pdb_position",values="grade").loc[order,mapping.pdb_position]
    star=p.pivot(index="dataset",columns="pdb_position",values="low_confidence").loc[order,mapping.pdb_position]
    fig,ax=plt.subplots(figsize=(15,4)); im=ax.imshow(mat,vmin=1,vmax=9,cmap="RdYlBu_r",aspect="auto")
    ax.set_xticks(range(23),labels,rotation=60); ax.set_yticks(range(5),order)
    for i in range(5):
        for j in range(23): ax.text(j,i,str(mat.iloc[i,j])+("*" if star.iloc[i,j] else ""),ha="center",va="center",fontsize=8,color="black")
    ax.set_title("ConSurf grades at 23 reference contacts (* low confidence)"); ax.set_xlabel("1P22 chain A residue"); fig.colorbar(im,ax=ax,label="Grade"); fig.tight_layout(); fig.savefig(O/"consurf_heatmap.png",dpi=200); plt.close(fig)
    fig,ax=plt.subplots(figsize=(14,5))
    for g in ["A","B","C","D"]:
        d=rr[(rr.dataset==g)&(rr.threshold==70)].set_index("pdb_position").loc[mapping.pdb_position]
        ax.plot(range(23),d["median"],marker="o",label=g)
    ax.set_xticks(range(23),labels,rotation=60); ax.set_ylabel("Median C-alpha deviation (Å)"); ax.set_title("Per-residue deviations after local pocket fit (pLDDT ≥70)"); ax.legend(); fig.tight_layout(); fig.savefig(O/"residue_deviations.png",dpi=200); plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(10,8))
    for g,ax in zip(["A","AB","ABC","D"],axs.flat):
        d=integ[integ.dataset==g]
        for low,mark in [(False,"o"),(True,"x")]:
            u=d[d.low_confidence==low]; ax.scatter(u.grade,u["median"],marker=mark,label="low confidence" if low else "reliable")
        ax.set_title(g); ax.set_xlabel("ConSurf grade"); ax.set_ylabel("Median deviation (Å)"); ax.set_xticks(range(1,10)); ax.legend(fontsize=8)
    fig.suptitle("Sequence versus structural conservation (23 contacts; descriptive)"); fig.tight_layout(); fig.savefig(O/"consurf_vs_structure.png",dpi=200); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5)); x=[pd.concat(samples).query("dataset == @g and threshold == 70").local_rmsd_A.to_numpy() for g in ["A","B","C","D"]]
    ax.boxplot(x,tick_labels=["A","B","C","D"],showfliers=True); ax.set_yscale("log"); ax.set_ylabel("Local pocket RMSD (Å, log scale)"); ax.set_title("Structural RMSD by study label (pLDDT ≥70)"); fig.tight_layout(); fig.savefig(O/"rmsd_by_group.png",dpi=200); plt.close(fig)
    save(pd.DataFrame([dict(filename=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(I.iterdir()) if f.is_file()]),O,"input_manifest.csv")
    (O/"structural_QC.json").write_text(json.dumps(dict(unique_structures=455,reconstructed_fits=len(check),max_rmsd_reconstruction_error_A=float(err.max()),group_overlap=overlap.to_dict()),indent=2))
    print(cs.to_string(index=False)); print(rs[rs.threshold==70].to_string(index=False)); print(pd.DataFrame(alignaudit).to_string(index=False)); print(mapping.to_string(index=False))
if __name__=="__main__": main()
