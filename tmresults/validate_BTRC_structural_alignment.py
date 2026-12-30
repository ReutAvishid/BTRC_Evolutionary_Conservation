#!/usr/bin/env python3
"""Independent TM-align on WD40 coordinate fragments; compare prior pocket mapping.
Input archives are the original project files. Reference chain A of 1P22.
"""
import argparse, io, zipfile, re, hashlib, json, subprocess, tempfile, os, shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AA3=dict(zip("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),"ACDEFGHIKLMNPQRSTVWY"))
AA1={v:k for k,v in AA3.items()}
def zread(path,name):
    with zipfile.ZipFile(path) as z:
        ns=[n for n in z.namelist() if n.rsplit("/",1)[-1]==name]
        if len(ns)!=1: raise ValueError((name,ns))
        return z.read(ns[0])
def csv(path,name): return pd.read_csv(io.BytesIO(zread(path,name)))
def atom_ca(data,chain=None,ref=False):
    d=MMCIF2Dict(io.StringIO(data.decode()))
    pre="_atom_site."
    def col(k): return d[pre+k]
    # Reference uses author numbering; AF models use label sequence positions.
    keys=col("auth_seq_id" if ref else "label_seq_id")
    result={}; chains=set()
    for i,atom in enumerate(col("label_atom_id")):
        if atom!="CA" or col("group_PDB")[i]!="ATOM" or col("pdbx_PDB_model_num")[i]!="1": continue
        if chain is not None and col("auth_asym_id")[i]!=chain: continue
        if col("label_alt_id")[i] not in (".","?","A"): continue
        if ref and col("pdbx_PDB_ins_code")[i] not in (".","?"): raise ValueError("Insertion code in reference; manual review")
        pos=int(keys[i]); aa=AA3.get(col("label_comp_id")[i])
        if aa is None: raise ValueError("Noncanonical CA "+str(pos))
        coord=np.array([float(col(k)[i]) for k in ("Cartn_x","Cartn_y","Cartn_z")])
        if pos in result: raise ValueError(f"Repeated CA at {pos}")
        result[pos]=(aa,coord,float(col("B_iso_or_equiv")[i]))
        chains.add(col("auth_asym_id")[i])
    if len(chains)!=1: raise ValueError(f"Expected single chain: {chains}")
    return result
def pdb(path,rows):
    # Synthetic monotonically consecutive indices avoid author-number gaps; retain map in memory.
    with open(path,"w") as f:
        for i,(pos,(aa,xyz,b)) in enumerate(rows.items(),1):
            x,y,z=xyz
            f.write(f"ATOM  {i:5d}  CA  {AA1[aa]:3s} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}           C  \n")
        f.write("TER\nEND\n")
def parse(output,matrix,tar,ref):
    pat=r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+),\s*Seq_ID=n_identical/n_aligned=\s*([\d.]+)"
    m=re.search(pat,output)
    if not m: raise ValueError("TM-align statistics not found")
    n, rms, seqid=int(m[1]),float(m[2]),float(m[3])
    scores=re.findall(r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_([12])",output)
    if len(scores)!=2: raise ValueError("TM scores not found")
    tm={int(k):float(v) for v,k in scores}
    ls=output.splitlines(); i=next(i for i,l in enumerate(ls) if "denotes residue pairs" in l or "denotes aligned residue pairs" in l)
    a,marks,b=ls[i+1:i+4]; a=a.strip(); b=b.strip()
    if len(a)!=len(b) or a.replace("-","")!="".join(x[0] for x in tar.values()) or b.replace("-","")!="".join(x[0] for x in ref.values()): raise ValueError("TM-align output sequence differs from input")
    kv=list(tar); rv=list(ref); ti=ri=0; pairs={}
    for x,y in zip(a,b):
        if x!="-" and y!="-": pairs[rv[ri]]=kv[ti]
        ti+=x!="-"; ri+=y!="-"
    if len(pairs)!=n: raise ValueError("Alignment count mismatch")
    rows=[]
    for line in matrix.splitlines():
        k=line.split()
        if len(k)==5 and k[0] in ("0","1","2"): rows.append([float(v) for v in k[1:]])
    if len(rows)!=3: raise ValueError("Matrix parse error")
    mat=np.array(rows); t=mat[:,0]; u=mat[:,1:]
    assert np.allclose(u@u.T,np.eye(3),atol=1e-5) and np.linalg.det(u)>0.999
    dist=lambda p,q: float(np.linalg.norm(t+u@tar[q][1]-ref[p][1]))
    rms_check=np.sqrt(np.mean([dist(p,q)**2 for p,q in pairs.items()]))
    # TM-align optimizes TM-score, not the least-squares objective used for printed RMSD.
    X=np.array([tar[q][1] for p,q in pairs.items()]); Y=np.array([ref[p][1] for p,q in pairs.items()])
    Xc=X-X.mean(0); Yc=Y-Y.mean(0); V,sv,W=np.linalg.svd(Xc.T@Yc); D=np.eye(3); D[-1,-1]=np.linalg.det(V@W); R=V@D@W
    ls_rms=float(np.sqrt(np.mean(np.sum((Xc@R-Yc)**2,axis=1))))
    if abs(ls_rms-rms)>.02: raise ValueError(f"Least-squares RMSD mismatch {ls_rms} vs {rms}")
    if rms_check+1e-6<ls_rms: raise ValueError("TM rotation RMSD less than least-squares optimum")
    sid=sum(tar[q][0]==ref[p][0] for p,q in pairs.items())/n
    if abs(sid-seqid)>.001: raise ValueError("Sequence identity mismatch")
    return pairs,dist,dict(aligned_n=n,domain_RMSD_A=rms,recomputed_domain_RMSD_A=ls_rms,TM_transform_domain_RMSD_A=rms_check,TM_reference=tm[2],TM_target=tm[1],aligned_seq_identity=sid),a,marks,b
def worker(job):
    key,acc,sequence,start,end,member,structure_path,reference_path,exe,ref,pocket,qc,raw_path=job
    try:
        with zipfile.ZipFile(structure_path) as z: ca=atom_ca(z.read(member))
        assert all(p<=len(sequence) and p>=1 and sequence[p-1]==x[0] for p,x in ca.items())
        # Verify exact original coordinate positions to rule out mismatched structure files.
        qcpos={int(r["pdb_position"]):r for r in qc}
        old_verified=0
        for r in qc:
            p=r["target_position"]
            if pd.notna(p) and r["CA_present"]:
                p=int(p)
                if p not in ca or ca[p][0]!=r["target_aa"] or not np.allclose(ca[p][1],[r["x"],r["y"],r["z"]],atol=.002): raise ValueError("Original QC coordinates disagree with structure")
                old_verified+=1
        tar={p:ca[p] for p in sorted(ca) if start<=p<=end}
        if len(tar)<50: raise ValueError("Insufficient domain CA")
        with tempfile.TemporaryDirectory() as td:
            tp=Path(td)/"target.pdb"; mx=Path(td)/"matrix.txt"; pdb(tp,tar)
            run=subprocess.run([exe,str(tp),reference_path,"-m",str(mx)],capture_output=True,text=True,timeout=180,check=True)
            matrix=mx.read_text()
            pairs,dist,stats,a,m,b=parse(run.stdout,matrix,tar,ref)
        out=Path(raw_path)/(key+".txt")
        out.write_text(run.stdout+"\n"+matrix)
        details=[]
        for pp,ra in pocket:
            q=qcpos[pp]; prior=None if pd.isna(q["target_position"]) else int(q["target_position"])
            new=pairs.get(pp); both=prior is not None and new is not None
            olddist=dist(pp,prior) if prior in tar else np.nan
            newdist=dist(pp,new) if new is not None else np.nan
            details.append(dict(sequence_key=key,accession=acc,pdb_position=pp,ref_aa=ra,prior_position=prior,prior_aa=q["target_aa"],prior_plddt=q["plddt"],struct_position=new,struct_aa=tar[new][0] if new is not None else None,struct_plddt=tar[new][2] if new is not None else np.nan,position_agreement=(prior==new) if both else None,prior_domainfit_deviation_A=olddist,struct_domainfit_deviation_A=newdist,struct_aa_identity=(tar[new][0]==ra) if new is not None else None))
        d=pd.DataFrame(details)
        both=d.prior_position.notna()&d.struct_position.notna()
        mapped=d.struct_position.notna()
        st=dict(sequence_key=key,accession=acc,status="PASS",error="",domain_start=start,domain_end=end,target_CA_n=len(tar),target_domain_expected_n=end-start+1,target_CA_coverage=len(tar)/(end-start+1),reference_CA_n=len(ref),old_QC_CA_verified=old_verified,**stats,ref_alignment_coverage=stats["aligned_n"]/len(ref),target_alignment_coverage=stats["aligned_n"]/len(tar),pocket_struct_mapped=int(mapped.sum()),pocket_prior_mapped=int(d.prior_position.notna().sum()),pocket_both_mapped=int(both.sum()),pocket_agree_n=int((d.position_agreement==True).sum()),pocket_agreement_both=float((d.position_agreement==True).sum()/both.sum()) if both.sum() else np.nan,pocket_agreement_all23=float((d.position_agreement==True).sum()/23),pocket_struct_identity=float((d.struct_aa_identity==True).sum()/mapped.sum()) if mapped.sum() else np.nan)
        for th in [0,70,90]:
            sel=d.struct_domainfit_deviation_A.notna() & (d.struct_plddt>=th)
            selold=d.prior_domainfit_deviation_A.notna() & (d.prior_plddt>=th)
            common=sel&selold
            st[f"new_n_{th}"]=int(sel.sum()); st[f"prior_n_{th}"]=int(selold.sum());st[f"common_n_{th}"]=int(common.sum())
            for label,mask,col in [("new",sel,"struct_domainfit_deviation_A"),("prior",selold,"prior_domainfit_deviation_A"),("new_common",common,"struct_domainfit_deviation_A"),("prior_common",common,"prior_domainfit_deviation_A")]:
                st[f"{label}_domainfit_pocket_RMSD_{th}_A"]=float(np.sqrt(np.mean(d.loc[mask,col]**2))) if mask.sum()>=19 else np.nan
        return st,details
    except Exception as e:
        return dict(sequence_key=key,accession=acc,status="FAILED",error=repr(e)),[]
def main():
    p=argparse.ArgumentParser()
    for k in ["structures","reference","orthology","qc","rmsd","integrated","physchem","out"]: p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--tmalign",default="TMalign"); p.add_argument("--workers",type=int,default=4)
    a=p.parse_args(); O=a.out.resolve(); O.mkdir(parents=True,exist_ok=True); raw=O/"TM_align_raw";raw.mkdir(exist_ok=True)
    exe=shutil.which(a.tmalign) or str(Path(a.tmalign).resolve()); assert Path(exe).is_file(),exe
    cand=csv(a.orthology,"orthology_candidates.csv"); reg=csv(a.orthology,"region_audit.csv"); c=cand.merge(reg[["scan_id","start","end"]],on="scan_id",validate="many_to_one")
    q=csv(a.qc,"pocket_residue_QC.csv"); membership=csv(a.integrated,"structure_group_membership.csv"); mp=csv(a.integrated,"residue_mapping.csv")
    assert len(membership)==455 and len(q)==455*23 and not q.duplicated(["sequence_key","pdb_position"]).any() and len(mp)==23
    keys=set(membership.sequence_key); assert set(q.sequence_key)==keys
    refs=c[(c.accession=="Q9Y297")&(c.scan_id=="S000002")]; assert len(refs)==1
    rr=refs.iloc[0]; offsets=mp.BTRC_position-mp.pdb_position; assert offsets.nunique()==1; offset=int(offsets.iloc[0])
    ref_all=atom_ca(zread(a.reference,"1P22.cif"),chain="A",ref=True)
    ref={k:ref_all[k] for k in sorted(ref_all) if int(rr.start)<=k+offset<=int(rr.end)}
    assert all(rr.sequence[k+offset-1]==v[0] for k,v in ref.items())
    pocket=list(zip(mp.pdb_position,mp.BTRC_aa)); assert all(ref[p][0]==aa for p,aa in pocket)
    refpath=O/"reference_1P22_WD40_CA.pdb"; pdb(refpath,ref)
    pd.DataFrame([dict(pdb_position=k,human_position=k+offset,aa=v[0],x=v[1][0],y=v[1][1],z=v[1][2]) for k,v in ref.items()]).to_csv(O/"reference_coordinate_index.csv",index=False)
    with zipfile.ZipFile(a.structures) as z: members={Path(n).stem:n for n in z.namelist() if n.endswith(".cif")}
    assert set(members)==keys,(len(members),len(keys))
    jobs=[]
    for key,z in q.groupby("sequence_key",sort=True):
        cc=c[c.sequence_hash==key]; assert len(cc)>0 and cc[["sequence","start","end"]].drop_duplicates().shape[0]==1
        r=cc.iloc[0]; assert hashlib.sha256(r.sequence.encode()).hexdigest()==key
        jobs.append((key,z.accession.iloc[0],r.sequence,int(r.start),int(r.end),members[key],str(a.structures.resolve()),str(refpath),exe,ref,pocket,z.to_dict("records"),str(raw)))
    print(f"Reference CA {len(ref)} / {int(rr.end-rr.start+1)} sequence positions, {len(jobs)} structures",flush=True)
    results=[]; details=[]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        fs=[pool.submit(worker,j) for j in jobs]
        for i,f in enumerate(as_completed(fs),1):
            st,d=f.result();results.append(st); details.extend(d)
            if i%25==0 or i==len(jobs): print(f"{i}/{len(jobs)} completed; {sum(x['status']=='PASS' for x in results)} successful",flush=True)
    s=pd.DataFrame(results).sort_values("sequence_key"); d=pd.DataFrame(details)
    s.to_csv(O/"TM_align_all_models.csv",index=False); d.to_csv(O/"pocket_mapping_comparison.csv",index=False)
    ok=s[s.status=="PASS"].copy(); assert len(d)==23*len(ok)
    old=csv(a.rmsd,"rmsd_summary.csv"); old=old[old.threshold==70][["sequence_key","local_rmsd_A","pairwise_distance_rmse_A","analysis_pass"]].rename(columns={"local_rmsd_A":"prior_local_pocket_RMSD70_A","analysis_pass":"prior_70_pass"})
    o=csv(a.physchem,"group_C_all_models_review.csv")[["sequence_key","review_flag","review_category","validation_status","species","taxonomic_group"]]
    # Model-level independent estimates with non-exclusive group membership.
    j=ok.merge(membership,on="sequence_key",validate="one_to_one").merge(old,on="sequence_key",validate="one_to_one").merge(o,on="sequence_key",how="left",validate="one_to_one")
    j["mapping_review"]=j.pocket_agree_n<23
    j["review_category_new"]=np.select([j.TM_reference<.5,j.pocket_struct_mapped<19,j.pocket_agree_n<23],["low_TM_review","low_pocket_coverage_review","mapping_difference_review"],default="no_structural_flag")
    j.to_csv(O/"TM_align_integrated_models.csv",index=False)
    cols=["TM_reference","TM_target","domain_RMSD_A","ref_alignment_coverage","target_alignment_coverage","pocket_agreement_all23","pocket_struct_identity","new_domainfit_pocket_RMSD_70_A","prior_domainfit_pocket_RMSD_70_A","new_common_domainfit_pocket_RMSD_70_A","prior_common_domainfit_pocket_RMSD_70_A"]
    sets={"A":["A"],"B":["B"],"C":["C"],"D":["D"],"AB":["A","B"],"ABC":["A","B","C"],"ALL":["A","B","C","D"]}
    gs=[]; prs=[]
    for g,labels in sets.items():
        z=j[j[labels].any(axis=1)]; n_expected=int(membership[labels].any(axis=1).sum())
        row=dict(group=g,n_expected=n_expected,n_pass=len(z),n_all23_agree=int((z.pocket_agree_n==23).sum()),n_TM_below_half=int((z.TM_reference<.5).sum()),n_pocket_under19=int((z.pocket_struct_mapped<19).sum()))
        for col in cols:
            row[col+"_median"]=z[col].median();row[col+"_mean"]=z[col].mean();row[col+"_n"]=int(z[col].notna().sum())
        gs.append(row)
        if len(z):
            dd=d[d.sequence_key.isin(z.sequence_key)]
            for pos,x in dd.groupby("pdb_position"):
                prs.append(dict(group=g,pdb_position=pos,n_models=len(x),n_new_mapped=int(x.struct_position.notna().sum()),n_both=int((x.struct_position.notna()&x.prior_position.notna()).sum()),n_agree=int((x.position_agreement==True).sum()),median_new_deviation_A=x.struct_domainfit_deviation_A.median(),median_prior_deviation_A=x.prior_domainfit_deviation_A.median()))
    pd.DataFrame(gs).to_csv(O/"TM_align_group_summary.csv",index=False);pd.DataFrame(prs).to_csv(O/"pocket_mapping_by_group_residue.csv",index=False)
    C=j[j.C==1].copy(); C.to_csv(O/"group_C_all_models_TM_align.csv",index=False)
    C[C.review_flag==True].sort_values("prior_local_pocket_RMSD70_A",ascending=False).to_csv(O/"group_C_prior_outliers_TM_align.csv",index=False)
    # Quantify positional shifts for both-mapped contacts; repeated WD40 blades may permit alternative registers.
    cd=d[d.sequence_key.isin(C.sequence_key)].dropna(subset=["struct_position","prior_position"]).copy()
    cd["position_shift"]=cd.struct_position-cd.prior_position
    shifts=cd.groupby("sequence_key").position_shift.agg(n_both="size",median_shift="median",min_shift="min",max_shift="max",n_shift_40_46=lambda x:int(x.between(40,46).sum())).reset_index()
    shifts=shifts.merge(C[["sequence_key","accession","review_flag","pocket_agree_n","TM_reference"]],on="sequence_key",validate="one_to_one")
    shifts.to_csv(O/"group_C_mapping_shift_summary.csv",index=False)
    Csum=[]
    for f,z in C.groupby("review_flag",dropna=False):
        Csum.append(dict(prior_RMSD_outlier=f,n=len(z),**{k:z[k].median() for k in cols},n_all23_agree=int((z.pocket_agree_n==23).sum())))
    pd.DataFrame(Csum).to_csv(O/"group_C_outlier_comparison.csv",index=False)
    fig,ax=plt.subplots(figsize=(8,5)); ax.boxplot([j[j[g]==1].TM_reference for g in "ABCD"],tick_labels=list("ABCD"));ax.set_ylabel("TM-score (reference-normalized)");ax.set_title("WD40 structural alignment");fig.tight_layout();fig.savefig(O/"TM_score_by_group.png",dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5)); ax.boxplot([j[j[g]==1].pocket_agreement_all23*100 for g in "ABCD"],tick_labels=list("ABCD"));ax.set_ylabel("Exact pocket mapping agreement (% of 23)");fig.tight_layout();fig.savefig(O/"mapping_agreement_by_group.png",dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5)); 
    for f,z in C.groupby("review_flag",dropna=False): ax.scatter(z.prior_common_domainfit_pocket_RMSD_70_A,z.new_common_domainfit_pocket_RMSD_70_A,label=f"Prior outlier: {f}",alpha=.7)
    ax.set_xlabel("Prior-map RMSD after WD40 fit (Å)");ax.set_ylabel("TM-map RMSD after same fit (Å)");ax.legend();fig.tight_layout();fig.savefig(O/"group_C_mapping_RMSD_comparison.png",dpi=180);plt.close(fig)
    (O/"run_QC.json").write_text(json.dumps(dict(total=len(s),passed=len(ok),failed=len(s)-len(ok),reference_CA=len(ref),reference_expected=int(rr.end-rr.start+1),pocket_sites=23,TM_align_sha256=hashlib.sha256(Path(exe).read_bytes()).hexdigest(),prior_QC_CA_verified=int(ok.old_QC_CA_verified.sum()),max_domain_RMSD_reconstruction_error_A=float((ok.domain_RMSD_A-ok.recomputed_domain_RMSD_A).abs().max())),indent=2))
    pd.DataFrame([dict(filename=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in [a.structures,a.reference,a.orthology,a.qc,a.rmsd,a.integrated,a.physchem]]).to_csv(O/"input_manifest.csv",index=False)
    print(pd.DataFrame(gs)[["group","n_expected","n_pass","n_all23_agree","TM_reference_median","domain_RMSD_A_median","pocket_agreement_all23_median"]].to_string(index=False),flush=True)
    print(pd.DataFrame(Csum).to_string(index=False),flush=True)
if __name__=="__main__": main()
