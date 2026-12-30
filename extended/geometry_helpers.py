#!/usr/bin/env python3
"""Geometry of a fixed substrate-contact region plus independently detected fpocket cavities.
All 455 structures; uses previous TM-align transforms; no ligand docking.
"""
import argparse, zipfile, io, re, hashlib, json, tempfile, subprocess, shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAD={"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80,"SE":1.90}
AA3=set("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split())
PROBE=1.4
def zread(path,name):
    with zipfile.ZipFile(path) as z:
        ns=[n for n in z.namelist() if n.rsplit("/",1)[-1]==name]
        assert len(ns)==1,(name,ns)
        return z.read(ns[0])
def table(z,n):return pd.read_csv(io.BytesIO(zread(z,n)))
def heavy(data,chain,ref=False,peptide=False):
    d=MMCIF2Dict(io.StringIO(data.decode()));pre="_atom_site."
    def col(k):return d[pre+k]
    rows=[];seen=set()
    for i,el in enumerate(col("type_symbol")):
        if el not in RAD or col("pdbx_PDB_model_num")[i]!="1" or col("auth_asym_id")[i]!=chain:continue
        if col("label_alt_id")[i] not in (".","?","A"):continue
        if not peptide and (col("group_PDB")[i]!="ATOM" or col("label_comp_id")[i] not in AA3):continue
        if peptide and col("label_comp_id")[i] not in AA3|{"SEP"}:continue
        pos=int(col("auth_seq_id" if ref else "label_seq_id")[i]); name=col("label_atom_id")[i]; key=(pos,name)
        if key in seen:raise ValueError("Duplicate atom "+str(key))
        seen.add(key)
        rows.append((pos,col("label_comp_id")[i],name,el,*[float(col(x)[i]) for x in ["Cartn_x","Cartn_y","Cartn_z"]],float(col("B_iso_or_equiv")[i])))
    assert len(rows)>0
    return pd.DataFrame(rows,columns=["pos","aa3","atom","el","x","y","z","b"])
def coords(df):return df[["x","y","z"]].to_numpy()
def transform(x,raw):
    lines=raw.splitlines();i=next(i for i,s in enumerate(lines) if "rotation matrix to rotate" in s)
    vals=[]
    for s in lines[i+1:i+7]:
        t=s.split()
        if len(t)==5 and t[0] in ("0","1","2"):vals.append([float(v) for v in t[1:]])
    assert len(vals)==3
    m=np.array(vals); U=m[:,1:]; assert np.allclose(U@U.T,np.eye(3),atol=1e-5) and np.linalg.det(U)>0.999
    return x@U.T+m[:,0]
def pdb(path,atoms):
    with open(path,"w") as f:
        for i,r in enumerate(atoms.itertuples(),1):
            nm=f" {r.atom:<3}" if len(r.atom)<4 and len(r.el)==1 else f"{r.atom:<4}"
            f.write(f"ATOM  {i:5d} {nm:4s} {r.aa3:3s} A{r.pos:4d}    {r.x:8.3f}{r.y:8.3f}{r.z:8.3f}  1.00{r.b:6.2f}          {r.el:>2s}\n")
        f.write("TER\nEND\n")
def makegrid(pep,spacing,maxradius):
    lo=np.floor((pep.min(0)-maxradius)/spacing)*spacing; hi=np.ceil((pep.max(0)+maxradius)/spacing)*spacing
    ax=[np.arange(lo[i],hi[i]+spacing/2,spacing) for i in range(3)]
    g=np.stack(np.meshgrid(*ax,indexing="ij"),axis=-1).reshape(-1,3)
    dst,ind=cKDTree(pep).query(g); keep=dst<=maxradius
    return g[keep],dst[keep],ind[keep]
def clearance(g,atoms):
    # Exact minimum distance to any heterogeneous-radius heavy atom, by element-specific KD trees.
    cl=np.full(len(g),np.inf)
    for e,x in atoms.groupby("el"):
        cl=np.minimum(cl,cKDTree(coords(x)).query(g)[0]-RAD[e])
    return cl
def fib(n=128):
    k=np.arange(n); z=1-2*(k+.5)/n; a=k*np.pi*(3-np.sqrt(5)); r=np.sqrt(1-z*z)
    return np.c_[r*np.cos(a),r*np.sin(a),z]
UNIT=fib()
def sasa(atoms,sites):
    # Shrake-Rupley on heavy atoms with explicit radii and 1.4 A probe.
    xyz=coords(atoms); rad=atoms.el.map(RAD).to_numpy()+PROBE; tree=cKDTree(xyz); total={}
    for i in np.where(atoms.pos.isin(sites).to_numpy())[0]:
        nbr=np.array(tree.query_ball_point(xyz[i],rad[i]+rad.max()),dtype=int); nbr=nbr[(nbr!=i)&(np.linalg.norm(xyz[nbr]-xyz[i],axis=1)<rad[nbr]+rad[i])]
        pts=xyz[i]+UNIT*rad[i]
        if len(nbr): free=~(cdist(pts,xyz[nbr],"sqeuclidean")<rad[nbr]**2).any(axis=1)
        else:free=np.ones(len(UNIT),bool)
        r=int(atoms.iloc[i].pos);total[r]=total.get(r,0)+float(4*np.pi*rad[i]**2*free.mean())
    return total
def compare(cl,rc,dst,zone,spacing,radius,probe):
    keep=dst<=radius; old=rc[keep]>=probe; new=cl[keep]>=probe; inter=(old&new).sum(); union=(old|new).sum()
    return dict(ROI_volume_A3=float(keep.sum()*spacing**3),reference_free_A3=float(old.sum()*spacing**3),free_A3=float(new.sum()*spacing**3),free_volume_ratio=float(new.sum()/old.sum()) if old.sum() else np.nan,free_Jaccard=float(inter/union) if union else np.nan,reference_free_retained=float(inter/old.sum()) if old.sum() else np.nan,reference_free_lost_A3=float((old&~new).sum()*spacing**3),new_free_gained_A3=float((new&~old).sum()*spacing**3))
def parse_fpocket(path):
    txt=path.read_text(); out={}
    for block in re.split(r"(?m)^Pocket\s+",txt)[1:]:
        i=int(re.match(r"(\d+)",block)[1]); row={}
        for l in block.splitlines()[1:]:
            if ":" in l:
                k,v=l.split(":",1)
                try:row[k.strip()]=float(v.strip())
                except ValueError:pass
        out[i]=row
    return out
def fpocket_run(atoms,pep,sites,exe):
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/"receptor.pdb";pdb(f,atoms)
        r=subprocess.run([exe,"-f",str(f),"-v","2500"],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=90)
        folder=Path(td)/"receptor_out"; info=folder/"receptor_info.txt"
        if r.returncode!=0 or not info.is_file():return "FAILED",[],None
        desc=parse_fpocket(info); rows=[]
        for i,values in desc.items():
            ap=folder/"pockets"/f"pocket{i}_atm.pdb";vp=folder/"pockets"/f"pocket{i}_vert.pqr"
            if not ap.is_file() or not vp.is_file():continue
            res=set(int(l[22:26]) for l in ap.read_text().splitlines() if l.startswith(("ATOM","HETATM")))
            vert=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in vp.read_text().splitlines() if l.startswith(("ATOM","HETATM"))])
            if not len(vert):continue
            vd=cKDTree(pep).query(vert)[0]; close=float((vd<=4.5).mean()); overlap=len(res&sites); union=len(res|sites)
            # Predeclared matching rule: at least 3 mapped contact residues and >=1 vertex within 4.5 A of reference-contact peptide atoms.
            j=overlap/union if union else 0
            valid=overlap>=3 and close>0
            rows.append(dict(pocket_id=i,n_contact_overlap=overlap,residue_jaccard=j,vertex_near_fraction=close,min_vertex_peptide_dist_A=float(vd.min()),match_score=j*close,eligible=valid,**values))
        eligible=[x for x in rows if x["eligible"]]
        best=max(eligible,key=lambda x:(x["match_score"],x["n_contact_overlap"],-x["pocket_id"])) if eligible else None
        return ("MATCH" if best else "NO_MATCH"),rows,best
def worker(job):
    key,member,src,raw,st,mp,ref_sites,pep,grids,ref_sasa,exe=job
    try:
        with zipfile.ZipFile(src) as z:data=z.read(member)
        at=heavy(data,"A")
        at[["x","y","z"]]=transform(coords(at),raw)
        at=at[at.pos.between(int(st["domain_start"]),int(st["domain_end"]))].reset_index(drop=True)
        refmap={int(r["pdb_position"]):int(r["struct_position"]) for r in mp if pd.notna(r["struct_position"])}
        prior={int(r["pdb_position"]):int(r["prior_position"]) for r in mp if pd.notna(r["prior_position"])}
        ca=at[at.atom=="CA"].set_index("pos")
        assert set(refmap.values()).issubset(ca.index)
        assert ca.index.is_unique
        # Verify mapped CA deviations against independently recorded TM-align results.
        refxyz={r[0]:np.array(r[1:]) for r in ref_sites}
        for r in mp:
            if pd.notna(r["struct_position"]):
                p=int(r["pdb_position"]); t=int(r["struct_position"])
                v=np.linalg.norm(ca.loc[t,["x","y","z"]].to_numpy(float)-refxyz[p])
                assert abs(v-r["struct_domainfit_deviation_A"])<.002
        row=dict(sequence_key=key,accession=st["accession"],status="PASS",error="",n_heavy_atoms=len(at),n_CA=len(ca),n_mapped=len(refmap),n_mapped_ge70=int(sum(ca.loc[t,"b"]>=70 for t in refmap.values())))
        zones=[]; res=[]
        for spacing,g,dst,zone,rc in grids:
            cl=clearance(g,at)
            for radius in [4,5]:
                for probe in [0,1.4]:
                    d=compare(cl,rc,dst,zone,spacing,radius,probe)
                    if spacing==.75 and radius==4 and probe==1.4:row.update(d)
                    zones.append(dict(sequence_key=key,spacing_A=spacing,ROI_radius_A=radius,probe_A=probe,zone="ALL",**d))
            if spacing==.75:
                for z in sorted(set(zone)):
                    mask=zone==z
                    zones.append(dict(sequence_key=key,spacing_A=spacing,ROI_radius_A=4,probe_A=1.4,zone=str(z),**compare(cl[mask],rc[mask],dst[mask],zone[mask],spacing,4,1.4)))
        ss=sasa(at,set(refmap.values())|set(prior.values()))
        for p,t in refmap.items():
            rr=next(r for r in mp if int(r["pdb_position"])==p)
            res.append(dict(sequence_key=key,pdb_position=p,target_position=t,plddt=ca.loc[t,"b"],SASA_A2=ss[t],reference_SASA_A2=ref_sasa[p],SASA_delta_A2=ss[t]-ref_sasa[p],prior_target_position=prior.get(p),prior_SASA_A2=ss.get(prior.get(p),np.nan),mapping_agreement=rr["position_agreement"]))
        row.update(mapped_SASA_A2=sum(ss[t] for t in refmap.values()),reference_same_sites_SASA_A2=sum(ref_sasa[p] for p in refmap))
        row["mapped_SASA_ratio"]=row["mapped_SASA_A2"]/row["reference_same_sites_SASA_A2"]
        # Framework shape as distance-matrix comparison; no local refit, only mapped common CA pairs.
        pp=sorted(refmap); x=np.array([refxyz[p] for p in pp]); y=np.array([ca.loc[refmap[p],["x","y","z"]].to_numpy(float) for p in pp])
        tr=np.triu_indices(len(pp),1); delta=(cdist(x,x)-cdist(y,y))[tr]
        row["CA_pair_distance_RMSE_A"]=float(np.sqrt(np.mean(delta**2)))
        status,allc,best=fpocket_run(at,pep,set(refmap.values()),exe)
        row["fpocket_status"]=status;row["fpocket_n_pockets"]=len(allc)
        if best:row.update({"fpocket_"+k:v for k,v in best.items()})
        for r in allc:r["sequence_key"]=key
        return row,zones,res,allc
    except Exception as e:return dict(sequence_key=key,accession=st["accession"],status="FAILED",error=repr(e)),[],[],[]
def main():
    p=argparse.ArgumentParser()
    for k in ["structures","reference","tm","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fpocket",default="fpocket");p.add_argument("--workers",type=int,default=4);a=p.parse_args()
    O=a.out.resolve();O.mkdir(parents=True,exist_ok=True)
    exe=shutil.which(a.fpocket) or str(Path(a.fpocket).resolve());assert Path(exe).is_file()
    S=table(a.tm,"TM_align_integrated_models.csv"); M=table(a.tm,"pocket_mapping_comparison.csv"); R=table(a.tm,"reference_coordinate_index.csv")
    assert len(S)==455 and S.sequence_key.is_unique and len(M)==455*23 and len(R)==319
    refraw=zread(a.reference,"1P22.cif");ref=heavy(refraw,"A",True);ref=ref[ref.pos.between(222,569)].reset_index(drop=True)
    assert set(ref[ref.atom=="CA"].pos)==set(R.pdb_position)
    pepall=heavy(refraw,"C",True,True); ref_sites=set(M.pdb_position)
    # Anchor only ligand heavy atoms actually in contact with curated 23 receptor residues at 4.5 A.
    contact=ref[ref.pos.isin(ref_sites)]; pkeep=cKDTree(coords(contact)).query(coords(pepall))[0]<=4.5
    pep=pepall[pkeep].reset_index(drop=True); pp=coords(pep)
    assert len(ref_sites)==23 and len(pep)>0
    ref_sasa=sasa(ref,ref_sites);assert len(ref_sasa)==23
    grids=[]
    for spacing in [.75,1.0]:
        g,dst,idx=makegrid(pp,spacing,5); zone=pep.pos.to_numpy()[idx]; rc=clearance(g,ref); grids.append((spacing,g,dst,zone,rc))
    ps,pc,pb=fpocket_run(ref,pp,ref_sites,exe)
    ref_report=dict(n_ref_heavy_atoms=len(ref),n_peptide_contact_atoms=len(pep),n_peptide_contact_residues=int(pep.pos.nunique()),ref_pocket_SASA_A2=sum(ref_sasa.values()),fpocket_status=ps,fpocket_n_pockets=len(pc),**({"fpocket_"+k:v for k,v in pb.items()} if pb else {}))
    print("Reference",ref_report,flush=True)
    pd.DataFrame([ref_report]).to_csv(O/"reference_geometry.csv",index=False); pd.DataFrame(pc).to_csv(O/"reference_fpocket_candidates.csv",index=False); pep.to_csv(O/"reference_contact_peptide_atoms.csv",index=False)
    _,g,dst,zone,rc=grids[0]; np.savez_compressed(O/"reference_grid.npz",coords=g,anchor_distance=dst,zone=zone,clearance=rc)
    ref_ca=R[R.pdb_position.isin(ref_sites)][["pdb_position","x","y","z"]].to_numpy().tolist()
    with zipfile.ZipFile(a.structures) as z: members={Path(n).stem:n for n in z.namelist() if n.endswith(".cif")}
    assert set(members)==set(S.sequence_key)
    with zipfile.ZipFile(a.tm) as z:
        jobs=[(r["sequence_key"],members[r["sequence_key"]],str(a.structures.resolve()),z.read("TM_align_raw/"+r["sequence_key"]+".txt").decode(),r, M[M.sequence_key==r["sequence_key"]].to_dict("records"),ref_ca,pp,grids,ref_sasa,exe) for r in S.to_dict("records")]
    res=[];zones=[];sites=[];cands=[]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i,f in enumerate(as_completed([pool.submit(worker,j) for j in jobs]),1):
            r,z,s,c=f.result();res.append(r);zones.extend(z);sites.extend(s);cands.extend(c)
            if i%25==0 or i==455: print(i,len([r for r in res if r["status"]=="PASS"]),flush=True)
    Q=pd.DataFrame(res).sort_values("sequence_key"); Z=pd.DataFrame(zones); P=pd.DataFrame(sites); F=pd.DataFrame(cands)
    Q.to_csv(O/"geometry_all_models.csv",index=False);Z.to_csv(O/"grid_sensitivity_and_peptide_zones.csv",index=False);P.to_csv(O/"mapped_residue_SASA.csv",index=False);F.to_csv(O/"fpocket_all_candidates.csv",index=False)
    keep=["sequence_key","A","B","C","D","pocket_agree_n","TM_reference","review_flag","review_category_new","new_domainfit_pocket_RMSD_70_A"]
    J=Q.merge(S[keep],on="sequence_key",validate="one_to_one")
    J["mapping_set"]=np.where(J.pocket_agree_n==23,"all23_agree","mapping_review")
    J.to_csv(O/"geometry_integrated_models.csv",index=False)
    good=J[J.status=="PASS"];groups={k:good[good[k]==1] for k in "ABCD"};groups.update(ALL=good,CORE421=good[good.mapping_set=="all23_agree"],REVIEW34=good[good.mapping_set=="mapping_review"],C_outlier=good[(good.C==1)&(good.review_flag==True)],C_other=good[(good.C==1)&(good.review_flag==False)])
    fields=["free_A3","free_volume_ratio","free_Jaccard","reference_free_retained","mapped_SASA_ratio","CA_pair_distance_RMSE_A","fpocket_Volume","fpocket_residue_jaccard","fpocket_vertex_near_fraction"]
    rows=[];sensitivity=[]
    for k,z in groups.items():
        row=dict(group=k,n=len(z),fpocket_match_n=int((z.fpocket_status=="MATCH").sum()),fpocket_no_match_n=int((z.fpocket_status=="NO_MATCH").sum()),fpocket_failed_n=int((z.fpocket_status=="FAILED").sum()))
        for col in fields:
            if col in z:
                row[col+"_n"]=int(z[col].notna().sum());row[col+"_median"]=z[col].median();row[col+"_q25"]=z[col].quantile(.25);row[col+"_q75"]=z[col].quantile(.75)
        rows.append(row)
        zz=Z[(Z.sequence_key.isin(z.sequence_key))&(Z.zone=="ALL")]
        for key,q in zz.groupby(["spacing_A","ROI_radius_A","probe_A"]):
            sensitivity.append(dict(group=k,spacing_A=key[0],ROI_radius_A=key[1],probe_A=key[2],n=len(q),median_Jaccard=q.free_Jaccard.median(),median_volume_ratio=q.free_volume_ratio.median()))
    summary=pd.DataFrame(rows);summary.to_csv(O/"geometry_group_summary.csv",index=False);pd.DataFrame(sensitivity).to_csv(O/"geometry_sensitivity_summary.csv",index=False)
    zp=Z[Z.zone!="ALL"].merge(S[["sequence_key","A","B","C","D","pocket_agree_n"]],on="sequence_key"); zr=[]
    for k,z in groups.items():
        for zone,q in zp[zp.sequence_key.isin(z.sequence_key)].groupby("zone"):
            zr.append(dict(group=k,peptide_residue=zone,n=len(q),reference_free_A3=q.reference_free_A3.iloc[0],median_free_A3=q.free_A3.median(),median_Jaccard=q.free_Jaccard.median()))
    pd.DataFrame(zr).to_csv(O/"peptide_contact_zone_summary.csv",index=False)
    for col,lab,name in [("free_Jaccard","Free-space Jaccard (fixed substrate ROI)","shape_overlap_by_group"),("free_volume_ratio","Free volume / reference free volume","volume_ratio_by_group"),("mapped_SASA_ratio","Mapped residue SASA / reference SASA","SASA_by_group")]:
        fig,ax=plt.subplots(figsize=(8,5));ax.boxplot([groups[k][col].dropna() for k in "ABCD"],tick_labels=list("ABCD"));ax.set_ylabel(lab);fig.tight_layout();fig.savefig(O/(name+".png"),dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,5)); labels=["A","B","C","D","CORE421","REVIEW34"]; ax.bar(labels,[100*(groups[k].fpocket_status=="MATCH").mean() for k in labels]);ax.set_ylabel("Detected matching fpocket cavities (%)");ax.set_ylim(0,105);fig.tight_layout();fig.savefig(O/"fpocket_match_by_group.png",dpi=180);plt.close(fig)
    pd.DataFrame([dict(filename=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in [a.structures,a.reference,a.tm]]).to_csv(O/"input_manifest.csv",index=False)
    (O/"run_QC.json").write_text(json.dumps(dict(n_total=len(J),n_geometry_pass=len(good),n_geometry_failed=len(J)-len(good),n_fpocket_match=int((good.fpocket_status=="MATCH").sum()),n_fpocket_no_match=int((good.fpocket_status=="NO_MATCH").sum()),n_fpocket_failed=int((good.fpocket_status=="FAILED").sum()),fpocket_binary_sha256=hashlib.sha256(Path(exe).read_bytes()).hexdigest(),reference=ref_report),indent=2))
    print(summary.to_string(index=False),flush=True)
if __name__=="__main__":main()
