#!/usr/bin/env python3
"""Ligand-blind cavity detection with crystallographic small molecules as location labels.
Experimental conformational sensitivity of beta-TrCP reference pockets."""
import argparse, json, tempfile, subprocess, hashlib, shutil
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from geometry_helpers import heavy,coords,pdb,clearance,transform
from analyze_BTRC_subpocket_conservation import detect,mask,unpack,overlap,map_full,aa_by_pos
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Compound identities are from PDB title/entity description, not fpocket score.
ENTRIES={
 '1P22':('BTRC','substrate_diphospho','A',None),
 '6M94':('BTRC','substrate_monophospho','A',None),
 '6M90':('BTRC','glue_NR X2776'.replace(' ',''),'A','J91'),
 '6M91':('BTRC','glue_NRX103094','A','J97'),
 '6M92':('BTRC','glue_NRX2663','A','J8V'),
 '6M93':('BTRC','glue_NRX1933','A','J8Y'),
 '3SMR':('WDR5','WIN inhibitor','ABCD','NP7'),
 '6DY7':('WDR5','WIN inhibitor','A','HH7'),
 '8G3C':('WDR5','WBM inhibitor','A','YJN'),
 '5GSA':('EED','allosteric inhibitor','AB','73K'),
}
def ligand_instances(d,chain,comp):
    if not comp:return []
    pre='_atom_site.';g=lambda k:d[pre+k];groups={}
    for k,x in enumerate(g('label_comp_id')):
        if x!=comp or g('auth_asym_id')[k]!=chain or g('pdbx_PDB_model_num')[k]!='1' or g('type_symbol')[k] in ('H','D'):continue
        key=(g('auth_seq_id')[k],g('label_asym_id')[k]);atom=g('label_atom_id')[k];occ=float(g('occupancy')[k])
        r=(occ,*[float(g(x)[k]) for x in ['Cartn_x','Cartn_y','Cartn_z']])
        if atom not in groups.setdefault(key,{}) or r[0]>groups[key][atom][0]:groups[key][atom]=r
    return [(k,np.array(list(v.values()))) for k,v in groups.items()]
def contacts(at,lig,cut=4.5):
    return set(at.loc[cKDTree(lig).query(coords(at))[0]<=cut,'pos'])
def sphere_coverage(lig,p):
    d=cdist(lig,p['xyz']);return float((d<=p['rad']).any(axis=1).mean())
def cavity_ligand(p,lig,ct):
    d=cKDTree(lig).query(p['xyz'])[0];inter=len(p['res']&ct);J=inter/len(p['res']|ct)
    return dict(contact_overlap=inter,contact_recall=inter/len(ct) if ct else np.nan,lining_Jaccard=J,center_near_fraction=float((d<=4.5).mean()),min_center_ligand_A=float(d.min()),ligand_atom_fraction_in_alpha_union=sphere_coverage(lig,p),eligible=(inter>=3 and (d<=4.5).any()),score=J*(d<=4.5).mean(),druggability=p['desc']['Druggability Score'],volume_A3=p['desc']['Volume'],SASA_A2=p['desc']['Total SASA'])
def align_exp(target,ref,tm):
    # First map all observed CA sequences with sequence alignment for crop; TM-align independently verifies domain mapping.
    ta=target[target.atom=='CA'].sort_values('pos');ra=ref[ref.atom=='CA'].sort_values('pos')
    a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-3;a.open_gap_score=-8;a.extend_gap_score=-.2
    rseq=''.join(seq1(x) for x in ra.aa3);tseq=''.join(seq1(x) for x in ta.aa3)
    aln=a.align(rseq,tseq)[0];m={}
    for (ri,rj),(ti,tj) in zip(*aln.aligned):
        assert rj-ri==tj-ti
        for i,j in zip(range(ri,rj),range(ti,tj)):m[int(ra.pos.iloc[i])]=int(ta.pos.iloc[j])
    explicit=[m[p] for p in m if 222<=p<=569];assert len(explicit)>300
    target=target[target.pos.between(min(explicit),max(explicit))].reset_index(drop=True);ref=ref[ref.pos.between(222,569)].reset_index(drop=True)
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);pdb(td/'target.pdb',target[target.atom=='CA'].sort_values('pos'));pdb(td/'ref.pdb',ref[ref.atom=='CA'].sort_values('pos'))
        r=subprocess.run([tm,str(td/'target.pdb'),str(td/'ref.pdb'),'-m',str(td/'mat.txt')],capture_output=True,text=True,check=True)
        raw=r.stdout+'\n'+(td/'mat.txt').read_text()
    mp=map_full(raw,target,ref);rr=aa_by_pos(ref);tt=aa_by_pos(target);ident=np.mean([rr[p]==tt[t] for p,t in mp.items()]);assert ident>.97
    assert len(mp)>300
    target[['x','y','z']]=transform(coords(target),raw)
    tc=target[target.atom=='CA'].set_index('pos');rc=ref[ref.atom=='CA'].set_index('pos')
    delta=np.array([np.linalg.norm(tc.loc[t,['x','y','z']].to_numpy(float)-rc.loc[p,['x','y','z']].to_numpy(float)) for p,t in mp.items()])
    return target,mp,raw,dict(n_aligned=len(mp),identity=ident,n_sequence_TMalign_agreement=sum(m.get(p)==t for p,t in mp.items()),domain_CA_RMSD_A=float(np.sqrt(np.mean(delta**2))),target_domain_start=int(target.pos.min()),target_domain_end=int(target.pos.max()))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cif',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--fpocket',required=True);ap.add_argument('--tmalign',required=True);a=ap.parse_args();O=a.out;O.mkdir(exist_ok=True)
    exe=str(Path(a.fpocket).resolve()) if Path(a.fpocket).is_file() else shutil.which(a.fpocket);tm=str(Path(a.tmalign).resolve()) if Path(a.tmalign).is_file() else shutil.which(a.tmalign)
    ref=heavy((a.cif/'1P22.cif').read_bytes(),'A',True);refdomain=ref[ref.pos.between(222,569)].reset_index(drop=True)
    R=pd.read_csv(O/'reference_alpha_spheres.csv');L=pd.read_csv(O/'reference_lining_residues.csv')
    refs={i:dict(xyz=q[['x','y','z']].to_numpy(),rad=q.radius.to_numpy(),res=set(L[L.ref_pocket==i].position)) for i,q in R.groupby('ref_pocket')}
    for i,b in refs.items():
        b['mask']=mask(b['xyz'],b['rad'],.75);b['g']=unpack(b['mask'])*.75;b['free']=clearance(b['g'],refdomain)>=1.4
    qc=[];allp=[];matches=[];ligmap=[];geom=[];geomcand=[];ligsites=[];refmaps=[];aligned_lig=[]
    for eid,(prot,condition,chains,comp) in ENTRIES.items():
        path=a.cif/(eid+'.cif');d=MMCIF2Dict(str(path));rawc=path.read_bytes()
        for ch in chains:
            key=eid+'_'+ch;at=heavy(rawc,ch,True)
            raw=None;mp=None
            if prot=='BTRC':
                if eid=='1P22':at=refdomain.copy();mp={p:p for p in aa_by_pos(at)};st=dict(n_aligned=len(mp),identity=1,n_sequence_TMalign_agreement=len(mp),domain_CA_RMSD_A=0,target_domain_start=int(at.pos.min()),target_domain_end=int(at.pos.max()))
                else:at,mp,raw,st=align_exp(at,ref,tm);(O/(key+'_TMalign.txt')).write_text(raw)
                for p,t in mp.items():refmaps.append(dict(structure=key,ref_position=p,target_position=t,ref_aa=aa_by_pos(refdomain)[p],target_aa=aa_by_pos(at)[t]))
            else:st=dict(n_aligned=np.nan,identity=np.nan,n_sequence_TMalign_agreement=np.nan,domain_CA_RMSD_A=np.nan,target_domain_start=int(at.pos.min()),target_domain_end=int(at.pos.max()))
            pockets=detect(at,exe)
            for j,p in pockets.items():
                p['mask']=mask(p['xyz'],p['rad'],.75)
                allp.append(dict(structure=key,protein=prot,condition=condition,pocket_id=j,n_lining=len(p['res']),**p['desc']))
            pep=None
            if prot=='BTRC':
                pep=heavy(rawc,'C',True,True);pp=coords(pep);pp=transform(pp,raw) if raw else pp
                for i,b in refs.items():
                    cl=clearance(b['g'],at);new=cl>=1.4;old=b['free'];inter=(new&old).sum();u=(new|old).sum()
                    mapped={mp[p] for p in b['res'] if p in mp};cov=len(mapped)/len(b['res'])
                    opts=[]
                    for j,p in pockets.items():
                        J,rec,prec=overlap(b['mask'],p['mask']);n=len(mapped&p['res']);r=n/len(mapped) if mapped else 0;lj=n/len(mapped|p['res'])
                        row=dict(structure=key,condition=condition,ref_pocket=i,target_pocket=j,alpha_Jaccard=J,lining_recall=r,mapping_coverage=cov,score=(J+lj)/2,eligible=J>=.25 and r>=.5 and cov>=.8,volume_A3=p['desc']['Volume'],druggability=p['desc']['Druggability Score']);opts.append(row);geomcand.append(row)
                    best=max([x for x in opts if x['eligible']],key=lambda q:q['score'],default=None)
                    row=dict(structure=key,condition=condition,ref_pocket=i,fixed_free_Jaccard=inter/u if u else np.nan,fixed_volume_ratio=new.sum()/old.sum(),mapped_lining_fraction=cov,matched=best is not None)
                    if best:row.update({k:best[k] for k in ['target_pocket','alpha_Jaccard','lining_recall','volume_A3','druggability']})
                    geom.append(row)
            inst=ligand_instances(d,ch,comp)
            if comp:assert len(inst)>0
            for (pos,label),arr in inst:
                lig=arr[:,1:];lig=transform(lig,raw) if raw else lig
                ct=contacts(at,lig);assert len(ct)>=3
                pept_ct=contacts(pep.assign(x=pp[:,0],y=pp[:,1],z=pp[:,2]),lig) if pep is not None else set()
                ligkey=f'{key}_{comp}_{pos}';category='BTRC_interface' if prot=='BTRC' and pept_ct else 'BTRC_other' if prot=='BTRC' else 'external_positive'
                rowbase=dict(structure=key,protein=prot,condition=condition,ligand_id=comp,ligand_position=pos,ligand_key=ligkey,category=category,n_ligand_atoms=len(lig),min_occupancy=arr[:,0].min(),n_receptor_contacts=len(ct),n_peptide_contacts=len(pept_ct))
                opts=[]
                for j,p in pockets.items():
                    row=dict(**rowbase,pocket_id=j,**cavity_ligand(p,lig,ct));opts.append(row);matches.append(row)
                best=max([r for r in opts if r['eligible']],key=lambda q:q['score'],default=None)
                r=dict(**rowbase,detected=best is not None)
                if best:r.update({k:v for k,v in best.items() if k not in rowbase})
                ligsites.append(r)
                if prot=='BTRC':
                    rev={t:p for p,t in mp.items()};mapped={rev[p] for p in ct if p in rev}
                    for i,b in refs.items():
                        n=len(mapped&b['res']);ligmap.append(dict(**rowbase,ref_pocket=i,n_contacts_mapped=len(mapped),reference_positions=';'.join(map(str,sorted(mapped))),n_lining_contact_overlap=n,contact_recall=n/len(ct),lining_recall=n/len(b['res']),ligand_atom_fraction_in_reference_alpha_union=sphere_coverage(lig,b),min_center_ligand_A=float(cdist(lig,b['xyz']).min())))
                    for k,xyz in enumerate(lig):aligned_lig.append(dict(ligand_key=ligkey,category=category,atom=k,x=xyz[0],y=xyz[1],z=xyz[2]))
            qc.append(dict(structure=key,protein=prot,condition=condition,resolution_A=float(d['_refine.ls_d_res_high'][0]),n_CA=len(aa_by_pos(at)),n_detected_pockets=len(pockets),n_ligand_instances=len(inst),sha256=hashlib.sha256(rawc).hexdigest(),**st))
            print(key,len(pockets),len(inst),flush=True)
    for name,rows in [('structure_QC',qc),('all_detected_pockets',allp),('ligand_candidate_matches',matches),('ligand_site_validation',ligsites),('reference_ligand_overlap',ligmap),('experimental_local_geometry',geom),('experimental_cavity_candidates',geomcand),('experimental_residue_map',refmaps),('aligned_ligand_atoms',aligned_lig)]:pd.DataFrame(rows).to_csv(O/(name+'.csv'),index=False)
    q=pd.DataFrame(ligsites);m=pd.DataFrame(ligmap);g=pd.DataFrame(geom)
    fig,ax=plt.subplots(figsize=(10,5));q=q.sort_values(['category','structure','ligand_position']);x=np.arange(len(q));ax.bar(x,q.druggability.fillna(0),color=['#0072B2' if c=='external_positive' else '#D55E00' if c=='BTRC_interface' else '#999999' for c in q.category]);ax.set_xticks(x,q.ligand_key,rotation=60,ha='right');ax.set_ylabel('Fpocket druggability (located candidate)');fig.tight_layout();fig.savefig(O/'experimental_ligand_druggability.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4));gg=g.pivot(index='structure',columns='ref_pocket',values='fixed_free_Jaccard');gg.plot.bar(ax=ax);ax.set_ylim(0,1.05);ax.set_ylabel('Fixed local free-space Jaccard');ax.legend(title='Reference pocket');fig.tight_layout();fig.savefig(O/'experimental_conformation_sensitivity.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4));x=m[m.category=='BTRC_interface'].pivot(index='ligand_key',columns='ref_pocket',values='ligand_atom_fraction_in_reference_alpha_union');x.plot.bar(ax=ax);ax.set_ylim(0,1.05);ax.set_ylabel('Ligand atom fraction in reference alpha union');ax.legend(title='Reference pocket');fig.tight_layout();fig.savefig(O/'NRX_reference_pocket_overlap.png',dpi=180);plt.close(fig)
    (O/'run_QC.json').write_text(json.dumps(dict(n_pdb=len(ENTRIES),n_chains=len(qc),n_external_ligands=int((q.category=='external_positive').sum()),n_BTRC_interface_ligands=int((q.category=='BTRC_interface').sum()),n_BTRC_other_ligands=int((q.category=='BTRC_other').sum()),fpocket_sha256=hashlib.sha256(Path(exe).read_bytes()).hexdigest(),tmalign_sha256=hashlib.sha256(Path(tm).read_bytes()).hexdigest()),indent=2))
    print(q[['ligand_key','category','n_receptor_contacts','n_peptide_contacts','detected','pocket_id','contact_recall','ligand_atom_fraction_in_alpha_union','druggability']].to_string(index=False));print(g.to_string(index=False));print(m[['ligand_key','category','ref_pocket','n_lining_contact_overlap','contact_recall','ligand_atom_fraction_in_reference_alpha_union']].to_string(index=False))
if __name__=='__main__':main()
