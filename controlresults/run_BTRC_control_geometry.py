#!/usr/bin/env python3
"""Independent fpocket re-detection, 3D local comparison and reference-to-target one-to-one assignment."""
import argparse, hashlib, json, tempfile, subprocess, shutil, zipfile, re
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from Bio.SeqUtils import seq1
from geometry_helpers import zread,table,heavy,coords,transform,pdb,parse_fpocket,clearance
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

IDS=(2,3,8,9,13,15,18,20)
GRIDS=(0.75,1.0)
# Spatial masks of alpha-sphere union, NOT solvent accessible pocket volumes.
# Pack signed grid coordinates into a collision-free 64 bit ID (each axis 20 bits).
SHIFT=2**19
def pack(x):
    assert np.all(np.abs(x)<SHIFT)
    a=x.astype(np.int64)+SHIFT
    return (a[:,0]<<40)|(a[:,1]<<20)|a[:,2]
def unpack(k):
    return np.column_stack((k>>40,(k>>20)&(2**20-1),k&(2**20-1)))-SHIFT
OFFSETS={}
def mask(v,rad,h):
    n=int(np.ceil(max(rad)/h))+1
    if n not in OFFSETS:
        ax=np.arange(-n,n+1);OFFSETS[n]=np.stack(np.meshgrid(ax,ax,ax,indexing='ij'),-1).reshape(-1,3)
    off=OFFSETS[n];result=[]
    for c,r in zip(v,rad):
        base=np.floor(c/h).astype(int);a=base+off
        sel=np.sum((a*h-c)**2,axis=1)<=r*r
        result.append(pack(a[sel]))
    return np.unique(np.concatenate(result))
def overlap(a,b):
    i=len(np.intersect1d(a,b,assume_unique=True));u=len(a)+len(b)-i
    return i/u if u else np.nan,i/len(a) if len(a) else np.nan,i/len(b) if len(b) else np.nan
def detect(at,exe):
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'receptor.pdb';pdb(f,at);r=subprocess.run([exe,'-f',str(f),'-v','2500'],capture_output=True,text=True,timeout=100)
        folder=Path(td)/'receptor_out';info=folder/'receptor_info.txt'
        if r.returncode or not info.is_file():raise RuntimeError('fpocket failed: '+r.stderr[-500:])
        result={}
        for i,d in parse_fpocket(info).items():
            a=folder/'pockets'/f'pocket{i}_atm.pdb';v=folder/'pockets'/f'pocket{i}_vert.pqr'
            if not a.is_file() or not v.is_file():raise RuntimeError(f'missing pocket {i}')
            lines=[l for l in v.read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
            xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines])
            rad=np.array([float(l.split()[-1]) for l in lines]);assert len(rad)==int(d['Number of Alpha Spheres']) and np.all((rad>=2)&(rad<=8))
            res=set(int(l[22:26]) for l in a.read_text().splitlines() if l.startswith(('ATOM','HETATM')))
            result[i]=dict(id=i,xyz=xyz,rad=rad,res=res,desc=d)
        return result
def map_full(raw,tar,ref):
    lines=raw.splitlines();i=next(i for i,l in enumerate(lines) if 'denotes residue pairs' in l)
    t,m,r=lines[i+1:i+4];assert len(t)==len(m)==len(r)
    tc=tar[tar.atom=='CA'].sort_values('pos');rc=ref[ref.atom=='CA'].sort_values('pos')
    assert t.replace('-','')==''.join(seq1(a) for a in tc.aa3)
    assert r.replace('-','')==''.join(seq1(a) for a in rc.aa3)
    ii=jj=0;mp={}
    for a,b in zip(t,r):
        if a!='-' and b!='-':mp[int(rc.pos.iloc[jj])]=int(tc.pos.iloc[ii])
        ii+=a!='-';jj+=b!='-'
    return mp
CHEM={a:typ for typ,aas in [('positive','KR'),('negative','DE'),('polar','STNQCH'),('hydrophobic','AVILMFWY'),('special','GP')] for a in aas}
def chemistry(a,b):
    return CHEM.get(a)==CHEM.get(b)
def aa_by_pos(at):return {int(r.pos):seq1(r.aa3) for r in at[at.atom=='CA'].itertuples()}
def b_by_pos(at):return {int(r.pos):r.b for r in at[at.atom=='CA'].itertuples()}
def select_pairs(rows,jmin,rmin,coverage=.8):
    # Optimize total geometric+residue similarity with optional unmatched dummy columns.
    pids=sorted(set(r['target_pocket'] for r in rows));w=np.zeros((len(IDS),len(pids)+len(IDS)))
    for r in rows:
        if r['alpha_Jaccard']>=jmin and r['lining_recall']>=rmin and r['mapping_coverage']>=coverage:
            w[IDS.index(r['ref_pocket']),pids.index(r['target_pocket'])]=r['score']
    x,y=linear_sum_assignment(w,maximize=True)
    return {IDS[i]:pids[j] for i,j in zip(x,y) if j<len(pids) and w[i,j]>0}
def work(job):
    row,member,src,raw,previous,ref,refs,exe=job
    key=row['sequence_key']
    try:
        with zipfile.ZipFile(src) as z:at=heavy(z.read(member),'A')
        at=at[at.pos.between(row['domain_start'],row['domain_end'])].reset_index(drop=True)
        mp=map_full(raw,at,ref)
        for p,t in previous:
            assert (mp.get(p) if p in mp else None)==t,(p,t,mp.get(p))
        at[['x','y','z']]=transform(coords(at),raw)
        rac=aa_by_pos(ref);tac=aa_by_pos(at);tb=b_by_pos(at)
        pockets=detect(at,exe)
        for a in pockets.values():a['mask']=mask(a['xyz'],a['rad'],.75)
        rows=[];fixed=[];sites=[];multi=[]
        for i,b in refs.items():
            mapped={mp[p] for p in b['res'] if p in mp}
            coverage=len(mapped)/len(b['res'])
            refmap={p:mp[p] for p in b['res'] if p in mp}; assert len(refmap)==len(mapped)
            valid=[p for p,t in refmap.items() if tb[t]>=70]
            identity=np.mean([rac[p]==tac[refmap[p]] for p in refmap]) if refmap else np.nan
            chemical=np.mean([chemistry(rac[p],tac[refmap[p]]) for p in refmap]) if refmap else np.nan
            for p in sorted(b['res']):
                t=refmap.get(p);sites.append(dict(sequence_key=key,ref_pocket=i,ref_position=p,ref_aa=rac[p],target_position=t,target_aa=tac.get(t),plddt=tb.get(t),identity=rac[p]==tac[t] if t else None,chemical_class_same=chemistry(rac[p],tac[t]) if t else None))
            for h in GRIDS:
                g,free=b['fixed'][h];cl=clearance(g,at);new=cl>=1.4
                inter=(new&free).sum();union=(new|free).sum()
                fixed.append(dict(sequence_key=key,ref_pocket=i,spacing_A=h,ROI_A3=len(g)*h**3,reference_free_A3=free.sum()*h**3,target_free_A3=new.sum()*h**3,fixed_free_Jaccard=inter/union if union else np.nan,fixed_volume_ratio=new.sum()/free.sum() if free.sum() else np.nan,reference_free_retained=inter/free.sum() if free.sum() else np.nan,mapping_coverage=coverage,lining_identity=identity,lining_chemical_class=chemical,lining_plddt_ge70_fraction=len(valid)/len(b['res'])))
            for j,a in pockets.items():
                J,rec,prec=overlap(b['mask'],a['mask'])
                n=len(mapped&a['res']);r=n/len(mapped) if mapped else 0
                p=n/len(a['res']) if a['res'] else 0
                lj=n/len(mapped|a['res']) if mapped|a['res'] else 0
                rows.append(dict(sequence_key=key,ref_pocket=i,target_pocket=j,alpha_Jaccard=J,alpha_ref_recall=rec,alpha_target_precision=prec,lining_overlap=n,lining_recall=r,lining_precision=p,lining_Jaccard=lj,mapping_coverage=coverage,score=(J+lj)/2,centroid_displacement_A=np.linalg.norm(b['xyz'].mean(0)-a['xyz'].mean(0)),volume_A3=a['desc']['Volume'],volume_ratio=a['desc']['Volume']/b['desc']['Volume'],fpocket_SASA_A2=a['desc']['Total SASA'],polar_SASA_fraction=a['desc']['Polar SASA']/a['desc']['Total SASA'] if a['desc']['Total SASA'] else np.nan,hydrophobicity_score=a['desc']['Hydrophobicity score'],druggability_score=a['desc']['Druggability Score'],apolar_sphere_fraction=a['desc']['Apolar alpha sphere proportion']))
            # Fragmentation diagnostic: candidate components covering >=10% of reference and >=20% of own mask.
            nearby=[r for r in rows if r['ref_pocket']==i and r['alpha_ref_recall']>=.10 and r['alpha_target_precision']>=.20]
            union=np.unique(np.concatenate([pockets[r['target_pocket']]['mask'] for r in nearby])) if nearby else np.array([],dtype=np.int64)
            uJ,ur,up=overlap(b['mask'],union)
            multi.append(dict(sequence_key=key,ref_pocket=i,component_count=len(nearby),component_ids=';'.join(str(r['target_pocket']) for r in nearby),union_alpha_Jaccard=uJ,union_reference_recall=ur,union_precision=up))
        chosen=select_pairs(rows,.25,.50);lo=select_pairs(rows,.15,.35);hi=select_pairs(rows,.35,.65)
        matched=[]
        for i in IDS:
            opts=[r for r in rows if r['ref_pocket']==i]
            ranked=sorted(opts,key=lambda x:x['score'],reverse=True)
            independent=next((r for r in ranked if r['alpha_Jaccard']>=.25 and r['lining_recall']>=.50 and r['mapping_coverage']>=.80),None)
            chosenrow=next((r for r in opts if r['target_pocket']==chosen.get(i)),None)
            q=dict(sequence_key=key,ref_pocket=i,status='MATCH' if chosenrow else 'NO_MATCH',lenient_match=i in lo,strict_match=i in hi,independent_candidate=independent['target_pocket'] if independent else None,best_unfiltered_candidate=ranked[0]['target_pocket'] if ranked else None,best_unfiltered_score=ranked[0]['score'] if ranked else np.nan,n_primary_eligible=sum(r['alpha_Jaccard']>=.25 and r['lining_recall']>=.50 and r['mapping_coverage']>=.80 for r in opts))
            if chosenrow:q.update(chosenrow)
            matched.append(q)
        return dict(sequence_key=key,status='PASS',n_detected=len(pockets),error=''),rows,matched,fixed,sites,multi
    except Exception as e:return dict(sequence_key=key,status='FAILED',error=repr(e)),[],[],[],[],[]

def groups(S):
    g={k:S[S[k]==1] for k in 'ABCD'}
    g.update(ALL=S,CORE421=S[S.pocket_agree_n==23],REVIEW34=S[S.pocket_agree_n!=23],C_outlier=S[(S.C==1)&(S.review_flag==True)],C_other=S[(S.C==1)&(S.review_flag==False)])
    return g
def summarize(O,S,M,F,U):
    group=groups(S);summary=[];sens=[]
    for g,s in group.items():
        for i in IDS:
            m=M[(M.sequence_key.isin(s.sequence_key))&(M.ref_pocket==i)]
            q=m[m.status=='MATCH'];f=F[(F.sequence_key.isin(s.sequence_key))&(F.ref_pocket==i)&(F.spacing_A==.75)]
            u=U[(U.sequence_key.isin(s.sequence_key))&(U.ref_pocket==i)]
            r=dict(group=g,ref_pocket=i,n_expected=len(s),n_success=len(m),n_match=len(q),match_fraction=len(q)/len(s),lenient_match_n=int(m.lenient_match.sum()),strict_match_n=int(m.strict_match.sum()),n_multiple_eligible=int((m.n_primary_eligible>1).sum()),n_assignment_conflict=int((m.independent_candidate.notna()&(m.independent_candidate!=m.target_pocket)).sum()),n_multiple_components=int((u.component_count>1).sum()))
            for data,cols in [(q,['alpha_Jaccard','lining_recall','volume_ratio','volume_A3','fpocket_SASA_A2','polar_SASA_fraction','hydrophobicity_score','druggability_score','centroid_displacement_A']),(f,['fixed_free_Jaccard','fixed_volume_ratio','reference_free_retained','lining_identity','lining_chemical_class','mapping_coverage','lining_plddt_ge70_fraction']),(u,['union_alpha_Jaccard','union_reference_recall'])]:
                for c in cols:
                    r[c+'_n']=int(data[c].notna().sum());r[c+'_median']=data[c].median();r[c+'_q25']=data[c].quantile(.25);r[c+'_q75']=data[c].quantile(.75)
            summary.append(r)
            for h in GRIDS:
                ff=F[(F.sequence_key.isin(s.sequence_key))&(F.ref_pocket==i)&(F.spacing_A==h)]
                sens.append(dict(group=g,ref_pocket=i,spacing_A=h,n=len(ff),median_fixed_Jaccard=ff.fixed_free_Jaccard.median(),median_fixed_volume_ratio=ff.fixed_volume_ratio.median()))
    d=pd.DataFrame(summary);d.to_csv(O/'subpocket_group_summary.csv',index=False);pd.DataFrame(sens).to_csv(O/'grid_sensitivity.csv',index=False)
    labels=['CORE421','REVIEW34','C_outlier','C_other'];x=np.arange(len(labels))
    for field,title,filename in [('match_fraction','One-to-one detection fraction','subpocket_detection.png'),('fixed_free_Jaccard_median','Fixed local free-space Jaccard (median)','subpocket_fixed_shape.png'),('lining_chemical_class_median','Mapped lining chemical class agreement (median)','subpocket_chemistry.png'),('union_alpha_Jaccard_median','Multi-component alpha-sphere overlap (median)','subpocket_fragmentation.png')]:
        fig,ax=plt.subplots(figsize=(9,4.5))
        for k,i in enumerate(IDS):
            v=d[d.ref_pocket==i].set_index('group').loc[labels,field]
            ax.bar(x+(k-1)*.25,v,.24,label=f'Pocket {i}')
        ax.set_xticks(x,labels);ax.set_ylim(0,1.05);ax.set_ylabel(title);ax.legend();fig.tight_layout();fig.savefig(O/filename,dpi=180);plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,i in zip(axes,IDS):
        vals=[F[(F.ref_pocket==i)&(F.spacing_A==.75)&(F.sequence_key.isin(group[g].sequence_key))].fixed_free_Jaccard.dropna() for g in 'ABCD']
        ax.boxplot(vals,tick_labels=list('ABCD'));ax.set_title(f'Pocket {i}');ax.set_ylim(0,1.05)
    axes[0].set_ylabel('Fixed free-space Jaccard');fig.tight_layout();fig.savefig(O/'subpocket_ABCD.png',dpi=180);plt.close(fig)
    return d
def main():
    p=argparse.ArgumentParser()
    for k in ['structures','reference','tm','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--fpocket',default='fpocket');p.add_argument('--workers',type=int,default=6);a=p.parse_args()
    O=a.out.resolve();O.mkdir(parents=True,exist_ok=True);exe=shutil.which(a.fpocket) or str(Path(a.fpocket).resolve())
    S=table(a.tm,'TM_align_integrated_models.csv');P=table(a.tm,'pocket_mapping_comparison.csv')
    assert len(S)==455 and S.sequence_key.is_unique and len(P)==455*23
    raw=zread(a.reference,'1P22.cif');ref=heavy(raw,'A',True);ref=ref[ref.pos.between(222,569)].reset_index(drop=True)
    pep=heavy(raw,'C',True,True);contact=ref[ref.pos.isin(P.pdb_position)];pep=pep[cKDTree(coords(contact)).query(coords(pep))[0]<=4.5]
    allref=detect(ref,exe);refs={i:allref[i] for i in IDS};report=[];refsites=[];sphere=[]
    allpep=heavy(raw,'C',True,True); pt=cKDTree(coords(allpep)); sel=[]
    for i,b in allref.items():
        d=b['desc']; mind=float(pt.query(b['xyz'])[0].min()); minlining=float(pt.query(coords(ref[ref.pos.isin(b['res'])]))[0].min())
        ncontact=len(b['res']&set(P.pdb_position))
        sel.append(dict(ref_pocket=i,volume=d['Volume'],SASA=d['Total SASA'],n_lining=len(b['res']),n_contact=ncontact,min_center_peptide_A=mind,min_lining_peptide_A=minlining,eligible_control=ncontact==0 and mind>=10 and minlining>=8,druggability=d['Druggability Score']))
    sel=pd.DataFrame(sel);sel.to_csv(O/'reference_control_eligibility.csv',index=False)
    pairs=[]
    for i in (1,5,11):
        b=sel[sel.ref_pocket==i].iloc[0];q=sel[sel.eligible_control].copy()
        q['distance']=np.sqrt(np.log(q.volume/b.volume)**2+np.log(q.SASA/b.SASA)**2)
        q=q.sort_values(['distance','ref_pocket'])
        for rank,r in enumerate(q.itertuples(),1):
            pairs.append(dict(target_pocket=i,control_pocket=r.ref_pocket,rank=rank,log_distance=r.distance,volume_ratio=r.volume/b.volume,SASA_ratio=r.SASA/b.SASA,selected=rank<=3))
    pair=pd.DataFrame(pairs);pair.to_csv(O/'reference_control_selection.csv',index=False)
    assert set(pair[pair.selected].control_pocket)==set(IDS)
    for i,b in refs.items():
        b['mask']=mask(b['xyz'],b['rad'],.75);b['fixed']={}
        for h in GRIDS:
            g=unpack(mask(b['xyz'],b['rad'],h))*h;free=clearance(g,ref)>=1.4;b['fixed'][h]=(g,free)
        g,free=b['fixed'][.75]
        near=cKDTree(coords(pep)).query(b['xyz'])[0]<=4.5
        report.append(dict(ref_pocket=i,n_lining=len(b['res']),n_contact=len(b['res']&set(P.pdb_position)),near_peptide_fraction=near.mean(),lining_positions=';'.join(map(str,sorted(b['res']))),alpha_union_A3=len(g)*.75**3,reference_free_A3=free.sum()*.75**3,**b['desc']))
        for p in sorted(b['res']):refsites.append(dict(ref_pocket=i,position=p,aa=aa_by_pos(ref)[p],is_contact=p in set(P.pdb_position)))
        for xyz,r in zip(b['xyz'],b['rad']):sphere.append(dict(ref_pocket=i,x=xyz[0],y=xyz[1],z=xyz[2],radius=r))
    pd.DataFrame(report).to_csv(O/'reference_subpockets.csv',index=False);pd.DataFrame(refsites).to_csv(O/'reference_lining_residues.csv',index=False);pd.DataFrame(sphere).to_csv(O/'reference_alpha_spheres.csv',index=False)
    assert all(r['n_contact']==0 for r in report), 'Control contacts unexpected'
    ro=[]
    for i in IDS:
        for j in IDS:
            if i<j:
                v=overlap(refs[i]['mask'],refs[j]['mask']);ro.append(dict(pocket1=i,pocket2=j,Jaccard=v[0],pocket1_overlap=v[1],pocket2_overlap=v[2],lining_overlap=len(refs[i]['res']&refs[j]['res'])))
    pd.DataFrame(ro).to_csv(O/'reference_subpocket_overlap.csv',index=False)
    with zipfile.ZipFile(a.structures) as z:members={Path(n).stem:n for n in z.namelist() if n.endswith('.cif')}
    assert set(members)==set(S.sequence_key)
    with zipfile.ZipFile(a.tm) as z:
        jobs=[]
        for row in S.to_dict('records'):
            k=row['sequence_key'];prev=[(int(r.pdb_position),int(r.struct_position) if pd.notna(r.struct_position) else None) for r in P[P.sequence_key==k].itertuples()]
            jobs.append((row,members[k],str(a.structures.resolve()),z.read('TM_align_raw/'+k+'.txt').decode(),prev,ref,refs,exe))
    out=[[] for _ in range(6)]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for n,f in enumerate(as_completed([pool.submit(work,j) for j in jobs]),1):
            r=f.result();out[0].append(r[0])
            for i in range(1,6):out[i].extend(r[i])
            if n%25==0 or n==455:print(n,sum(x['status']=='PASS' for x in out[0]),flush=True)
    Q,C,M,F,L,U=[pd.DataFrame(x) for x in out];Q.to_csv(O/'run_audit.csv',index=False)
    if not len(M):raise RuntimeError('All failed: '+str(Q.error.value_counts()))
    meta=['sequence_key','accession','species','taxonomic_group','A','B','C','D','pocket_agree_n','review_flag','review_category_new','TM_reference']
    M=M.merge(S[meta],on='sequence_key',validate='many_to_one');F=F.merge(S[meta],on='sequence_key',validate='many_to_one')
    for d,n in [(C,'all_candidate_pairs'),(M,'subpocket_matches'),(F,'fixed_local_geometry'),(L,'lining_residue_mapping'),(U,'fragmentation_diagnostic')]:d.sort_values(['sequence_key','ref_pocket']).to_csv(O/(n+'.csv'),index=False)
    assert len(M)==len(IDS)*sum(Q.status=='PASS');assert not M[M.status=='MATCH'].duplicated(['sequence_key','target_pocket']).any()
    d=pd.DataFrame()
    M[M.C==1].merge(F[F.spacing_A==.75][['sequence_key','ref_pocket','fixed_free_Jaccard','fixed_volume_ratio','lining_chemical_class']],on=['sequence_key','ref_pocket']).to_csv(O/'group_C_detail.csv',index=False)
    qc=dict(n_models=len(Q),n_pass=int((Q.status=='PASS').sum()),n_failed=int((Q.status!='PASS').sum()),n_subpocket_tests=len(M),n_matches=int((M.status=='MATCH').sum()),n_no_match=int((M.status=='NO_MATCH').sum()),fpocket_binary_sha256=hashlib.sha256(Path(exe).read_bytes()).hexdigest(),inputs={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [a.tm,a.structures,a.reference]})
    (O/'run_QC.json').write_text(json.dumps(qc,indent=2));print(qc)
if __name__=='__main__':main()
