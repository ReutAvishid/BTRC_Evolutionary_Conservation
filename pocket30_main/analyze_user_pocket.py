#!/usr/bin/env python3
"""User-defined 30 residues: contact split + matched reference surface-region geometry."""
import os,sys,zipfile,io,json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from Bio.SeqUtils import seq1
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path('georesults').resolve()))
from analyze_BTRC_pocket_geometry import heavy,coords,transform,clearance,sasa,makegrid
O=Path('pocket30_main')
SITES='Y271 R285 G308 S309 L311 S325 A349 L351 H352 K365 R367 R390 A391 A392 N394 S407 G408 D409 R410 R431 G432 I433 A434 S448 D449 L472 R474 Y488 R521 F523'.split()
TARGET=set(int(s[1:]) for s in SITES)
def write(x,n):pd.DataFrame(x).to_csv(O/n,index=False,encoding='utf-8-sig')
def cmap(raw,tar,ref):
 lines=raw.splitlines();i=next(i for i,l in enumerate(lines) if 'denotes residue pairs' in l)
 t,_,r=lines[i+1:i+4];tc=tar[tar.atom=='CA'].sort_values('pos');rc=ref[ref.atom=='CA'].sort_values('pos')
 assert t.replace('-','')==''.join(seq1(a) for a in tc.aa3)
 assert r.replace('-','')==''.join(seq1(a) for a in rc.aa3)
 ii=jj=0;mp={}
 for a,b in zip(t,r):
  if a!='-' and b!='-':mp[int(rc.pos.iloc[jj])]=int(tc.pos.iloc[ii])
  ii+=a!='-';jj+=b!='-'
 return mp
def stat(x): 
 a=pd.Series(x).dropna()
 return {'n':len(a),'mean':a.mean(),'median':a.median(),'Q1':a.quantile(.25),'Q3':a.quantile(.75)}
def main():
 global REF,REGIONS,MAP,CONTACTS
 raw=zipfile.ZipFile('inputs/beta_trcp_reference.zip').read('1P22.cif')
 REF=heavy(raw,'A',True);REF=REF[REF.pos.between(222,569)].reset_index(drop=True)
 pep=heavy(raw,'C',True,True);p=coords(pep); tree=cKDTree(p)
 ca=REF[REF.atom=='CA'].set_index('pos'); aa={i:seq1(r.aa3) for i,r in ca.iterrows()}
 assert all(aa[int(s[1:])]==s[0] for s in SITES)
 sas=sasa(REF,set(ca.index))
 dist={int(k):float(tree.query(coords(v))[0].min()) for k,v in REF.groupby('pos')}
 sites=[]
 for lab in SITES:
  pos=int(lab[1:]);sites.append(dict(label=lab,pos=pos,aa=lab[0],min_peptide_heavy_distance_A=dist[pos],contact_4A=dist[pos]<=4,contact_4_5A=dist[pos]<=4.5,contact_5A=dist[pos]<=5,reference_SASA_A2=sas[pos]))
 write(sites,'reference_30_contact_definition.csv')
 CONTACTS={h:{s['pos'] for s in sites if s['min_peptide_heavy_distance_A']<=h} for h in (4,4.5,5)}
 print('contact counts',[(h,len(v)) for h,v in CONTACTS.items()],flush=True)
 def features(ss):
  v=coords(ca.loc[sorted(ss)]); rg=np.sqrt(np.mean(np.sum((v-v.mean(0))**2,axis=1)))
  return np.array([sum(sas[i] for i in ss),rg])
 ft=features(TARGET)
 # Every candidate has exactly 30 non-target residues >5 A from peptide. Seed each exposed CA,
 # nearest positions by 3D CA distance, selects solely on reference, never model outcomes.
 pool=sorted(set(ca.index)-TARGET-{k for k,v in dist.items() if v<=5})
 candidates={}
 for i in pool:
  if sas[i]<10:continue
  dd=np.linalg.norm(coords(ca.loc[pool])-ca.loc[i,['x','y','z']].to_numpy(float),axis=1)
  ss=frozenset(np.array(pool)[np.argsort(dd,kind='stable')[:30]])
  f=features(ss)
  candidates[ss]=float(np.linalg.norm(np.log(f/ft)))
 def grid(ss,h):
  g,_,_=makegrid(coords(REF[REF.pos.isin(ss)]),h,4.)
  fr=clearance(g,REF)>=1.4
  return g,fr
 g,fr=grid(TARGET,1.)
 targetfeat=np.r_[ft,len(g),fr.sum()]
 tg=set(map(tuple,np.rint(g).astype(int)))
 rows=[];cands=[]
 # evaluate top 40 by geometry/SASA prefilter. Grid matching adds volume and accessible volume.
 for j,(ss,pre) in enumerate(sorted(candidates.items(),key=lambda x:(x[1],sorted(x[0])))[:40]):
  g,fr=grid(ss,1.); feat=np.r_[features(ss),len(g),fr.sum()]
  ov=len(tg & set(map(tuple,np.rint(g).astype(int))))/len(tg)
  score=float(np.linalg.norm(np.log(feat/targetfeat)))
  row=dict(candidate=j,positions=';'.join(map(str,sorted(ss))),SASA_A2=feat[0],Rg_A=feat[1],ROI_volume_A3=feat[2],reference_free_A3=feat[3],SASA_ratio=feat[0]/targetfeat[0],Rg_ratio=feat[1]/targetfeat[1],ROI_ratio=feat[2]/targetfeat[2],free_ratio=feat[3]/targetfeat[3],ROI_target_overlap_fraction=ov,score=score,selected=False,region='')
  rows.append(row);cands.append((ss,row))
 chosen=[]
 for ss,row in sorted(cands,key=lambda r:(r[1]['score'],r[1]['candidate'])):
  if row['ROI_target_overlap_fraction']>.10 or any(len(ss&x)>12 for x in chosen):continue
  chosen.append(ss);row.update(selected=True,region='C'+str(len(chosen)))
  if len(chosen)==3:break
 assert chosen,'No suitable controls'
 write(rows,'control_candidate_audit.csv')
 names=['TARGET']+['C'+str(i+1) for i in range(len(chosen))]
 REGIONS={}
 rr=[]
 for name,ss in zip(names,[TARGET]+chosen):
  REGIONS[name]=(ss,{h:grid(ss,h) for h in (1.,.75)})
  g,fr=REGIONS[name][1][1.]
  rr.append(dict(region=name,n_residues=len(ss),residues=';'.join(aa[i]+str(i) for i in sorted(ss)),SASA_A2=features(ss)[0],Rg_A=features(ss)[1],ROI_volume_A3=len(g),reference_free_A3=fr.sum(),min_peptide_distance_A=min(dist[i] for i in ss)))
 write(rr,'reference_regions.csv')
 print('chosen',rr,flush=True)
 a=pd.read_csv('simonetta5_analysis/Simonetta_30_mapping_audit.csv');MAP={k:d.set_index('pdb_position').to_dict('index') for k,d in a.groupby('sequence_key')}
 st=pd.read_csv('tmresults/TM_align_all_models.csv').to_dict('records')
 with ProcessPoolExecutor(max_workers=6) as ex:
  allg=[];alls=[];errs=[]
  for j,(g,s,e) in enumerate(ex.map(worker,st,chunksize=1),1):
   allg.extend(g);alls.extend(s);errs.extend(e)
   if j%50==0:print(j,'/455, errors',len(errs),flush=True)
 write(allg,'geometry_by_model_region.csv');write(alls,'contact_split_geometry_by_model.csv')
 pd.DataFrame(errs,columns=['sequence_key','error']).to_csv(O/'errors.csv',index=False)
 print('finished',len(allg),len(alls),'errors',len(errs),flush=True)
def worker(st):
 key=st['sequence_key'];rows=[];sp=[]
 try:
  with zipfile.ZipFile('inputs/BTRC_downloaded_structures_V2_results(1).zip') as z:at=heavy(z.read('structures/'+key+'.cif'),'A')
  at=at[at.pos.between(st['domain_start'],st['domain_end'])].reset_index(drop=True)
  raw=Path('tmresults/TM_align_raw',key+'.txt').read_text()
  mp=cmap(raw,at,REF)
  at[['x','y','z']]=transform(coords(at),raw)
  ca=at[at.atom=='CA'].set_index('pos');refca=REF[REF.atom=='CA'].set_index('pos')
  for p,d in MAP[key].items():
   if pd.notna(d['TM_target_position']):assert mp[p]==int(d['TM_target_position'])
  for name,(ss,grids) in REGIONS.items():
   positions=sorted(ss);ms=[mp[p] for p in positions if p in mp]
   cov=len(ms);n70=sum(ca.loc[t,'b']>=70 for t in ms);n90=sum(ca.loc[t,'b']>=90 for t in ms)
   for h,(g,old) in grids.items():
    new=clearance(g,at)>=1.4
    rows.append(dict(sequence_key=key,region=name,spacing_A=h,mapped_n=cov,n70=n70,n90=n90,free_Jaccard=(old&new).sum()/(old|new).sum(),free_volume_ratio=new.sum()/old.sum(),reference_free_A3=old.sum()*h**3,model_free_A3=new.sum()*h**3))
  if all(p in mp and MAP[key][p]['mapping_status']=='agree' for p in TARGET):
   pp=sorted(TARGET);ts=[mp[p] for p in pp];x=coords(ca.loc[ts]);y=coords(refca.loc[pp]);b=ca.loc[ts,'b'].to_numpy()
   X=x-x.mean(0);Y=y-y.mean(0);u,_,v=np.linalg.svd(X.T@Y);D=np.eye(3);D[-1,-1]=np.sign(np.linalg.det(u@v));e=np.linalg.norm(X@u@D@v+y.mean(0)-y,axis=1)
   for h,c in CONTACTS.items():
    for n,ss in [('contact',c),('other',TARGET-c)]:
     ii=np.array([p in ss for p in pp]);k=np.triu_indices(ii.sum(),1)
     ds=np.linalg.norm(x[ii,None]-x[None,ii],axis=2)[k]-np.linalg.norm(y[ii,None]-y[None,ii],axis=2)[k]
     sp.append(dict(sequence_key=key,contact_cutoff_A=h,site_set=n,n_sites=ii.sum(),all30_p70=bool((b>=70).all()),all30_p90=bool((b>=90).all()),RMSD_same30fit_A=np.sqrt(np.mean(e[ii]**2)),pairwise_distance_RMSE_A=np.sqrt(np.mean(ds**2))))
  return rows,sp,[]
 except Exception as e:return [],[],[(key,repr(e))]
if __name__=='__main__':main()
