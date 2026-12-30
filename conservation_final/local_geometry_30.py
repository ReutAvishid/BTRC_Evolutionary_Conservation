#!/usr/bin/env python3
"""Compute NEW geometry metrics for 30 / 5 / 25 mapped CA sites.
No rerun of TM-align, Fpocket or structure prediction. 30-site fit only.
"""
import zipfile,csv,collections,io,pathlib,json
import numpy as np
P=pathlib.Path('conservation_final')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def write(p,r):
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
R=read('tmresults/reference_coordinate_index.csv'); ref={int(r['pdb_position']):(r['aa'],np.array([float(r[k]) for k in ['x','y','z']])) for r in R}
mapr=read('simonetta5_analysis/Simonetta_30_mapping_audit.csv');groups=collections.defaultdict(list)
for r in mapr:groups[r['sequence_key']].append(r)
assert len(groups)==455
aa3=dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),'ACDEFGHIKLMNPQRSTVWY'))
def ca(data):
 lines=data.decode('utf-8').splitlines();i=next(i for i,l in enumerate(lines) if l.startswith('_atom_site.group_PDB'));fields=[]
 while lines[i].startswith('_atom_site.'):fields.append(lines[i].split('.')[1].strip());i+=1
 ix={k:j for j,k in enumerate(fields)};out={};chains=set()
 for l in lines[i:]:
  if not l.startswith('ATOM '):
   if l.startswith('#') or l.startswith('loop_') or l.startswith('_'):break
   continue
  a=l.split()
  if len(a)!=len(fields):raise ValueError('atom row field count')
  if a[ix['label_atom_id']]!='CA' or a[ix['pdbx_PDB_model_num']]!='1' or a[ix['label_alt_id']] not in ('.','?','A'):continue
  n=int(a[ix['label_seq_id']]);assert n not in out
  out[n]=(aa3[a[ix['label_comp_id']]],np.array([float(a[ix[k]]) for k in ['Cartn_x','Cartn_y','Cartn_z']]),float(a[ix['B_iso_or_equiv']]))
  chains.add(a[ix['auth_asym_id']])
 assert len(chains)==1 and out
 return out
def kabsch(x,y):
 X=x-x.mean(0);Y=y-y.mean(0);u,s,v=np.linalg.svd(X.T@Y)
 D=np.eye(3);D[-1,-1]=np.sign(np.linalg.det(u@v));return X@u@D@v+y.mean(0)
rows=[];sites=[]
z=zipfile.ZipFile('inputs/BTRC_downloaded_structures_V2_results(1).zip')
for key,rr in groups.items():
 assert len(rr)==30; c=ca(z.read('structures/'+key+'.cif'))
 x=[];y=[];pl=[];labels=[];sets=[]
 for r in rr:
  pos=int(r['pdb_position']); assert ref[pos][0]==r['reference_aa']
  if r['mapping_status']!='agree' or not r['TM_target_position']:continue
  n=int(float(r['TM_target_position']));a,xyz,b=c[n];assert a==r['TM_aa'];x.append(xyz);y.append(ref[pos][1]);pl.append(b);labels.append(r['reference_label']);sets.append(r['site_set'])
 x=np.array(x);y=np.array(y);pl=np.array(pl);sets=np.array(sets);labs=np.array(labels)
 for threshold in [0,70,90]:
  ok=pl>=threshold; n=int(ok.sum());row=dict(sequence_key=key,threshold=threshold,mapped_sites=len(pl),eligible_sites=n,full30=n==30,fit30_RMSD_A='',Simonetta5_RMSD_same30fit_A='',Other25_RMSD_same30fit_A='',Simonetta5_pairwise_distance_RMSE_A='',Other25_pairwise_distance_RMSE_A='',mean_plddt=float(np.mean(pl)) if len(pl) else '')
  if n==30:
   xf=kabsch(x,y);e=np.linalg.norm(xf-y,axis=1);row['fit30_RMSD_A']=float(np.sqrt(np.mean(e*e)))
   for s,l in [('Simonetta_5','Simonetta5'),('Other_25','Other25')]:
    m=sets==s;assert m.sum()==(5 if l=='Simonetta5' else 25)
    row[l+'_RMSD_same30fit_A']=float(np.sqrt(np.mean(e[m]**2)))
    a=x[m];b=y[m];ii=np.triu_indices(len(a),1);diff=np.linalg.norm(a[:,None]-a[None,:],axis=2)[ii]-np.linalg.norm(b[:,None]-b[None,:],axis=2)[ii];row[l+'_pairwise_distance_RMSE_A']=float(np.sqrt(np.mean(diff**2)))
   if threshold==70:
    for lab,v,b in zip(labs,e,pl):sites.append(dict(sequence_key=key,reference_label=lab,displacement_after_30fit_A=float(v),plddt=float(b)))
  rows.append(row)
write(P/'local_geometry_30_5_25_by_model.csv',rows);write(P/'local_geometry_30_site_displacements70.csv',sites)
q={t:sum(r['threshold']==t and r['full30'] for r in rows) for t in [0,70,90]};print(q);(P/'new_geometry_QC.json').write_text(json.dumps(q,indent=2))
