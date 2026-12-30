"""Compute actual solvent accessible surface area (SASA) of each mapped 30-site region.
No TM-align rerun; domain isolated, same 128-point 1.4-A Shrake-Rupley as reference."""
import sys,zipfile,os
from pathlib import Path
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path('georesults').resolve()))
from analyze_BTRC_pocket_geometry import heavy,sasa
O=Path('pocket30_properties')
R=pd.read_csv('pocket30_main/reference_regions.csv').set_index('region')
def worker(job):
 key,start,end,lists=job
 try:
  with zipfile.ZipFile('inputs/BTRC_downloaded_structures_V2_results(1).zip') as z:at=heavy(z.read('structures/'+key+'.cif'),'A')
  at=at[at.pos.between(start,end)].reset_index(drop=True)
  c=at[at.atom=='CA'].set_index('pos');positions=set(t for l in lists.values() for t in l)
  assert positions.issubset(c.index)
  ss=sasa(at,positions)
  rows=[]
  for region,ts in lists.items():
   rows.append(dict(sequence_key=key,region=region,n_mapped=len(ts),n70=sum(c.loc[t,'b']>=70 for t in ts),n90=sum(c.loc[t,'b']>=90 for t in ts),SASA_A2=sum(ss.get(t,0.) for t in ts),reference_SASA_A2=R.loc[region,'SASA_A2'],SASA_ratio=sum(ss.get(t,0.) for t in ts)/R.loc[region,'SASA_A2']))
  return rows,None
 except Exception as e:return [],(key,repr(e))
def main():
 d=pd.read_csv(O/'all120_mapping_and_properties.csv');st=pd.read_csv('tmresults/TM_align_all_models.csv').set_index('sequence_key')
 jobs=[]
 for key,x in d.groupby('sequence_key'):
  l={name:list(v.TM_position.dropna().astype(int)) for name,v in x.groupby('region')}
  jobs.append((key,st.loc[key,'domain_start'],st.loc[key,'domain_end'],l))
 rows=[];errs=[]
 with ProcessPoolExecutor(max_workers=6) as ex:
  for i,(rr,e) in enumerate(ex.map(worker,jobs,chunksize=1),1):
   rows.extend(rr)
   if e:errs.append(e)
   if i%100==0:print(i,'/',len(jobs),'errors',len(errs),flush=True)
 a=pd.DataFrame(rows);a.to_csv(O/'region_SASA_by_model.csv',index=False)
 pd.DataFrame(errs,columns=['sequence_key','error']).to_csv(O/'SASA_errors.csv',index=False)
 print(len(a),len(errs),flush=True)
if __name__=='__main__':main()
