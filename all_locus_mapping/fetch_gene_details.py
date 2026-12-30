#!/usr/bin/env python3
import argparse, pathlib,json,re,subprocess,concurrent.futures as cf,hashlib,time,csv,urllib.parse
P=pathlib.Path
def stable(s):return re.sub(r'\.\d+$','',s)
def prop(x,k):return next((p['value'] for p in x.get('properties',[]) if p['key']==k),'')
def main():
 a=argparse.ArgumentParser();a.add_argument('--out',default='all_locus_mapping');a.add_argument('--mouse',default='mouse_locus_mapping/uniprot_batch.json');v=a.parse_args();o=P(v.out);g=o/'gene_cache';g.mkdir(exist_ok=True)
 entries=[e for p in (o/'cache').glob('*.json') for e in json.loads(p.read_text())['results']]+json.load(open(v.mouse))['results']
 en=set();nc=set()
 for e in entries:
  for x in e.get('uniProtKBCrossReferences',[]):
   if x['database']=='GeneID' and x['id'].isdigit():nc.add(x['id'])
   if x['database'] in ('Ensembl','EnsemblMetazoa'):
    k=stable(prop(x,'GeneId'))
    if k.startswith('ENS') and re.fullmatch(r'[A-Za-z0-9_]+',k):en.add(k)
 jobs=[]
 for kind,s,n in [('ensembl',en,150),('ncbi',nc,150)]:
  tmp=sorted(s)
  jobs.extend((kind,tmp[i:i+n]) for i in range(0,len(tmp),n))
 print('Ensembl gene IDs',len(en),'NCBI Gene IDs',len(nc),'requests',len(jobs),flush=True)
 def fetch(job):
  k,ids=job;p=g/(k+'_'+hashlib.sha256(' '.join(ids).encode()).hexdigest()[:14]+'.json')
  if k=='ensembl':url='https://rest.ensembl.org/lookup/id';extra=['-H','Content-Type: application/json','-H','Accept: application/json','-d',json.dumps({'ids':ids})]
  else:url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(dict(db='gene',id=','.join(ids),retmode='json'));extra=[]
  err=''
  for i in range(3):
   try:
    if not p.exists():
     t=p.with_suffix('.tmp');r=subprocess.run(['curl','-fLsS','--connect-timeout','12','--max-time','60',*extra,url,'-o',str(t)],capture_output=True,text=True)
     if r.returncode:raise ValueError(r.stderr)
     d=json.loads(t.read_text())
     if 'error' in d: raise ValueError(str(d['error']))
     if k=='ncbi' and 'result' not in d:raise ValueError(str(d)[:150])
     t.replace(p)
    d=json.loads(p.read_text());ret=len(d) if k=='ensembl' else len(d['result'].get('uids',[]));return dict(database=k,requested=len(ids),returned=ret,status='OK',file=p.name,ids=';'.join(ids),error='')
   except Exception as e:err=str(e);time.sleep(2+i)
  return dict(database=k,requested=len(ids),returned=0,status='FAILED',file=p.name,ids=';'.join(ids),error=err)
 res=[]
 # NCBI requests rate-limited to <=3/second by modest parallelism.
 with cf.ThreadPoolExecutor(max_workers=3) as ex:
  for f in cf.as_completed([ex.submit(fetch,j) for j in jobs]):
   r=f.result();res.append(r);print(r['database'],r['status'],r['returned'],len(res),'/',len(jobs),flush=True)
   with (o/'gene_request_audit.csv').open('w',newline='') as h:w=csv.DictWriter(h,fieldnames=list(r));w.writeheader();w.writerows(res)
if __name__=='__main__': main()
