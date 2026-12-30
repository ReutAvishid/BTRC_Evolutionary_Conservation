#!/usr/bin/env python3
import argparse,concurrent.futures as cf,csv,json,pathlib,re,subprocess,urllib.parse,zipfile,time,hashlib
P=pathlib.Path
def load(z):
 with zipfile.ZipFile(z) as f:return list(csv.DictReader(f.open('unified_candidates.csv').read().decode('utf-8-sig').splitlines()))
def main():
 a=argparse.ArgumentParser();a.add_argument('input');a.add_argument('--out',default='all_locus_mapping');a.add_argument('--mouse',default='mouse_locus_mapping/uniprot_batch.json');a.add_argument('--workers',type=int,default=6);args=a.parse_args()
 out=P(args.out);cache=out/'cache';cache.mkdir(parents=True,exist_ok=True)
 rows=load(args.input); mouse=json.load(open(args.mouse))['results']; m={e['primaryAccession'] for e in mouse}
 # Include all other valid base accessions, including those with isoform suffix; exact isoform validation is separate.
 valid=re.compile(r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$')
 ac=sorted({r['accession'].split('-')[0] for r in rows if valid.fullmatch(r['accession'].split('-')[0])}-m)
 fields='accession,organism_id,organism_name,sequence,gene_names,reviewed,xref_ensembl,xref_ensemblmetazoa,xref_geneid,xref_mgi,xref_refseq,xref_proteomes,xref_flybase,xref_wormbase,xref_zfin,xref_rgd,xref_hgnc,protein_existence,fragment'
 chunks=[ac[i:i+100] for i in range(0,len(ac),100)]
 def task(pair):
  i,ids=pair; name=f'{i:03d}_{hashlib.sha256(" ".join(ids).encode()).hexdigest()[:10]}.json';p=cache/name
  url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode(dict(query='('+' OR '.join('accession:'+x for x in ids)+')',format='json',size=500,fields=fields))
  err=''
  for attempt in range(3):
   try:
    if not p.exists():
     t=p.with_suffix('.tmp');r=subprocess.run(['curl','-fLsS','--connect-timeout','12','--max-time','45',url,'-o',str(t)],capture_output=True,text=True)
     if r.returncode:raise ValueError(r.stderr.strip())
     j=json.loads(t.read_text()); assert isinstance(j['results'],list);t.replace(p)
    j=json.loads(p.read_text());return dict(batch=i,requested=len(ids),returned=len(j['results']),file=name,status='OK',error='',requested_ids=';'.join(ids),url=url)
   except Exception as e:
    err=str(e);time.sleep(1+attempt)
  return dict(batch=i,requested=len(ids),returned=0,file=name,status='FAILED',error=err,requested_ids=';'.join(ids),url=url)
 print('unique nonmouse base accessions',len(ac),'batches',len(chunks),flush=True)
 results=[]
 with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
  for f in cf.as_completed([ex.submit(task,p) for p in enumerate(chunks)]):
   r=f.result();results.append(r);print(r['batch'],r['status'],r['returned'],f'{len(results)}/{len(chunks)}',r['error'][:120],flush=True)
   with (out/'request_audit.csv').open('w',newline='') as f2:
    w=csv.DictWriter(f2,fieldnames=list(r));w.writeheader();w.writerows(sorted(results,key=lambda x:x['batch']))
if __name__=='__main__':main()
