import json,glob,subprocess,urllib.parse,concurrent.futures as cf,pathlib,time,xml.etree.ElementTree as ET
O=pathlib.Path('targeted_locus_followup');C=O/'cache'
def prop(x,k):return next((p['value'] for p in x.get('properties',[]) if p['key']==k),'')
E=[e for p in C.glob('uniprot_*.json') for e in json.load(open(p))['results']]
ids=sorted({p for e in E for x in e.get('uniProtKBCrossReferences',[]) for p in ([prop(x,'ProteinId')] if x['database']=='EMBL' else [x['id']] if x['database']=='RefSeq' else []) if p and p!='-'})
print(len(E),'UniProt records;',len(ids),'linked INSDC/RefSeq proteins',flush=True)
def task(job):
 i,ss=job;p=C/f'genpept_{i:02d}.xml';url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(dict(db='protein',id=','.join(ss),rettype='gp',retmode='xml'))
 for a in range(2):
  try:
   if not p.exists():
    t=p.with_suffix('.tmp');r=subprocess.run(['curl','-fLsS','--max-time','75','--connect-timeout','10',url,'-o',str(t)],capture_output=True,text=True)
    if r.returncode:raise ValueError(r.stderr)
    ET.parse(t);t.replace(p)
   root=ET.parse(p).getroot();return (i,len(ss),len(root.findall('GBSeq')),'OK')
  except Exception as e:err=str(e);time.sleep(2)
 return (i,len(ss),0,err)
with cf.ThreadPoolExecutor(max_workers=3) as ex:
 for f in cf.as_completed([ex.submit(task,(i//60,ids[i:i+60])) for i in range(0,len(ids),60)]):print(*f.result(),flush=True)
