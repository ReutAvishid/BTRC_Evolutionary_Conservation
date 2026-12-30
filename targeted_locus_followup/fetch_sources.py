import json,csv,subprocess,urllib.parse,concurrent.futures as cf,pathlib,time,zipfile
O=pathlib.Path('targeted_locus_followup'); C=O/'cache';C.mkdir(exist_ok=True)
R=list(csv.DictReader(open('all_locus_mapping/priority_followup_818_domain_PASS_records.csv',encoding='utf-8-sig')))
A=sorted({r['accession'] for r in R if r['identity_status']=='EXACT_RECORD_TAXON' and r['accession']})
Z=zipfile.ZipFile('inputs/BTRC_unified_dataset.zip'); S=list(csv.DictReader(Z.read('source_evidence.csv').decode('utf-8-sig').splitlines()))
P=sorted({r['ensembl_id'] for r in S if r['candidate_id'] in {x['candidate_id'] for x in R if x['mapping_status']=='NOT_IDENTITY_VERIFIED'} and r['ensembl_id']})
def fetch(name,url,data=None):
 p=C/name
 if p.exists():return name,'cached'
 for i in range(2):
  t=p.with_suffix('.tmp')
  args=['curl','-fLsS','--connect-timeout','10','--max-time','50']
  if data is not None:args+=['-H','Content-Type: application/json','-H','Accept: application/json','-d',json.dumps(data)]
  r=subprocess.run(args+[url,'-o',str(t)],capture_output=True,text=True)
  if r.returncode==0:
   try:json.loads(t.read_text()) if p.suffix=='.json' else None
   except:continue
   t.replace(p);return name,'OK'
  err=r.stderr;time.sleep(1)
 return name,err
jobs=[]
for i in range(0,len(A),100):
 url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode(dict(query='('+' OR '.join('accession:'+x for x in A[i:i+100])+')',format='json',size=500,fields='accession,organism_id,organism_name,sequence,gene_names,xref_embl,xref_refseq,xref_ensembl,xref_ensemblmetazoa,xref_geneid,xref_proteomes'))
 jobs.append((f'uniprot_{i//100}.json',url,None))
jobs += [('ensembl_protein_lookup.json','https://rest.ensembl.org/lookup/id',{'ids':P}),('ensembl_protein_sequences.json','https://rest.ensembl.org/sequence/id',{'ids':P,'type':'protein'}),('ensembl_species.json','https://rest.ensembl.org/info/species?content-type=application/json',None),('ensembl_metazoa_species.json','https://rest.ensembl.org/info/species?division=EnsemblMetazoa&content-type=application/json',None)]
print('UniProt accessions',len(A),'Ensembl archived proteins',len(P),flush=True)
with cf.ThreadPoolExecutor(max_workers=5) as ex:
 for f in cf.as_completed([ex.submit(fetch,*j) for j in jobs]):print(*f.result(),flush=True)
