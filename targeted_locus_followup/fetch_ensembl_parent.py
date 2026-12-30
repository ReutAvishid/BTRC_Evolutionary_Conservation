import pathlib,json,csv,subprocess
C=pathlib.Path('targeted_locus_followup/cache')
def look(ids,name):
 p=C/name
 if not p.exists():
  r=subprocess.run(['curl','-fLsS','--max-time','90','-H','Content-Type: application/json','-H','Accept: application/json','-d',json.dumps({'ids':sorted(ids)}),'https://rest.ensembl.org/lookup/id','-o',str(p)],check=True)
 return json.load(open(p))
pro=json.load(open(C/'ensembl_protein_lookup.json'))
tr=look({d['Parent'] for d in pro.values() if d and d.get('Parent')},'ensembl_transcript_lookup.json')
r=list(csv.DictReader(open('all_locus_mapping/priority_followup_818_domain_PASS_records.csv',encoding='utf-8-sig')))
ids={d['Parent'] for d in tr.values() if d and d.get('Parent')}|{x for a in r for x in a['raw_ensembl_gene_ids'].split(';') if x and not x.startswith('ENS')}
g=look(ids,'ensembl_parent_gene_lookup.json')
print(len(pro),len(tr),len(g),sum(bool(v) for v in g.values()))
