import csv,pathlib,subprocess,urllib.parse
p=pathlib.Path('targeted_locus_followup')
a=list(csv.DictReader((p/'BTRC_818_targeted_locus_audit.csv').open(encoding='utf-8-sig')))
h={x['candidate_id'] for x in a if not x['new_gene_group']}
e=list(csv.DictReader((p/'protein_source_evidence.csv').open(encoding='utf-8-sig')))
ids=sorted({v.replace('GeneID:','') for x in e if x['candidate_id'] in h and x['exact_sequence']=='True' and x['exact_taxon']=='True' for v in x['protein_geneid'].split(';') if v})
out=p/'cache/ncbi_gene_rescue.json'
if ids and not out.exists():
 url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(dict(db='gene',id=','.join(ids),retmode='json'))
 subprocess.run(['curl','-fLsS','--max-time','60',url,'-o',str(out)],check=True)
