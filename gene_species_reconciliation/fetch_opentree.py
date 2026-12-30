import csv,json,subprocess,concurrent.futures,pathlib,re,sys
P=pathlib.Path('gene_species_reconciliation');cache=P/'opentree_cache';cache.mkdir(exist_ok=True)
def post(ep,payload):
 r=subprocess.run(['curl','-sS','--max-time','30','-X','POST','https://api.opentreeoflife.org/v3/'+ep,'-H','Content-Type: application/json','-d',json.dumps(payload)],capture_output=True,text=True)
 try:return json.loads(r.stdout)
 except:return {'error':r.stderr or r.stdout[:500]}
def fetch(r):
 p=cache/(r['taxid']+'.json')
 if p.exists():v=json.loads(p.read_text())
 else:
  v=post('taxonomy/taxon_info',{'source_id':'ncbi:'+r['taxid']});p.write_text(json.dumps(v))
 return {'taxid':r['taxid'],'ncbi_name':r['species'],'ncbi_rank':r['rank'],'ott_id':v.get('ott_id',''),'ott_name':v.get('name',''),'ott_rank':v.get('rank',''),'suppressed_from_synth':v.get('is_suppressed_from_synth',''),'source_match':('ncbi:'+r['taxid']) in v.get('tax_sources',[]),'error':v.get('error',v.get('message',''))}
r=list(csv.DictReader(open('gene_tree_v2/species_taxonomy_metadata.csv',encoding='utf-8-sig')))
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:rows=list(ex.map(fetch,r))
with (P/'opentree_taxid_mapping.csv').open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('mapped',sum(bool(x['ott_id']) for x in rows),'source_match',sum(x['source_match'] for x in rows),flush=True)
about=post('tree_of_life/about',{});(P/'opentree_about.json').write_text(json.dumps(about,indent=2))
ids=sorted({int(x['ott_id']) for x in rows if x['ott_id'] and x['source_match'] and x['suppressed_from_synth']!=True})
res=post('tree_of_life/induced_subtree',{'ott_ids':ids,'label_format':'id'})
(P/'opentree_induced_response.json').write_text(json.dumps(res,indent=2))
print('induced keys',res.keys(),str(res)[:300],flush=True)
if 'newick' in res:(P/'opentree_species.nwk').write_text(res['newick']+'\n')
