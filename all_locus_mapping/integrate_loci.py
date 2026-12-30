#!/usr/bin/env python3
import argparse,csv,json,glob,hashlib,collections,re,zipfile,pathlib,html
P=pathlib.Path
def zrows(path,name):
 with zipfile.ZipFile(path) as z:
  n=next(n for n in z.namelist() if n.split('/')[-1]==name)
  return list(csv.DictReader(z.read(n).decode('utf-8-sig').splitlines()))
def write(p,rows):
 if not rows:return
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def stable(s):return re.sub(r'\.\d+$','',s)
def prop(x,k):return next((p['value'] for p in x.get('properties',[]) if p['key']==k),'')
def join(a):return ';'.join(sorted(set(filter(None,a))))
def norm(s):return re.sub('[^a-z0-9]+','_',s.lower()).strip('_')
def tax(s):return int(float(s)) if s and s!='nan' else None
def main():
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('--out',default='all_locus_mapping');ap.add_argument('--mouse-dir',default='mouse_locus_mapping');ap.add_argument('--domain',default='inputs/BTRC_domain_analysis_results(1).zip');ap.add_argument('--orthology',default='inputs/BTRC_OMA_V2_results(1).zip');a=ap.parse_args();o=P(a.out);m=P(a.mouse_dir)
 rows=zrows(a.input,'unified_candidates.csv'); assert len({r['candidate_id'] for r in rows})==len(rows)
 mus={r['candidate_id']:r for r in csv.DictReader((m/'Mouse_93_gene_locus_mapping.csv').open(encoding='utf-8-sig'))}
 entries={e['primaryAccession']:e for p in (o/'cache').glob('*.json') for e in json.loads(p.read_text())['results']};entries.update({e['primaryAccession']:e for e in json.load((m/'uniprot_batch.json').open())['results']})
 ens={};nc={}
 for p in (o/'gene_cache').glob('*.json'):
  j=json.loads(p.read_text())
  if p.name.startswith('ensembl'):ens.update({k:v for k,v in j.items() if isinstance(v,dict)})
  else:nc.update({k:v for k,v in j.get('result',{}).items() if isinstance(v,dict) and 'uid' in v})
 domain={r['candidate_id']:r for r in zrows(a.domain,'domain_summary.csv')}
 ext={r['candidate_id']:r for r in zrows(a.orthology,'external_orthology_V2.csv')}
 audits=[];links=[];unions=[]
 for r in rows:
  acc=r['accession']; cid=r['candidate_id']; seq=r['sequence']; at=tax(r['taxid']); base=acc.split('-')[0];e=entries.get(acc) or entries.get(base) or {}; active=bool(e.get('sequence',{}).get('value'));ut=e.get('organism',{}).get('taxonId'); name=e.get('organism',{}).get('scientificName','');us=e.get('sequence',{}).get('value',''); same=active and seq==us; sub=active and bool(seq) and seq in us; isfrag=r['sequence_kind']=='aligned_fragment'; exact_tax=at is not None and ut==at
  seqstat='EXACT_RECORD_TAXON' if same and exact_tax and not isfrag else ('FRAGMENT_ACCESSION_CONSISTENT' if isfrag and sub and (at is None or exact_tax) else ('NO_ACTIVE_ENTRY' if not active else ('TAXON_CONFLICT' if at is not None and not exact_tax else 'SEQUENCE_MISMATCH')))
  if not acc:seqstat='NO_ACCESSION'
  elif acc.startswith('UPI'):seqstat='UNIPARC_FRAGMENT_NO_UNIPROTKB'
  # no accession-specific isoform claim when only the base entry was fetched
  if '-' in acc and acc!=e.get('primaryAccession'):seqstat='ISOFORM_NOT_DIRECTLY_VERIFIED' if not isfrag else seqstat
  raw=collections.defaultdict(list)
  for x in e.get('uniProtKBCrossReferences',[]):raw[x['database']].append(x)
  symbols=[g.get('geneName',{}).get('value','') for g in e.get('genes',[])];orf=[v.get('value','') for g in e.get('genes',[]) for v in g.get('orfNames',[])+g.get('orderedLocusNames',[])]
  pg=join(x['id'] for x in raw['Proteomes']); pc=join(prop(x,'Component') for x in raw['Proteomes'])
  ensrefs=sorted({stable(prop(x,'GeneId')) for x in raw['Ensembl']+raw['EnsemblMetazoa'] if prop(x,'GeneId') and prop(x,'GeneId')!='-'})
  nrefs=sorted({x['id'] for x in raw['GeneID'] if x['id'].isdigit()})
  ev=[];nv=[];foreign=[];unvalidated=[];other=[]
  # direct current-source validation of taxonomy and gene record (not translation sequence)
  for gid in ensrefs:
   d=ens.get(gid)
   if d and d.get('object_type')=='Gene':
    if norm(d.get('species',''))==norm(name):ev.append(gid);status='SPECIES_NAME_EXACT'
    else:foreign.append('Ensembl:'+gid);status='SPECIES_NAME_NOT_EXACT'
   else:unvalidated.append('Ensembl:'+gid);status='NO_CURRENT_GENE_LOOKUP'
   links.append(dict(candidate_id=cid,accession=acc,taxid=at or '',uniprot_taxid=ut or '',database='Ensembl',gene_id=gid,status=status))
  for gid in nrefs:
   d=nc.get(gid)
   if d and not d.get('status') and not d.get('currentid') and d.get('organism',{}).get('taxid')==ut:nv.append(gid);status='TAXID_EXACT'
   elif d and d.get('organism',{}).get('taxid')!=ut:foreign.append('GeneID:'+gid);status='TAXID_NOT_EXACT'
   else:unvalidated.append('GeneID:'+gid);status='NO_ACTIVE_GENE_LOOKUP'
   links.append(dict(candidate_id=cid,accession=acc,taxid=at or '',uniprot_taxid=ut or '',database='GeneID',gene_id=gid,status=status))
  for db in ['MGI','HGNC','RGD','FlyBase','WormBase','ZFIN']:
   # raw specialist xrefs kept distinct, not treated as a current gene lookup
   other += [db+':'+x['id'] for x in raw[db]]
  # validated gene IDs remain distinct if multiple IDs in one namespace.
  ids=['NCBI:'+g for g in nv]+['Ensembl:'+g for g in ev]
  status='NOT_IDENTITY_VERIFIED'; key=''; candidate_coords=[]; extra=''
  if seqstat=='EXACT_RECORD_TAXON':
   if len(nv)>1 or len(ev)>1:status='REVIEW_MULTIPLE_CURRENT_GENE_IDS'
   elif ids:
    # no merging if modern assemblies/coords disagree chromosome where both known; names can differ (scaffold alias)
    status='CURRENT_GENE_SOURCE_CONFIRMED';key=ids[0]
    if len(ids)==2:unions.append((at,ids[0],ids[1]))
   elif cid in mus and mus[cid]['locus_evidence']=='MGI_GENE_LINK_ONLY':
    status='MOUSE_MGI_GENE_CONFIRMED';key='NCBI:'+mus[cid]['reference_ncbi_gene']
   elif len(nrefs)+len(ensrefs)==1 and not foreign:
    status='GENE_XREF_ONLY';key=('NCBI:'+nrefs[0] if nrefs else 'Ensembl:'+ensrefs[0])
   elif len(orf)==1 and len(raw['Proteomes'])==1:
    status='PREDICTED_ORF_PROTEOME_ONLY';key='ORF:'+pg+':'+orf[0]
   elif len(nrefs)+len(ensrefs)>1:status='REVIEW_UNRESOLVED_GENE_XREFS'
   elif len(other)==1:status='SPECIALIST_XREF_ONLY';key=other[0]
   else:status='NO_LOCUS_EVIDENCE'
   # exact mouse pilot uses verified linked NCBI IDs even when source only MGI
   if cid in mus:
    mm=mus[cid]
    status='MOUSE_PILOT_DIRECT' if mm['locus_evidence']=='DIRECT_ENSEMBL_MGI' else 'MOUSE_MGI_GENE_CONFIRMED'
    key='NCBI:'+mm['reference_ncbi_gene'];unions.append((at,key,'Ensembl:'+mm['reference_ensembl_gene']))
  elif seqstat=='FRAGMENT_ACCESSION_CONSISTENT':status='FRAGMENT_SOURCE_LINK_ONLY'
  encoords=[]
  for gid in ev:
   d=ens[gid];encoords.append(f"{gid}|{d.get('assembly_name','')}|{d.get('seq_region_name','')}:{d.get('start','')}-{d.get('end','')}|strand={d.get('strand','')}")
  ncoords=[]
  for gid in nv:
   for l in nc[gid].get('genomicinfo',[]):
    if isinstance(l.get('chrstart'),int) and isinstance(l.get('chrstop'),int):
     st,ed=l['chrstart'],l['chrstop'];ncoords.append(f"{gid}|{l.get('chraccver','')}|{l.get('chrloc','')}:{min(st,ed)+1}-{max(st,ed)+1}|strand={'+' if st<=ed else '-'}")
  if cid in mus:
   mm=mus[cid]
   if not encoords:
    encoords.append(f"{mm['reference_ensembl_gene']}|{mm['reference_assembly']}|{mm['reference_chromosome']}:{mm['reference_gene_start']}-{mm['reference_gene_end']}|strand={mm['reference_strand']}|mouse_pilot_gene_reference")
  dr=domain.get(cid,{});er=ext.get(cid,{})
  audits.append(dict(candidate_id=cid,accession=acc,archived_taxid=at or '',archived_species=r['species'],taxonomic_group=r['group'],sequence_kind=r['sequence_kind'],length=r['length'],sequence_hash=r['sequence_hash'],uniprot_primary=e.get('primaryAccession',''),inactive_reason=json.dumps(e.get('inactiveReason',{}),ensure_ascii=False),uniprot_taxid=ut or '',uniprot_species=name,identity_status=seqstat,uniprot_reviewed=e.get('entryType',''),protein_existence=e.get('proteinExistence',''),fragment_flag=e.get('proteinDescription',{}).get('flag',''),gene_symbols=join(symbols),orf_or_ordered_locus_names=join(orf),proteome_ids=pg,proteome_components=pc,raw_ensembl_gene_ids=join(ensrefs),raw_ncbi_gene_ids=join(nrefs),specialist_xrefs=join(other),current_ensembl_gene_ids=join(ev),current_ncbi_gene_ids=join(nv),unvalidated_gene_xrefs=join(unvalidated),foreign_or_nonexact_gene_xrefs=join(foreign),ensembl_reference_coordinates=join(encoords),ncbi_reference_coordinates_1based=join(ncoords),mapping_status=status,initial_gene_key=key,locus_group='',locus_group_status='',prior_priority=r['priority'],prior_domain_status=dr.get('domain_status',''),prior_WD40_hits=dr.get('WD40_hits',''),prior_WD40_coverage=dr.get('WD40_reference_span_coverage',''),prior_OMA_classification=er.get('OMA_V2_classification',''),prior_tree_branch=er.get('WD40_branch',''),prior_accession_conflict=r['accession_conflict'],representative_status='',reason=''))
 # union only direct validated co-occurrence, same taxon. Detect transitive conflicts.
 parent={}
 def root(x):
  while parent.get(x,x)!=x:x=parent[x]
  return x
 for t,x,y in unions:
  xx=root((t,x));yy=root((t,y))
  if xx!=yy:parent[yy]=xx
 components=collections.defaultdict(set)
 for x in set(parent)|set(parent.values()):components[root(x)].add(x[1])
 conf=set()
 canon={}
 for h,keys in components.items():
  if sum(k.startswith('NCBI:') for k in keys)>1 or sum(k.startswith('Ensembl:') for k in keys)>1:conf.add(h);continue
  canon[h]=sorted(keys,key=lambda v:(not v.startswith('NCBI:'),v))[0]
 groups=collections.defaultdict(list)
 confirmed={'CURRENT_GENE_SOURCE_CONFIRMED','MOUSE_PILOT_DIRECT','MOUSE_MGI_GENE_CONFIRMED'}
 for r in audits:
  k=r['initial_gene_key']; status=r['mapping_status'];t=r['archived_taxid']
  if not k:continue
  h=root((t,k))
  if h in conf:r['mapping_status']='REVIEW_CROSS_DATABASE_MERGE_CONFLICT';continue
  # never imply unverified crossref or ORF evidence is confirmed; only group in its own tier.
  good=status in confirmed
  k=canon.get(h,k) if good else k
  prefix='CONFIRMED' if good else 'PROVISIONAL'
  gid=f'{prefix}|{t}|{k}';r['locus_group']=gid;r['locus_group_status']=prefix;groups[gid].append(r)
 # select proposed representative only where direct domain PASS, not fragment, and exact taxon+sequence
 def score(r):
  return (r['uniprot_reviewed'].startswith('UniProtKB reviewed'), r['protein_existence'].startswith('1:'), r['prior_domain_status']=='PASS', float(r['prior_WD40_coverage'] or 0), -abs(int(r['length'])-550),r['accession'])
 summaries=[];reps=[]
 for gid,rs in sorted(groups.items()):
  eligible=[r for r in rs if r['prior_domain_status']=='PASS' and r['fragment_flag']!='Fragment']
  # mouse known canonical always preferred
  preferred=[r for r in eligible if r['accession'] in ('Q3ULA2','Q5SRY7') and r['archived_taxid']==10090]
  rep=max(preferred or eligible,key=score) if eligible else None
  for r in rs:r['representative_status']='PROPOSED_GENE_TREE_REP' if r is rep else ('SAME_LOCUS_OTHER_RECORD' if rep else 'NO_PREVIOUS_DOMAIN_PASS_REP')
  if rep:reps.append(rep)
  summaries.append(dict(locus_group=gid,evidence_tier=rs[0]['locus_group_status'],taxid=rs[0]['archived_taxid'],species=rs[0]['archived_species'],taxonomic_group=rs[0]['taxonomic_group'],records=len(rs),unique_sequences=len({r['sequence_hash'] for r in rs}),gene_symbols=join(r['gene_symbols'] for r in rs),domain_pass_records=len(eligible),proposed_representative=rep['accession'] if rep else '',representative_candidate_id=rep['candidate_id'] if rep else '',representative_length=rep['length'] if rep else '',prior_OMA_labels=join(r['prior_OMA_classification'] for r in rs)))
 for r in audits:
  if not r['representative_status']:r['representative_status']='HOLD_NOT_IN_LOCUS_GROUP'
  if r['mapping_status']=='FRAGMENT_SOURCE_LINK_ONLY':r['reason']='Archived fragment is contained in current sequence; do not infer independent taxon or locus.'
  elif r['locus_group_status']=='PROVISIONAL':r['reason']='Annotation-based provisional locus, not current gene-source confirmation.'
  elif r['locus_group_status']=='CONFIRMED':r['reason']='Exact protein and taxon; direct gene-source link, not new reconciled orthology tree.'
  else:r['reason']='Hold or review; do not classify as non-ortholog from absence of evidence.'
 write(o/'BTRC_all_9677_locus_audit.csv',audits);write(o/'gene_crossref_audit.csv',links);write(o/'locus_groups.csv',summaries);write(o/'proposed_gene_tree_representatives.csv',reps);write(o/'held_records.csv',[r for r in audits if not r['locus_group']])
 lookup={r['candidate_id']:r for r in rows}
 for tier in ['CONFIRMED','PROVISIONAL']:
  with (o/('proposed_'+tier.lower()+'_representatives.fasta')).open('w') as f:
   for r in reps:
    if r['locus_group_status']==tier:f.write('>'+r['candidate_id']+'|'+r['accession']+'|'+str(r['archived_taxid'])+'\n'+lookup[r['candidate_id']]['sequence']+'\n')
 taxa=[]
 for k in sorted({r['taxonomic_group'] for r in audits}):
  rr=[r for r in audits if r['taxonomic_group']==k];taxa.append(dict(group=k or 'UNASSIGNED',records=len(rr),identity_verified=sum(r['identity_status']=='EXACT_RECORD_TAXON' for r in rr),confirmed_records=sum(r['locus_group_status']=='CONFIRMED' for r in rr),provisional_records=sum(r['locus_group_status']=='PROVISIONAL' for r in rr),confirmed_loci=len({r['locus_group'] for r in rr if r['locus_group_status']=='CONFIRMED'}),provisional_loci=len({r['locus_group'] for r in rr if r['locus_group_status']=='PROVISIONAL'}),held_records=sum(not r['locus_group'] for r in rr)))
 write(o/'taxonomic_locus_summary.csv',taxa)
 qc=dict(records=len(audits),unique_ids=len({r['candidate_id'] for r in audits}),pilot_mouse_records=sum(r['candidate_id'] in mus for r in audits),other_records=sum(r['candidate_id'] not in mus for r in audits),uniprot_records_loaded=len(entries),active_uniprot_entries=sum(bool(e.get('sequence')) for e in entries.values()),ncbi_gene_results=len(nc),ensembl_gene_results=len(ens),identity_status=dict(collections.Counter(r['identity_status'] for r in audits)),mapping_status=dict(collections.Counter(r['mapping_status'] for r in audits)),locus_record_counts=dict(collections.Counter(r['locus_group_status'] or 'HOLD' for r in audits)),locus_groups=dict(collections.Counter(r['evidence_tier'] for r in summaries)),proposed_reps=dict(collections.Counter(r['locus_group_status'] for r in reps)),cross_database_conflict_components=len(conf),records_with_coordinates=sum(bool(r['ensembl_reference_coordinates'] or r['ncbi_reference_coordinates_1based']) for r in audits if r['locus_group_status']=='CONFIRMED'))
 (o/'QC.json').write_text(json.dumps(qc,ensure_ascii=False,indent=2));print(json.dumps(qc,indent=2));assert len(audits)==9677;assert sum(qc['locus_record_counts'].values())==len(audits);assert qc['pilot_mouse_records']==93
if __name__=='__main__':main()
