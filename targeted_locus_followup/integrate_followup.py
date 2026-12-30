#!/usr/bin/env python3
import csv,json,zipfile,pathlib,collections,hashlib,re,xml.etree.ElementTree as ET
O=pathlib.Path('targeted_locus_followup');C=O/'cache'
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def write(p,r):
 if not r:return
 with open(p,'w',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def load(p):return json.load(open(p))
def norm(s):return re.sub(r'[^a-z0-9]','',s.lower())
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def prop(x,k):return next((p['value'] for p in x.get('properties',[]) if p['key']==k),'')
def join(x):return ';'.join(sorted(set(x)-{''}))
def tax(r):return str(int(float(r['archived_taxid']))) if r['archived_taxid'] else ''
def coords(g):return f"{g.get('assembly_name','')}|{g.get('seq_region_name','')}:{g.get('start','')}-{g.get('end','')}|strand={g.get('strand','')}"
A=read('all_locus_mapping/BTRC_all_9677_locus_audit.csv')
R=read('all_locus_mapping/priority_followup_818_domain_PASS_records.csv')
z=zipfile.ZipFile('inputs/BTRC_unified_dataset.zip'); U={r['candidate_id']:r for r in csv.DictReader(z.read('unified_candidates.csv').decode('utf-8-sig').splitlines())};S=collections.defaultdict(list)
for x in csv.DictReader(z.read('source_evidence.csv').decode('utf-8-sig').splitlines()):
 if x['ensembl_id']:S[x['candidate_id']].append(x['ensembl_id'])
E={x['primaryAccession']:x for f in C.glob('uniprot_*.json') for x in load(f)['results']}
G={}
for f in pathlib.Path('all_locus_mapping/gene_cache').glob('ensembl*'):G.update({k:v for k,v in load(f).items() if v})
G.update({k:v for k,v in load(C/'ensembl_parent_gene_lookup.json').items() if v})
SP=collections.defaultdict(set)
for f in C.glob('ensembl*species.json'):
 for x in load(f)['species']:SP[x['name']].add(str(x['taxon_id']))
P=load(C/'ensembl_protein_lookup.json');T=load(C/'ensembl_transcript_lookup.json');PS={r['query']:r.get('seq','') for r in load(C/'ensembl_protein_sequences.json')}
def exact_gene(g,t):return bool(g and g.get('object_type')=='Gene' and SP[g.get('species','')]=={t})
def featq(r,kind):
 q=collections.defaultdict(list)
 for f in r.findall('.//GBFeature'):
  if f.findtext('GBFeature_key') in kind:
   for a in f.findall('.//GBQualifier'):q[a.findtext('GBQualifier_name')].append(a.findtext('GBQualifier_value',''))
 return q
GB={}
for p in C.glob('genpept_*.xml'):
 for r in ET.parse(p).getroot().findall('GBSeq'):
  pid=r.findtext('GBSeq_accession-version')
  if pid:
   GB[pid]={'sequence':r.findtext('GBSeq_sequence','').upper(),'source':featq(r,{'source'}),'cds':featq(r,{'CDS'}),'gene':featq(r,{'gene','Gene'})}
# Existing gene keys can be reused only when an explicit confirmed record in same taxon links to a single group.
EGROUP=collections.defaultdict(set);ORFGROUP=collections.defaultdict(set)
for r in A:
 if r['locus_group_status']!='CONFIRMED':continue
 for g in r['current_ensembl_gene_ids'].split(';'):
  if g:EGROUP[(tax(r),g)].add(r['locus_group'])
 if r['orf_or_ordered_locus_names'] and ';' not in r['orf_or_ordered_locus_names'] and r['proteome_ids'] and ';' not in r['proteome_ids']:
  ORFGROUP[(tax(r),r['proteome_ids'],r['orf_or_ordered_locus_names'])].add(r['locus_group'])
def egroup(t,g):
 x=EGROUP[(t,g)]
 return next(iter(x)) if len(x)==1 else f'CONFIRMED|{t}|Ensembl:{g}' if not x else ''
NC=load(C/'ncbi_gene_rescue.json')['result'] if (C/'ncbi_gene_rescue.json').exists() else {}
out=[];evidence=[];rx={}
for r in R:
 cid=r['candidate_id'];t=tax(r);u=U[cid];acc=r['accession'];arch_hash=r['sequence_hash'];entry=E.get(acc,{});hits=[];notes=[];gp_exact=0;gp_conflict=0;direct=[];nc_hits=[]
 # source protein -> transcript -> gene, with exact full sequence and taxon
 for p in S[cid]:
  pp=P.get(p) or {};tt=T.get(pp.get('Parent','')) or {};gg=G.get(tt.get('Parent','')) or {}
  if pp.get('object_type')=='Translation' and tt.get('object_type')=='Transcript' and sha(PS.get(p,''))==arch_hash and SP[pp.get('species','')]=={t} and SP[tt.get('species','')]=={t} and exact_gene(gg,t):
   hits.append((gg['id'],'ENSEMBL_PROTEIN_TRANSCRIPT_GENE',p,coords(gg),gg.get('display_name','')))
 # accession -> gene direct cross-reference + lookup against tax ID; requires exact accession record
 if entry and sha(entry.get('sequence',{}).get('value',''))==arch_hash and str(entry.get('organism',{}).get('taxonId',''))==t:
  for x in entry.get('uniProtKBCrossReferences',[]):
   if x['database'] in ('Ensembl','EnsemblMetazoa'):
    g=re.sub(r'\.\d+$','',prop(x,'GeneId'));gg=G.get(g)
    if exact_gene(gg,t):hits.append((g,'ENSEMBL_XREF_TAXID',acc,coords(gg),gg.get('display_name','')))
   if x['database'] not in ('EMBL','RefSeq'):continue
   pid=prop(x,'ProteinId') if x['database']=='EMBL' else x['id'];d=GB.get(pid);q=d['cds'] if d else {};sq=d['source'] if d else {}
   exact=bool(d and sha(d['sequence'])==arch_hash);tx=bool(d and 'taxon:'+t in sq['db_xref'])
   tags=sorted(set(q.get('locus_tag',[])));coded=sorted(set(q.get('coded_by',[])));genomic=prop(x,'MoleculeType')=='Genomic_DNA'
   # Parse actual genomic accession tokens, not substring matches.
   refs={re.sub(r'\.\d+$','',i) for b in coded for i in re.findall(r'([A-Za-z][A-Za-z0-9_]*\.\d+):',b)}
   dna=re.sub(r'\.\d+$','',x['id']);coordok=bool(genomic and dna in refs and len(refs)==1 and coded)
   tagok=bool(len(tags)==1 and (not r['orf_or_ordered_locus_names'] or any(norm(tags[0])==norm(k) for k in r['orf_or_ordered_locus_names'].split(';'))))
   if exact and tx:
    gp_exact+=1
    for gi in q.get('db_xref',[]):
     if not gi.startswith('GeneID:'):continue
     gid=gi.split(':')[1];geneinfo=NC.get(gid,{})
     if geneinfo and not geneinfo.get('status') and not geneinfo.get('currentid') and str(geneinfo.get('organism',{}).get('taxid'))==t:
      loc=[]
      for l in geneinfo.get('genomicinfo',[]):
       if isinstance(l.get('chrstart'),int) and isinstance(l.get('chrstop'),int):
        a,b=l['chrstart'],l['chrstop'];loc.append(f"{l.get('chraccver','')}:{min(a,b)+1}-{max(a,b)+1}|strand={'+' if a<=b else '-'}")
      nc_hits.append((gid,pid,join(loc),geneinfo.get('name','')))
     elif geneinfo and geneinfo.get('currentid'):
      notes.append('Retired GeneID '+gid+' redirected to '+str(geneinfo['currentid'])+'; no automatic locus merger.')
   if exact and tx and coordok and tagok:
    # same taxon and proteome/locus tag, plus matching coding nucleotide accession
    # key uses exact deposited locus tag and genome scaffold, conservative on cross-assembly records
    scope=r['proteome_ids'] if r['proteome_ids'] and ';' not in r['proteome_ids'] else dna
    k=f'INSDC:{scope}:{tags[0]}'
    ident=ORFGROUP[(t,r['proteome_ids'],r['orf_or_ordered_locus_names'])] if norm(r['orf_or_ordered_locus_names'])==norm(tags[0]) else set()
    # only link to a previously confirmed group on unique tag+proteome
    group=next(iter(ident)) if len(ident)==1 else f'CONFIRMED|{t}|{k}' if not ident else ''
    if group:direct.append((group,pid,tags[0],dna,join(coded),join(q.get('gene',[]))))
    else:gp_conflict+=1
   elif exact and tx and coordok and tags:gp_conflict+=1
   evidence.append(dict(candidate_id=cid,accession=acc,protein_accession=pid,linked_nucleotide=x['id'] if x['database']=='EMBL' else prop(x,'NucleotideSequenceId'),database=x['database'],record_retrieved=bool(d),exact_sequence=exact,exact_taxon=tx,genomic_nucleotide_match=coordok,locus_tag=join(tags),locus_tag_matches=tagok,coded_by=join(coded),gene=join(q.get('gene',[])),protein_geneid=join(s for s in q.get('db_xref',[]) if s.startswith('GeneID:'))))
 ensids={h[0] for h in hits};dg={h[0] for h in direct}
 status='UNRESOLVED';new='';pid='';source='';locus='';location='';gene='';note=''
 if len(ensids)>1 or len(dg)>1 or gp_conflict:
  status='REVIEW_MULTIPLE_OR_CONFLICTING_LOCI';note='Multiple or conflicting source gene/locus links; not collapsed'
 elif len(ensids)==1:
  g=next(iter(ensids));new=egroup(t,g)
  if new and dg and next(iter(dg))!=new:
   # do not conflate independent identifiers unless explicit link through this exact protein,
   # and both are single. Keep both evidence types but use Ensembl as reference.
   note='Both single-source associations recorded; grouped by Ensembl; no global merge of genomic identifiers.'
  if new:
   h=sorted(hits,key=lambda h:h[1]!='ENSEMBL_PROTEIN_TRANSCRIPT_GENE')[0];status=h[1];pid=h[2];source='Ensembl';locus=g;location=h[3];gene=h[4]
  else:status='REVIEW_MULTIPLE_OR_CONFLICTING_LOCI'
 elif len({x[0] for x in nc_hits})==1 and not dg:
  h=nc_hits[0];new=f'CONFIRMED|{t}|NCBI:{h[0]}';status='NCBI_PROTEIN_GENEID_TAXID';pid=h[1];source='NCBI GenPept + Gene';locus=h[0];location=h[2];gene=h[3]
 elif len({x[0] for x in nc_hits})>1:
  status='REVIEW_MULTIPLE_OR_CONFLICTING_LOCI';note='Multiple current NCBI GeneIDs on exact protein records.'
 elif len(dg)==1:
  new=next(iter(dg));h=direct[0];status='GENOMIC_CDS_LOCUS_SUPPORTED';pid=h[1];source='INSDC/NCBI GenPept';locus=h[2];location=join(v[4] for v in direct);gene=join(v[5] for v in direct)
 else:note='No exact genomic locus or verified source gene; preserve prior evidence tier.'
 if cid=='BTRC_02599' and status=='ENSEMBL_PROTEIN_TRANSCRIPT_GENE':note='Archived Q3ULA2 accession belongs to mouse; ferret identity recovered exclusively via Ensembl protein; do not use Q3ULA2 for ferret.'
 nr=dict(candidate_id=cid,archived_accession=acc,taxid=t,species=r['archived_species'],taxonomic_group=r['taxonomic_group'],previous_mapping_status=r['mapping_status'],previous_locus_group=r['locus_group'],new_status=status,new_gene_group=new,resolved_protein_id=pid,source=source,source_gene_or_locus=locus,source_gene_symbol=gene,source_coordinates=location,exact_genpept_links=gp_exact,ensembl_gene_hits=join(ensids),genomic_locus_group_hits=join(dg),notes=' '.join([note]+notes))
 out.append(nr);rx[cid]=nr
write(O/'BTRC_818_targeted_locus_audit.csv',out);write(O/'protein_source_evidence.csv',evidence)
# Entire audit kept, preserve prior fields and add new disposition and source IDs.
allout=[]
for r in A:
 q=rx.get(r['candidate_id'],{}); supported=bool(q.get('new_gene_group'));tier='CONFIRMED' if supported else r['locus_group_status'];group=q.get('new_gene_group') if supported else r['locus_group']
 if q.get('new_status')=='REVIEW_MULTIPLE_OR_CONFLICTING_LOCI':tier='';group=''
 rr={**r,'followup_status':q.get('new_status','NOT_TARGETED'),'updated_locus_group':group,'updated_locus_tier':tier,'followup_resolved_protein_id':q.get('resolved_protein_id',''),'followup_source_locus':q.get('source_gene_or_locus',''),'followup_source_coordinates':q.get('source_coordinates',''),'followup_identity_source':q.get('source',''),'updated_rep_status':''};allout.append(rr)
groups=collections.defaultdict(list)
for r in allout:
 if r['updated_locus_group']:groups[r['updated_locus_group']].append(r)
reps=[];gs=[]
for k,rs in sorted(groups.items()):
 eligible=[r for r in rs if r['prior_domain_status']=='PASS' and r['fragment_flag']!='Fragment']
 def score(r):
  return (r['accession'] in ('Q3ULA2','Q5SRY7') and tax(r)=='10090',r['uniprot_reviewed'].startswith('UniProtKB reviewed'),r['protein_existence'].startswith('1:'),float(r['prior_WD40_coverage'] or 0),-abs(int(r['length'])-550),r['candidate_id'])
 rep=max(eligible,key=score) if eligible else None
 for r in rs:r['updated_rep_status']='PROPOSED_REPRESENTATIVE' if r is rep else ('SAME_GROUP_OTHER_RECORD' if rep else 'NO_DOMAIN_PASS_NONFRAGMENT_REP')
 if rep:reps.append(rep)
 gs.append(dict(locus_group=k,tier=rs[0]['updated_locus_tier'],taxid=tax(rs[0]),species=rs[0]['archived_species'],records=len(rs),pass_nonfragment=len(eligible),representative_candidate_id=rep['candidate_id'] if rep else '',representative_protein_id=(rep['followup_resolved_protein_id'] or rep['accession']) if rep else ''))
for r in allout:
 if not r['updated_rep_status']:r['updated_rep_status']='HOLD'
write(O/'BTRC_9677_updated_locus_audit.csv',allout);write(O/'updated_locus_groups.csv',gs);write(O/'updated_proposed_representatives.csv',reps)
for tier in ['CONFIRMED','PROVISIONAL']:
 with open(O/f'proposed_{tier.lower()}_representatives.fasta','w') as f:
  for r in reps:
   if r['updated_locus_tier']==tier:f.write('>'+r['candidate_id']+'|'+(r['followup_resolved_protein_id'] or r['accession'])+'|'+tax(r)+'\n'+U[r['candidate_id']]['sequence']+'\n')
write(O/'remaining_domain_PASS_followup.csv',[r for r in allout if r['prior_domain_status']=='PASS' and r['updated_locus_tier']!='CONFIRMED'])
qc=dict(target_records=len(out),source_status=dict(collections.Counter(r['new_status'] for r in out)),new_supported=sum(bool(r['new_gene_group']) for r in out),protein_source_records=len(GB),uniprot_records=len(E),all_records=len(allout),updated_record_tiers=dict(collections.Counter(r['updated_locus_tier'] or 'HOLD' for r in allout)),updated_group_tiers=dict(collections.Counter(r['tier'] for r in gs)),updated_reps=dict(collections.Counter(r['updated_locus_tier'] for r in reps)),domain_PASS_tiers=dict(collections.Counter(r['updated_locus_tier'] or 'HOLD' for r in allout if r['prior_domain_status']=='PASS')),target_ensembl_rescue=sum(r['previous_mapping_status']=='NOT_IDENTITY_VERIFIED' and bool(r['new_gene_group']) for r in out))
(O/'QC.json').write_text(json.dumps(qc,indent=2));print(json.dumps(qc,indent=2));assert len(out)==818 and len(allout)==9677
