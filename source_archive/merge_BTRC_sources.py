from pathlib import Path
import pandas as pd, zipfile, hashlib, io, re
from Bio import SeqIO
from collections import Counter
base=Path(__file__).resolve().parent
out=base/'BTRC_unified';out.mkdir(exist_ok=True)
def read(z,n): return pd.read_csv(z.open(n),keep_default_na=False)
def clean(s): return re.sub(r'\s+','',str(s)).upper()
rows=[]
def add(source,record,seq,acc='',taxid='',species='',group='',status='',kind='protein_record',**extra):
 seq=clean(seq); taxid=str(taxid).removesuffix('.0'); acc=str(acc)
 rows.append(dict(source=source,record_id=record,accession=acc,taxid=taxid,species=species,group=group,screen_status=status,sequence_kind=kind,sequence=seq,sequence_hash=hashlib.sha256(seq.encode()).hexdigest(),**extra))
with zipfile.ZipFile(base/'BTRC_sequence_screen_results.zip') as z:
 for r in read(z,'candidate_screen.csv').to_dict('records'):
  add('UniProt',r['accession'],r['sequence'],r['accession'],r['taxid'],r['species'],r['group'],r['screen_status'],identity_pct=100*r['Q9Y297_identity'],query_coverage=r['Q9Y297_reference_coverage'],target_coverage=r['Q9Y297_candidate_coverage'],protein=r['protein'],paralog_preference=r['score_preference'])
with zipfile.ZipFile(base/'BTRC_ortholog_dataset.zip') as z, zipfile.ZipFile(base/'BTRC_taxonomy_V2_results.zip') as t:
 d=read(z,'BTRC_uniprot_mapping.csv').merge(read(t,'taxonomy_audit.csv'),on=['species','ensembl_protein_id'],how='left',validate='one_to_one').fillna('')
 for r in d.to_dict('records'):
  add('Ensembl',r['ensembl_protein_id'],r['sequence'],r['uniprot_candidates'] if r['mapping_status']=='Unique' else '',r['taxid'],r['scientific_name'] or r['species'],r['matched_rule'],r['decision'],identity_pct=r['sequence_identity'],ensembl_id=r['ensembl_protein_id'],mapping_status=r['mapping_status'],orthology_evidence=r['orthology_type'])
with zipfile.ZipFile(base/'BTRC_sequence_search_prepared.zip') as z:
 for r in read(z,'consurf_fragments.csv').to_dict('records'):
  add('ConSurf',r['record_id'],r['sequence'],r['source_id'],species=r['taxon_label'],status='REVIEW_FRAGMENT',kind='aligned_fragment',original_header=r['original_header'])
for fn in ['BTRC_mmseqs_all_groups_results.zip','BTRC_mmseqs_V2_results_FINAL.zip']:
 with zipfile.ZipFile(base/fn) as z:
  for n in z.namelist():
   if not n.endswith('/candidates.csv'):continue
   folder=n.rsplit('/',1)[0]; group=folder.split('_')[-1]
   seqs={r.id.split('|')[0]:str(r.seq) for r in SeqIO.parse(io.StringIO(z.read(folder+'/candidates.fasta').decode()),'fasta')}
   for r in read(z,n).to_dict('records'):
    add('MMseqs2',folder+'/'+r['target'],seqs[r['target']],r['accession'],r['taxid'],r['organism'],group,r['screen_status'],identity_pct=r['pident'],query_coverage=r['qcov'],target_coverage=r['tcov'],protein=r['description'],run=fn,bits=r['bits'],evalue=r['evalue'])
d=pd.DataFrame(rows).fillna(''); assert d.sequence.str.len().min()>0
# Conservative merge: same accession + taxid + exact sequence. Missing IDs remain separate; fragments separate.
d['merge_key']=[f'{a}|{t}|{h}' if a and t and k=='protein_record' else f'{s}|{r}|{h}' for a,t,h,k,s,r in zip(d.accession,d.taxid,d.sequence_hash,d.sequence_kind,d.source,d.record_id)]
# Ensembl mapping is not independently verified; only merge when all three keys match.
master=[]
for i,(key,g) in enumerate(d.groupby('merge_key',sort=False),1):
 r=g.iloc[0]; mid=f'BTRC_{i:05d}';d.loc[g.index,'candidate_id']=mid
 def join(c):return ';'.join(sorted(set(str(x) for x in g[c] if str(x))))
 priority='PRIORITY' if any(g.screen_status.isin(['PASS','PASS_PRELIMINARY'])) or 'Ensembl' in set(g.source) else 'REVIEW'
 master.append(dict(candidate_id=mid,accession=r.accession,taxid=r.taxid,species=join('species'),group=join('group'),sources=join('source'),source_records=len(g),screen_status=join('screen_status'),priority=priority,sequence_kind=r.sequence_kind,length=len(r.sequence),sequence_hash=r.sequence_hash,sequence=r.sequence,orthology_status='UNVERIFIED_INTEGRATED',orthology_evidence=join('orthology_evidence'),ensembl_ids=join('ensembl_id'),F_box='NOT_TESTED',WD40='NOT_TESTED',structure_availability='NOT_TESTED'))
m=pd.DataFrame(master); m['accession_conflict']=m.accession.ne('') & m.accession.map(m[m.sequence_kind=='protein_record'].groupby('accession').sequence_hash.nunique()).fillna(0).gt(1)
# link fragments by accession only, no assertion of sequence or taxonomic equivalence
links=d[d.source=='ConSurf'][['candidate_id','accession','record_id']].merge(m[(m.sequence_kind=='protein_record') & m.accession.ne('')][['candidate_id','accession','sequence']],on='accession',suffixes=('_fragment','_protein'))
frag=d[d.source=='ConSurf'].set_index('record_id').sequence
links['exact_substring']=[frag[r] in s for r,s in zip(links.record_id,links.sequence)];links=links.drop(columns='sequence')
d.to_csv(out/'source_evidence.csv',index=False);m.to_csv(out/'unified_candidates.csv',index=False);links.to_csv(out/'consurf_accession_links.csv',index=False)
p=m[m.priority=='PRIORITY'];p.to_csv(out/'priority_candidates.csv',index=False)
for name,table in [('all_unique_sequences',m),('priority_unique_sequences',p)]:
 with open(out/(name+'.fasta'),'w') as f:
  for h,g in table.groupby('sequence_hash',sort=False):f.write('>'+g.iloc[0].candidate_id+'\n'+g.iloc[0].sequence+'\n')
summary=d.groupby('source').agg(input_records=('record_id','size'),unique_sequences=('sequence_hash','nunique'),merged_candidates=('candidate_id','nunique')).reset_index();summary.to_csv(out/'source_summary.csv',index=False)
print(summary.to_string(index=False));print('rows',len(d),'master',len(m),'unique seq',m.sequence_hash.nunique(),'priority',len(p),'priority seq',p.sequence_hash.nunique(),'priority taxids',p[p.taxid!=''].taxid.nunique(),'links',len(links),'exact',links.exact_substring.sum(),'conflicts',m.accession_conflict.sum());print(p.groupby('group').size().to_string())
(out/'README.txt').write_text('Conservative integration: accession + taxid + exact sequence; missing identifiers and ConSurf fragments remain separate. All MMseqs hits retained including original Rotifera and V2. Ensembl one-to-one set only. Priority = preliminary PASS or Ensembl evidence; not verified orthology. Source-specific scores remain in source_evidence.csv and are not directly comparable. FASTA deduplicated by exact sequence; use sequence_hash to map back to all taxa. ConSurf links are accession-only with exact substring check. No new API calls, domain tests or anatomical validation. Nemertea search incomplete.\n')
with zipfile.ZipFile(base/'BTRC_unified_dataset.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in out.iterdir():z.write(f,f.name)
 z.write(__file__,Path(__file__).name)
