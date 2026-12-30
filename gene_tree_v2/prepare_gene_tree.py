#!/usr/bin/env python3
import csv,json,zipfile,pathlib,collections,hashlib
P=pathlib.Path('gene_tree_v2')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def zread(z,n):return list(csv.DictReader(z.read('BTRC_orthology/'+n).decode('utf-8-sig').splitlines()))
def fa(s):return {x.split('\n',1)[0].split()[0]:''.join(x.splitlines()[1:]) for x in s.split('>')[1:]}
def write_csv(n,rows):
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def write_fa(n,rows):
 with (P/n).open('w') as f:
  for k,s in rows.items():f.write('>'+k+'\n'+s+'\n')
R=read('targeted_locus_followup/updated_proposed_representatives.csv')
Z=zipfile.ZipFile('inputs/BTRC_orthology_results.zip')
D={r['candidate_id']:r for r in zread(Z,'orthology_candidates.csv')}
regions={r['scan_id']:r for r in zread(Z,'region_audit.csv')}
raw=fa(Z.read('BTRC_orthology/WD40_input.fasta').decode());aln=fa(Z.read('BTRC_orthology/alignment_with_outgroup.fasta').decode());trim=fa(Z.read('BTRC_orthology/alignment_trimmed.fasta').decode())
# Exact archived full sequence hash + exact region check. No new alignment.
seqs=collections.defaultdict(list);members=[]
for r in R:
 a=D[r['candidate_id']];s=a['scan_id'];full=a['sequence'];reg=regions[s];regseq=full[int(reg['start'])-1:int(reg['end'])]
 assert hashlib.sha256(full.encode()).hexdigest()==r['sequence_hash']==a['sequence_hash']
 assert regseq==raw[s]==aln[s].replace('-','')
 assert s in trim and len(trim[s])==len(trim['OUT_FBXW7'])
 rr=dict(candidate_id=r['candidate_id'],protein_id=r['followup_resolved_protein_id'] or r['accession'],archived_accession=r['accession'],taxid=r['archived_taxid'],species=r['archived_species'],taxonomic_group=r['taxonomic_group'],gene_symbol=r['gene_symbols'],locus_group=r['updated_locus_group'],scan_id=s,full_sequence_sha256=r['sequence_hash'],WD40_start=reg['start'],WD40_end=reg['end'],WD40_alignment_occupancy=round(sum(x not in '-?X' for x in trim[s])/len(trim[s]),6),prior_tree_branch=r['prior_tree_branch'],prior_external=r['prior_OMA_classification'])
 seqs[trim[s]].append(rr)
anchors={'BTRC_00002':'HUMAN_BTRC','BTRC_00004':'HUMAN_FBXW11','BTRC_00001':'MOUSE_BTRC','BTRC_00005':'MOUSE_FBXW11'}
tree={};tiprows=[]
for i,(s,rs) in enumerate(seqs.items(),1):
 names=[anchors[x['candidate_id']] for x in rs if x['candidate_id'] in anchors]
 assert len(names)<=1, names
 key=names[0] if names else f'WD{i:04d}'
 tree[key]=s
 taxa={r['taxid'] for r in rs}; groups={r['taxonomic_group'] for r in rs}
 tiprows.append(dict(tip=key,members=len(rs),distinct_taxa=len(taxa),taxa=';'.join(sorted(taxa)),groups=';'.join(sorted(groups)),unique_full_sequences=len({r['full_sequence_sha256'] for r in rs}),candidate_ids=';'.join(x['candidate_id'] for x in rs),occupancy=rs[0]['WD40_alignment_occupancy']))
 for r in rs:members.append(dict(tip=key,**r,identical_WD40_members=len(rs),identical_WD40_taxa=len(taxa),low_occupancy=r['WD40_alignment_occupancy']<0.8))
assert set(anchors.values())<=set(tree)
tree['OUT_FBXW7']=trim['OUT_FBXW7'];write_fa('WD40_gene_tree_alignment.fasta',tree);write_csv('gene_tree_tip_membership.csv',members);write_csv('alignment_tip_summary.csv',tiprows)
qc=dict(input_representatives=len(R),exact_full_hash_and_region_matches=len(members),species_taxa=len({r['taxid'] for r in members}),full_sequence_unique=len({r['full_sequence_sha256'] for r in members}),distinct_aligned_WD40=len(seqs),outgroup_count=1,total_tree_tips=len(tree),alignment_columns=len(next(iter(tree.values()))),low_occupancy_records=sum(r['low_occupancy'] for r in members),identical_alignment_multi_taxon_groups=sum(r['distinct_taxa']>1 for r in tiprows),max_identical_group=max(r['members'] for r in tiprows),anchors=anchors)
(P/'alignment_QC.json').write_text(json.dumps(qc,indent=2));print(json.dumps(qc,indent=2))
