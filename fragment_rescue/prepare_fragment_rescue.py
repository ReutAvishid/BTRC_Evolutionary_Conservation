#!/usr/bin/env python3
import csv,zipfile,pathlib,collections,hashlib,json
P=pathlib.Path('fragment_rescue');A=pathlib.Path('gene_tree_v2')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def zread(z,n):return list(csv.DictReader(z.read('BTRC_orthology/'+n).decode('utf-8-sig').splitlines()))
def fa(s):return {x.split('\n',1)[0].split()[0]:''.join(x.splitlines()[1:]) for x in s.split('>')[1:]}
def writecsv(p,rs):
 with open(p,'w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def writefa(p,d):p.write_text(''.join(f'>{k}\n{v}\n' for k,v in d.items()))
R=read('gene_species_reconciliation/structure_unlinked_memberships_review.csv');L={r['candidate_id']:r for r in read('targeted_locus_followup/BTRC_9677_updated_locus_audit.csv')}
Z=zipfile.ZipFile('inputs/BTRC_orthology_results.zip')
D={r['candidate_id']:r for r in zread(Z,'orthology_candidates.csv')};reg={r['scan_id']:r for r in zread(Z,'region_audit.csv')}
raw=fa(Z.read('BTRC_orthology/WD40_input.fasta').decode());aln=fa(Z.read('BTRC_orthology/alignment_with_outgroup.fasta').decode());trim=fa(Z.read('BTRC_orthology/alignment_trimmed.fasta').decode())
base=fa((A/'WD40_gene_tree_alignment.fasta').read_text());bseq={s:k for k,s in base.items()};assert len(bseq)==len(base)
d=dict(base);allrows=[];new=0
for r in R:
 ids=r['candidate_ids'].split(';'); seqs=set();rs=[]
 for cid in ids:
  a=D[cid];l=L[cid];s=a['scan_id'];full=a['sequence'];g=reg[s];region=full[int(g['start'])-1:int(g['end'])]
  assert hashlib.sha256(full.encode()).hexdigest()==a['sequence_hash']==r['sequence_key']==l['sequence_hash']
  assert a['taxid']==r['taxid'] and a['accession']==r['representative_accession']
  assert region==raw[s]==aln[s].replace('-','');seqs.add(trim[s]);rs.append(a)
 assert len(seqs)==1
 seq=seqs.pop();assert len(seq)==len(base['HUMAN_BTRC'])
 a=rs[0];occ=sum(x not in '-?X' for x in seq)/len(seq)
 issues=[]
 if any(x['domain_status']!='PASS' for x in rs):issues.append('DOMAIN_REVIEW')
 if any(int(x['WD40_hits'])!=7 for x in rs):issues.append('WD40_HITS_NOT_7')
 if any(float(x['WD40_reference_span_coverage'])<.90 for x in rs):issues.append('WD40_SPAN_LT90')
 if any(x['domain_order_ok']!='True' or int(x['F_box_hits'])<1 for x in rs):issues.append('FBOX_ORDER_REVIEW')
 if occ<.8:issues.append('ALIGNMENT_OCCUPANCY_LT80')
 if seq in bseq:tip=bseq[seq];existing=True
 else:
  existing=False
  if seq not in d.values():new+=1;tip=f'FR{new:04}';d[tip]=seq
  else:tip=next(k for k,v in d.items() if v==seq)
 allrows.append(dict(**r,scan_id=a['scan_id'],tip=tip,existing_WD40_tip=existing,WD40_start=reg[a['scan_id']]['start'],WD40_end=reg[a['scan_id']]['end'],WD40_occupancy=round(occ,6),F_box_hits=a['F_box_hits'],domain_order_ok=a['domain_order_ok'],strict_domain_QC=not bool(issues),domain_QC_flags=';'.join(issues)))
writecsv(P/'fragment_domain_audit.csv',allrows)
strict={r['tip'] for r in allrows if r['strict_domain_QC']}
strictd={k:v for k,v in d.items() if k in base or k in strict}
# sensitivity variant retains high occupancy columns selected on strict dataset.
cols=[i for i in range(len(base['HUMAN_BTRC'])) if sum(v[i] not in '-?X' for v in strictd.values())/len(strictd)>=.95]
writefa(P/'augmented_all.fasta',d);writefa(P/'augmented_strict.fasta',strictd);writefa(P/'augmented_strict_trim95.fasta',{k:''.join(v[i] for i in cols) for k,v in strictd.items()})
q=dict(input_memberships=len(R),unique_models=len({r['sequence_key'] for r in R}),exact_hash_region_matches=len(R),strict_pass_memberships=sum(r['strict_domain_QC'] for r in allrows),strict_pass_models=len({r['sequence_key'] for r in allrows if r['strict_domain_QC']}),existing_tip_memberships=sum(r['existing_WD40_tip'] for r in allrows),new_tips=new,augmented_tips=len(d),strict_tips=len(strictd),trim95_columns=len(cols),flags=dict(collections.Counter(f for r in allrows for f in r['domain_QC_flags'].split(';') if f)))
(P/'prepare_QC.json').write_text(json.dumps(q,indent=2));print(json.dumps(q,indent=2))
