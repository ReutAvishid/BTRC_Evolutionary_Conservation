"""Exact taxid + full sequence hash + accession join; never infer across taxa."""
import collections,csv,pathlib,json
P=pathlib.Path('gene_species_reconciliation')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def write(p,rs):
 with open(p,'w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
M=read('pocket30_alignment/BTRC_model_species_membership.csv')
L=read('targeted_locus_followup/BTRC_9677_updated_locus_audit.csv')
R=read(P/'candidate_reconciliation.csv')
by=collections.defaultdict(list); locus=collections.defaultdict(list)
for r in L:by[(r['archived_taxid'],r['sequence_hash'],r['accession'])].append(r)
for r in R:locus[r['locus_group']].append(r)
res=[]
for r in M:
 hits=by[(r['taxid'],r['sequence_key'],r['representative_accession'])]
 assert hits, r
 locs={x['updated_locus_group'] for x in hits if x['updated_locus_group']}
 rep=None
 if len(locs)==1 and all(x['updated_locus_group'] in locs for x in hits):
  loc=next(iter(locs));reps=locus[loc]
  if len(reps)==1:rep=reps[0]
  status='MAPPED_TO_RECONCILED_LOCUS' if rep else 'LOCUS_WITHOUT_TREE_REP'
 elif len(locs)>1 or locs:loc=';'.join(sorted(locs));status='AMBIGUOUS_LOCUS'
 else:loc='';status='NO_VERIFIED_LOCUS'
 res.append(dict(**r,candidate_ids=';'.join(x['candidate_id'] for x in hits),match_count=len(hits),locus_group=loc,link_status=status,tree_representative=rep['candidate_id'] if rep else '',tree_protein_id=rep['protein_id'] if rep else '',tree_representative_exact_full_sequence=rep['full_sequence_sha256']==r['sequence_key'] if rep else '',branch=rep['branch'] if rep else '',reconciliation_status=rep['reconciliation_status'] if rep else '',stable_preferred_trees=rep['stable_preferred_trees'] if rep else '',note='Locus-level status only; other isoform' if rep and rep['full_sequence_sha256']!=r['sequence_key'] else ''))
write(P/'structure_897_membership_reconciliation.csv',res)
g=collections.defaultdict(list)
for r in res:g[r['sequence_key']].append(r)
output=[]
for seq,rows in g.items():
 linked=[r for r in rows if r['link_status']=='MAPPED_TO_RECONCILED_LOCUS']
 statuses=sorted({r['reconciliation_status'] for r in linked});branches=sorted({r['branch'] for r in linked})
 output.append(dict(sequence_key=seq,model_accession=rows[0]['model_accession'],memberships=len(rows),linked_memberships=len(linked),unlinked_memberships=len(rows)-len(linked),linked_exact_representative_sequence=sum(r['tree_representative_exact_full_sequence']==True for r in linked),linked_branches=';'.join(branches),reconciliation_statuses=';'.join(statuses),model_level_status='NO_LOCUS_LINK' if not linked else 'MIXED_BRANCHES' if len(branches)>1 else 'PARTIAL_MEMBERSHIP_LINK' if len(linked)<len(rows) else 'ALL_MEMBERSHIPS_LINKED',pocket_sequence=rows[0]['pocket_sequence']))
write(P/'structure_455_link_summary.csv',output)
q={'member_count':len(res),'model_count':len(output),'membership_links':dict(collections.Counter(x['link_status'] for x in res)),'mapped_statuses':dict(collections.Counter(x['reconciliation_status'] for x in res if x['reconciliation_status'])),'model_link_states':dict(collections.Counter(x['model_level_status'] for x in output)),'models_any_link':sum(x['linked_memberships']>0 for x in output),'mapped_exact_rep_sequence':sum(x['tree_representative_exact_full_sequence']==True for x in res),'linked_different_isoform':sum(x['tree_representative_exact_full_sequence']==False for x in res),'models_all_same_branch_and_all_linked':sum(x['model_level_status']=='ALL_MEMBERSHIPS_LINKED' for x in output)}
(P/'structure_link_QC.json').write_text(json.dumps(q,indent=2));print(json.dumps(q,indent=2))
# Audit why structural memberships did not receive a tree representative.
bycid={r['candidate_id']:r for r in L}
unlinked=[]
for x in res:
 if x['link_status']=='MAPPED_TO_RECONCILED_LOCUS':continue
 r=bycid[x['candidate_ids'].split(';')[0]]
 reason='NO_VERIFIED_LOCUS' if x['link_status']=='NO_VERIFIED_LOCUS' else 'FRAGMENT_WITH_DOMAIN_PASS' if r['fragment_flag']=='Fragment' and r['prior_domain_status']=='PASS' else 'FRAGMENT_OTHER_DOMAIN_STATUS' if r['fragment_flag']=='Fragment' else 'DOMAIN_NOT_PASS_OR_OTHER'
 unlinked.append(dict(**x,fragment_flag=r['fragment_flag'],prior_domain_status=r['prior_domain_status'],prior_WD40_hits=r['prior_WD40_hits'],prior_WD40_coverage=r['prior_WD40_coverage'],updated_rep_status=r['updated_rep_status'],unlinked_reason=reason))
write(P/'structure_unlinked_memberships_review.csv',unlinked)
(P/'unlinked_reason_summary.json').write_text(json.dumps(collections.Counter(x['unlinked_reason'] for x in unlinked),indent=2))
