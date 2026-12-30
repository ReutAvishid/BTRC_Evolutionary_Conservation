#!/usr/bin/env python3
import csv,collections,pathlib,json
P=pathlib.Path('fragment_rescue')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
old={r['sequence_key']:r for r in read('gene_species_reconciliation/structure_455_link_summary.csv')}
new={r['sequence_key']:r for r in read(P/'fragment_153_model_summary.csv')}
pock={r['sequence_key']:r for r in read('pocket30_alignment/BTRC_30_residue_alignment_455.csv') if r['sequence_key']}
assert len(old)==len(pock)==455
rows=[]
for k,m in old.items():
 p=pock[k];r=new.get(k)
 if r:
  cohort='NEW_BRANCH_SENSITIVITY' if r['classification'].startswith('SENSITIVITY') else 'REVIEW_UNLINKED'
  branch=r['branch'];tier=r['classification']
 else:
  cohort='PREVIOUS_LOCUS_LINKED';branch=m['linked_branches'];tier=m['reconciliation_statuses']
 rows.append(dict(sequence_key=k,model_accession=m['model_accession'],original_study_group=p['group'],coverage_cohort=cohort,branch=branch,evidence_tier=tier,prior_locus_linked_memberships=m['linked_memberships'],membership_count=m['memberships'],new_confirmed_locus_memberships=r['confirmed_locus_memberships'] if r else '',new_strict_domain_QC=r['strict_domain_QC_all'] if r else '',new_stable_branch=r['stable_branch_all'] if r else '',mapping_agree_of_30=p['mapping_agree_of_30'],pocket_sequence=p['pocket_sequence'],identity_pct_all30=p['identity_pct_all30'],previous_mapping_QC=p['previous_mapping_QC']))
with (P/'BTRC_455_model_coverage_audit.csv').open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary=collections.Counter(r['coverage_cohort'] for r in rows)
(P/'structure_coverage_QC.json').write_text(json.dumps(summary,indent=2));print(summary)
