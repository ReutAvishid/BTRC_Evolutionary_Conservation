#!/usr/bin/env python3
import csv,collections,json,statistics,pathlib,sys,re
from Bio import Phylo
P=pathlib.Path('fragment_rescue');A=pathlib.Path('gene_tree_v2')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
M=read(P/'fragment_domain_audit.csv');base=read(A/'gene_tree_tip_membership.csv');prior=read('gene_species_reconciliation/candidate_reconciliation.csv')
priorid={r['candidate_id']:r for r in prior}
H='HUMAN_BTRC';F='HUMAN_FBXW11';O='OUT_FBXW7'
def key(s,u):
 a=frozenset(s);b=frozenset(u-s);return min((a,b),key=lambda x:(len(x),tuple(sorted(x))))
def analyze(p,label):
 t=Phylo.read(p,'newick');u={x.name for x in t.get_terminals()}
 edge={}
 for c in t.get_nonterminals():
  if c is t.root:continue
  raw=c.name or c.confidence
  if raw is not None:edge[key({x.name for x in c.get_terminals()},u)]=raw
 a={n.name:n for n in t.get_terminals()};t.root_with_outgroup(a[O])
 mr=t.common_ancestor(a[H],a[F]);sets={}
 for c in mr.clades:
  s={x.name for x in c.get_terminals()}
  if H in s:sets['BTRC_SIDE']=s
  if F in s:sets['FBXW11_SIDE']=s
 assert len(sets)==2
 by={x:next((k for k,s in sets.items() if x in s),'OUTSIDE') for x in u-{O}}
 sets['ANCHOR_MRCA']=set.union(*sets.values())
 out=[]
 for branch,s in sets.items():
  raw=edge.get(key(s,u))
  rr=[r for r in M if r['tip'] in s];br=[r for r in base if r['tip'] in s]
  out.append(dict(method=label,branch=branch,branch_tips=len(s),core_memberships=len(br),fragment_memberships=len(rr),fragment_models=len({r['sequence_key'] for r in rr}),local_support=raw if label!='strict_SH' else '',SH_aLRT=float(str(raw).split('/')[-1]) if label=='strict_SH' and raw is not None else ''))
 return by,out
files={'base_FastTree':A/'WD40_exploratory_FastTree.nwk','augmented_all':P/'augmented_all.nwk','augmented_strict':P/'augmented_strict.nwk','augmented_strict_trim95':P/'augmented_strict_trim95.nwk'}
if (P/'strict_SH.iqtree').exists():files['strict_SH']=P/'strict_SH.treefile'
sides={};branches=[]
for label,path in files.items():
 s,o=analyze(path,label);sides[label]=s;branches+=o
write(P/'branch_support.csv',branches)
aug=[k for k in sides if k!='base_FastTree']
# Core movement: 654 membership records independent of identical-tip counts
cr=[]
for r in base:
 b=sides['base_FastTree'][r['tip']]
 d={k:sides[k].get(r['tip'],'NOT_IN_TREE') for k in aug}
 cr.append(dict(candidate_id=r['candidate_id'],tip=r['tip'],taxid=r['taxid'],species=r['species'],base_FastTree=b,**d,prior_reconciliation_status=priorid[r['candidate_id']]['reconciliation_status'],unchanged=all(x==b for x in d.values())))
write(P/'core_654_stability_audit.csv',cr)
failed=set(re.findall(r'^\s*\d+\s+(\S+)\s+[\d.]+%\s+failed', (P/'strict_SH_stdout.log').read_text(),re.M)) if (P/'strict_SH_stdout.log').exists() else set()
rout=[]
for r in M:
 d={k:sides[k].get(r['tip'],'NOT_IN_TREE') for k in aug}
 stable=len(set(d.values()))==1 and 'NOT_IN_TREE' not in d.values()
 strict=r['strict_domain_QC']=='True';verified=r['locus_group'].startswith('CONFIRMED|')
 # branch placement of a WD40 sequence, not proof of orthology
 if not strict:tier='REVIEW_DOMAIN_QC'
 elif not stable:tier='REVIEW_TOPOLOGY'
 elif r['tip'] in failed:tier='REVIEW_COMPOSITION_QC'
 elif not verified:tier='STABLE_SEQUENCE_BRANCH_NO_CONFIRMED_LOCUS'
 else:tier='STABLE_SEQUENCE_BRANCH_CONFIRMED_LOCUS'
 rout.append(dict(**{('prior_linked_branch' if k=='branch' else k):v for k,v in r.items()},**d,stable_augmented_branch=stable,branch=next(iter(d.values())) if stable else 'UNRESOLVED',confirmed_locus=verified,composition_test_failed=r['tip'] in failed,rescue_tier=tier))
write(P/'fragment_497_membership_placement.csv',rout)
# model-level exact structure keys, separate structural mapping QC from branch placement
models={r['sequence_key']:r for r in read('pocket30_alignment/BTRC_30_residue_alignment_455.csv') if r['sequence_key']}
tm={r['sequence_key']:r for r in read('tmresults/TM_align_integrated_models.csv')}
g=collections.defaultdict(list)
for r in rout:g[r['sequence_key']].append(r)
mo=[]
for k,rr in g.items():
 m=models[k];t=tm[k];bs={r['branch'] for r in rr};strict=all(r['strict_domain_QC']=='True' for r in rr);stable=len(bs)==1 and 'UNRESOLVED' not in bs and all(r['stable_augmented_branch'] for r in rr);vc=sum(r['confirmed_locus'] for r in rr)
 # conservative 30-position mapping sensitivity threshold; no sequence identity used for eligibility
 mapping=int(m['mapping_agree_of_30'])==30 and int(m['gaps'])==0 and int(m['unknown'])==0
 if not strict:status='REVIEW_DOMAIN_QC'
 elif not stable:status='REVIEW_TOPOLOGY'
 elif any(r['composition_test_failed'] for r in rr):status='REVIEW_COMPOSITION_QC'
 elif not mapping:status='REVIEW_POCKET_MAPPING'
 elif vc==len(rr):status='SENSITIVITY_BRANCH_ALL_LOCI_CONFIRMED'
 else:status='SENSITIVITY_BRANCH_LOCUS_PARTIAL_OR_UNKNOWN'
 mo.append(dict(sequence_key=k,model_accession=rr[0]['model_accession'],old_group=m['group'],membership_count=len(rr),confirmed_locus_memberships=vc,strict_domain_QC_all=strict,stable_branch_all=stable,branch=next(iter(bs)) if stable else 'UNRESOLVED',existing_tip_all=all(r['existing_WD40_tip']=='True' for r in rr),mapping_agree_of_30=m['mapping_agree_of_30'],mapping_30_QC=mapping,composition_test_failed=any(r['composition_test_failed'] for r in rr),previous_mapping_QC=m['previous_mapping_QC'],pocket_sequence=m['pocket_sequence'],identity_pct_all30=m['identity_pct_all30'],TM_reference=t['TM_reference'],domain_RMSD_A=t['domain_RMSD_A'],pocket23_RMSD_70_A=t['new_domainfit_pocket_RMSD_70_A'],classification=status))
write(P/'fragment_153_model_summary.csv',mo)
q={'core_unchanged_all':sum(r['unchanged'] for r in cr),'core_reassigned_or_conflict':sum(not r['unchanged'] for r in cr),'core_branch_by_method':{k:dict(collections.Counter(sides[k][r['tip']] for r in base)) for k in sides},'memberships':len(rout),'memberships_by_tier':dict(collections.Counter(r['rescue_tier'] for r in rout)),'models':len(mo),'model_status':dict(collections.Counter(r['classification'] for r in mo)),'strict_models':sum(r['strict_domain_QC_all'] for r in mo),'strict_stable_models':sum(r['strict_domain_QC_all'] and r['stable_branch_all'] for r in mo),'strict_stable_model_branches':dict(collections.Counter(r['branch'] for r in mo if r['strict_domain_QC_all'] and r['stable_branch_all'])),'strict_stable_all_loci_confirmed':sum(r['strict_domain_QC_all'] and r['stable_branch_all'] and r['confirmed_locus_memberships']==r['membership_count'] for r in mo),'eligible_sensitivity_models':sum(r['classification'].startswith('SENSITIVITY') for r in mo),'sensitivity_model_branches':dict(collections.Counter(r['branch'] for r in mo if r['classification'].startswith('SENSITIVITY'))),'mapping_full_30':sum(r['mapping_30_QC'] for r in mo),'all_models_stable':sum(r['stable_branch_all'] for r in mo),'methods':list(sides),'branch_support':branches}
(P/'rescue_QC.json').write_text(json.dumps(q,indent=2))
print(json.dumps(q,indent=2))
