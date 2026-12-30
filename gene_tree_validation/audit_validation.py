from pathlib import Path
import csv,json,collections,sys
from Bio import Phylo
P=Path('gene_tree_validation'); A=Path('gene_tree_v2')
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
M=read(A/'gene_tree_tip_membership.csv')
by=collections.defaultdict(list)
for r in M:by[r['tip']].append(r)
B='HUMAN_BTRC';F='HUMAN_FBXW11';O='OUT_FBXW7'
def gettree(p):
 t=Phylo.read(p,'newick');return t,{x.name for x in t.get_terminals()}
def edge_key(s,u):
 s=frozenset(s);v=frozenset(u-s)
 return min((s,v),key=lambda x:(len(x),tuple(sorted(x))))
def edge_map(t,u):
 d={}
 for c in t.find_clades():
  if c is t.root:continue
  s={x.name for x in c.get_terminals()}
  if not s or s==u:continue
  k=edge_key(s,u)
  # Unrooted branches may be represented twice at an arbitrary root; only one support available.
  label=c.name if not c.is_terminal() and c.name else c.confidence
  if k not in d or (d[k] is None and label is not None):d[k]=label
 return d
def rooted(p):
 t,u=gettree(p);edges=edge_map(t,u)
 a={x.name:x for x in t.get_terminals()};t.root_with_outgroup(a[O])
 anc=t.common_ancestor(a[B],a[F]); sides={}
 for n,clade in [('BTRC_SIDE',next(c for c in anc.clades if B in [x.name for x in c.get_terminals()])),('FBXW11_SIDE',next(c for c in anc.clades if F in [x.name for x in c.get_terminals()])),('ANCHOR_MRCA',anc)]:
  tips={x.name for x in clade.get_terminals()};sides[n]=(tips,edges.get(edge_key(tips,u)))
 b,f=[sides[k][0] for k in ('BTRC_SIDE','FBXW11_SIDE')]
 states={x:'BTRC_SIDE' if x in b else 'FBXW11_SIDE' if x in f else 'OUTSIDE_HUMAN_ANCHOR_SPLIT' for x in u-{O}}
 return t,u,states,sides
files={'FastTree':A/'WD40_exploratory_FastTree.nwk','IQ_initial':A/'WD40_IQTREE_intermediate_snapshot.nwk','IQ_fixed_SH':P/'fixed_fasttree.treefile','QC_filtered':P/'QC_filtered.nwk','trim95':P/'high_occupancy_columns.nwk'}
if (P/'snapshot_SH.iqtree').exists():files['IQ_snapshot_SH']=P/'snapshot_SH.treefile'
if (P/'ML_search.iqtree').exists() and (P/'ML_search.contree').exists():files['IQ_ML_final']=P/'ML_search.treefile'
rooted_results={k:rooted(p) for k,p in files.items()}
base=rooted_results['FastTree']
# Read candidate count per side and unrooted edge supports.
sumrows=[]; branchrows=[]
for k,(t,u,states,sides) in rooted_results.items():
 counts=collections.Counter(states[r['tip']] for r in M if r['tip'] in states)
 sumrows.append(dict(method=k,tree_tips=len(u),records=sum(counts.values()),BTRC_side=counts['BTRC_SIDE'],FBXW11_side=counts['FBXW11_SIDE'],outside=counts['OUTSIDE_HUMAN_ANCHOR_SPLIT'],excluded=len(M)-sum(counts.values())))
 for label,(s,raw) in sides.items():
  sr=[r for r in M if r['tip'] in s]
  local=sh=uf=''
  if k in ('FastTree','QC_filtered','trim95'):local=raw
  if k in ('IQ_fixed_SH','IQ_snapshot_SH') and raw is not None:sh=float(str(raw).split('/')[-1])
  if k=='IQ_ML_final' and isinstance(raw,str):
   try:sh,uf=map(float,raw.split('/')[-2:])
   except:pass
  branchrows.append(dict(method=k,branch=label,tips=len(s),records=len(sr),taxa=len({r['taxid'] for r in sr}),raw_label=raw,FastTree_local_support=local,SH_aLRT=sh,UFBoot=uf))
# Compare unrooted splits after removing outgroup. Exact edge on reduced common tips.
nt,nu=gettree(P/'no_outgroup.nwk')
ne=edge_map(nt,nu)
noout=[]
for label,(s,raw) in base[3].items():
 s=s&nu; key=edge_key(s,nu)
 matches=[(len(key&e),len(key|e),e) for e in ne if len(e)>1]
 # best symmetric difference considers either orientation, for diagnostics
 best=min((min(len(s^set(e)),len(s^(nu-set(e)))),tuple(sorted(e)),e) for e in ne)
 noout.append(dict(branch=label,base_tips=len(s),exact_split_present=key in ne,local_support=ne.get(key,''),minimum_tip_changes_to_any_split=best[0]))
# high occupancy can collapse formerly distinct tips. Flag ambiguous newly identical sequences.
trim={}
for frag in (P/'high_occupancy_columns.fasta').read_text().split('>')[1:]:
 lines=frag.splitlines();trim[lines[0]]=''.join(lines[1:])
freq=collections.Counter(trim.values())
qc=json.load((P/'sensitivity_input_QC.json').open());failed=set(qc['failed_composition_tips']);low=set(qc['low_occupancy_tips'])
out=[]
for r in M:
 tip=r['tip']; states={k:res[2].get(tip,'EXCLUDED') for k,res in rooted_results.items()}
 b=states['FastTree']; compare=[states[k] for k in ('IQ_initial','QC_filtered','trim95')]+[states[k] for k in ('IQ_snapshot_SH','IQ_ML_final') if k in states]
 stable=all(v==b for v in compare)
 flags=[]
 if tip in failed:flags.append('COMPOSITION_TEST')
 if tip in low:flags.append('LOW_OCCUPANCY')
 if freq[trim[tip]]>1:flags.append('IDENTICAL_AFTER_TRIM')
 if int(r['identical_WD40_taxa'])>1:flags.append('IDENTICAL_ACROSS_TAXA')
 if not stable:flags.append('TOPOLOGY_SENSITIVE_OR_EXCLUDED')
 if b=='OUTSIDE_HUMAN_ANCHOR_SPLIT':flags.append('PRE_DUPLICATION_OR_AMBIGUOUS')
 ext=r['prior_external'] in ('BTRC_OMA_tree_supported','BTRC_Ensembl_tree_supported')
 status='REFERENCE_BTRC' if r['candidate_id']=='BTRC_00002' else 'STABLE_BTRC_BRANCH_WITH_EXTERNAL_EVIDENCE' if stable and b=='BTRC_SIDE' and ext and not flags else 'STABLE_BTRC_BRANCH_PENDING_RECONCILIATION' if stable and b=='BTRC_SIDE' and not flags else 'STABLE_FBXW11_BRANCH_PENDING_RECONCILIATION' if stable and b=='FBXW11_SIDE' and not flags else 'REVIEW'
 out.append(dict(**r,**states,stable_across_rooted_sensitivity=stable,flags=';'.join(flags),triage_status=status))
write(P/'method_summary.csv',sumrows);write(P/'branch_support.csv',branchrows);write(P/'outgroup_removal_split_test.csv',noout);write(P/'candidate_validation.csv',out)
group=[]
for g in sorted({r['taxonomic_group'] for r in out}):
 rr=[r for r in out if r['taxonomic_group']==g];co=collections.Counter(r['triage_status'] for r in rr)
 group.append(dict(taxonomic_group=g,total=len(rr),stable_across_tests=sum(r['stable_across_rooted_sensitivity'] for r in rr),**{key:co[key] for key in ['REFERENCE_BTRC','STABLE_BTRC_BRANCH_WITH_EXTERNAL_EVIDENCE','STABLE_BTRC_BRANCH_PENDING_RECONCILIATION','STABLE_FBXW11_BRANCH_PENDING_RECONCILIATION','REVIEW']}))
write(P/'taxonomic_validation_summary.csv',group)
qc2={'methods':sumrows,'branches':branchrows,'no_outgroup':noout,'stable':sum(r['stable_across_rooted_sensitivity'] for r in out),'triage':dict(collections.Counter(r['triage_status'] for r in out)),'trim_identical_tips':sum(freq[v]>1 for v in trim.values()),'trim_unique_sequences':len(freq),'records_with_trim_identity':sum(freq[trim[r['tip']]]>1 for r in M)}
(P/'validation_QC.json').write_text(json.dumps(qc2,indent=2))
print(json.dumps(qc2,indent=2))
