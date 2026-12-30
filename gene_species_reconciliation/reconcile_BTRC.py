#!/usr/bin/env python3
"""LCA reconciliation against NCBI and OTL, allowing unresolved polytomies.
All calls are evidence tiers, not definitive orthology.  Gene-tree supports
belong to edges and are reassigned by bipartition after rooting.
"""
import csv,json,collections,sys,re,pathlib
from Bio import Phylo
P=pathlib.Path('gene_species_reconciliation');A=pathlib.Path('gene_tree_v2');V=pathlib.Path('gene_tree_validation')
def read(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
def write(p,rs):
 if not rs:return
 with open(p,'w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
M=read(A/'gene_tree_tip_membership.csv'); prior={r['candidate_id']:r for r in read(V/'candidate_validation.csv')}
by=collections.defaultdict(list)
for r in M:by[r['tip']].append(r)
taxmeta={r['taxid']:r for r in read(A/'species_taxonomy_metadata.csv')}
# species-level root of subspecies lineage, not treated as proof of same genome
species={k:r['lineage_taxids'].split(';')[-2] if r['rank']=='subspecies' else k for k,r in taxmeta.items()}
names={}
for r in taxmeta.values():names.update(zip(r['lineage_taxids'].split(';'),r['lineage_names'].split(';')))
H='HUMAN_BTRC';F='HUMAN_FBXW11';O='OUT_FBXW7'
class SpeciesTree:
 def __init__(self,path,taxonmap,kind):
  self.t=Phylo.read(path,'newick');self.kind=kind; self.parent={c:p for p in self.t.find_clades() for c in p.clades}
  nodes={str(c.name):c for c in self.t.find_clades() if c.name is not None}
  self.lookup={tax:nodes[label] for tax,label in taxonmap.items() if label in nodes};self.anc={}
  for c in nodes.values():
   chain=[c];n=c
   while n in self.parent:n=self.parent[n];chain.append(n)
   self.anc[c]=list(reversed(chain))
 def event(self,childsets):
  """Return speciation-compatible iff child gene sets occupy distinct branches
  of their species LCA. Exact shared taxid is direct overlap evidence.
  No hard duplication just because LCA equals one child on a polytomy.
  """
  full=set().union(*childsets);covered=full&self.lookup.keys()
  sets=[s&self.lookup.keys() for s in childsets]
  if not all(sets):return 'UNMAPPED','',len(covered),len(full),0,0
  seqs=[self.anc[self.lookup[x]] for x in covered];lca=None
  for c in zip(*seqs):
   if len(set(c))!=1:break
   lca=c[0]
  overlap=set().union(*(a&b for i,a in enumerate(sets) for b in sets[i+1:]))
  sp=[{species[x] for x in s} for s in sets]
  spov=set().union(*(a&b for i,a in enumerate(sp) for b in sp[i+1:]))
  clades=[]
  for s in sets:
   paths=[self.anc[self.lookup[x]] for x in s]
   clades.append({p[p.index(lca)+1] if p.index(lca)+1<len(p) else None for p in paths})
  branch_overlap=any(a&b for i,a in enumerate(clades) for b in clades[i+1:])
  if overlap:ev='DUPLICATION_OVERLAP'
  elif spov:ev='SUBSPECIES_OR_TAXON_AMBIGUOUS'
  elif not branch_overlap and all(None not in s for s in clades):ev='SPECIATION_COMPATIBLE'
  else:ev='LCA_CONFLICT_OR_POLYTOMY'
  # partial mapping doesn't enable a strong call on a candidate's ancestor
  if covered!=full:ev='PARTIAL_'+ev
  lbl=str(lca.name) if lca is not None else ''
  if self.kind=='NCBI' and lbl.startswith('N'):lbl=names.get(lbl[1:],lbl)
  return ev,lbl,len(covered),len(full),len(overlap),len(spov)
nc=SpeciesTree(A/'species_taxonomy_scaffold.nwk',{k:'T'+k for k in taxmeta},'NCBI')
assert len(nc.lookup)==len(taxmeta)
trees={'NCBI':nc}
if (P/'opentree_species.nwk').exists():
 rows=read(P/'opentree_taxid_mapping.csv')
 # id labeling can be ott123 or bare id; inspect actual names
 t=Phylo.read(P/'opentree_species.nwk','newick');namesOT={str(c.name) for c in t.find_clades() if c.name}
 def label(s):
  for v in ('ott'+s,s):
   if v in namesOT:return v
  return ''
 mapping={r['taxid']:label(r['ott_id']) for r in rows if r['ott_id'] and r['source_match']=='True' and r['suppressed_from_synth']!='True'}
 trees['OTL']=SpeciesTree(P/'opentree_species.nwk',mapping,'OTL')
def ek(s,all):
 a=frozenset(s);b=frozenset(all-s);return min((a,b),key=lambda x:(len(x),tuple(sorted(x))))
files={'full_FastTree':A/'WD40_exploratory_FastTree.nwk','fixed_SH':V/'fixed_fasttree.treefile','ML_snapshot_SH':V/'snapshot_SH.treefile','ML_later_SH':P/'later_snapshot_SH.treefile','QC_filtered':V/'QC_filtered.nwk','trim95':V/'high_occupancy_columns.nwk'}
if (V/'ML_search.iqtree').exists() and (V/'ML_search.contree').exists():files['ML_final']=V/'ML_search.treefile'
all_nodes=[];pair=[]
for mid,path in files.items():
 if not path.exists():continue
 t=Phylo.read(path,'newick');u={x.name for x in t.get_terminals()};sup={}
 for c in t.get_nonterminals():
  if c is t.root:continue
  s={x.name for x in c.get_terminals()};v=c.name or c.confidence; key=ek(s,u)
  if v is not None:sup[key]=v
 a={c.name:c for c in t.get_terminals()};t.root_with_outgroup(a[O]);mr=t.common_ancestor(a[H],a[F])
 tips={};tax={};node={}; Bside=set(); Fside=set()
 for c in mr.clades:
  cc={x.name for x in c.get_terminals()}
  if H in cc:Bside=cc
  if F in cc:Fside=cc
 for i,c in enumerate(t.find_clades(order='postorder')):
  if c.is_terminal():tips[c]={c.name};tax[c]={r['taxid'] for r in by[c.name]};continue
  tips[c]=set().union(*(tips[x] for x in c.clades));tax[c]=set().union(*(tax[x] for x in c.clades));child=[tax[x] for x in c.clades]
  raw=sup.get(ek(tips[c],u)) if c is not t.root else None;sh='';uf='';local=''
  if mid in ['fixed_SH','ML_snapshot_SH','ML_later_SH'] and raw is not None:sh=float(str(raw).split('/')[-1])
  elif mid=='ML_final' and raw is not None:
   parts=str(raw).split('/')
   if len(parts)>=2:sh,uf=map(float,parts[-2:])
  elif mid in ['full_FastTree','QC_filtered','trim95'] and raw is not None:local=float(raw)
  z=dict(method=mid,node='N'+str(i),anchor_split=c is mr,tip_count=len(tips[c]),taxid_count=len(tax[c]),species_count=len({species[x] for x in tax[c]}),SH_aLRT=sh,UFBoot=uf,local_support=local,raw_support=raw)
  for k,st in trees.items():
   e,l,cov,tot,ov,spov=st.event(child) if O not in tips[c] else ('ROOT_WITH_OUTGROUP','',0,len(tax[c]),0,0)
   for n,v in zip(['event','LCA','mapped_taxa','total_taxa','overlap_taxids','overlap_species'],[e,l,cov,tot,ov,spov]):z[k+'_'+n]=v
  all_nodes.append(z);node[c]=z
 for r in M:
  tid=r['tip']
  if tid not in a:continue
  side='BTRC_SIDE' if tid in Bside else 'FBXW11_SIDE' if tid in Fside else 'OUTSIDE'
  for anc in [H,F]:
   c=t.common_ancestor(a[tid],a[anc])
   z=dict(method=mid,candidate_id=r['candidate_id'],tip=tid,taxid=r['taxid'],anchor=anc,side=side,mrca_node=node[c]['node'] if c in node else 'IDENTICAL_TIP',SH_aLRT=node[c]['SH_aLRT'] if c in node else '',UFBoot=node[c]['UFBoot'] if c in node else '',local_support=node[c]['local_support'] if c in node else '')
   for k,st in trees.items():
    z[k+'_event']=node[c][k+'_event'] if c in node else 'IDENTICAL_TIP_UNRESOLVED'
    z[k+'_LCA']=node[c][k+'_LCA'] if c in node else ''
    z[k+'_coverage']=str(node[c][k+'_mapped_taxa'])+'/'+str(node[c][k+'_total_taxa']) if c in node else ''
    z[k+'_candidate_mapped']=r['taxid'] in st.lookup
   pair.append(z)
write(P/'gene_node_reconciliation.csv',all_nodes);write(P/'pairwise_anchor_reconciliation.csv',pair)
# Only topologies on original alignment + two sensitivities; earlier rejected
# initial tree is not counted as independent evidence.
d=collections.defaultdict(list)
for r in pair:
 if r['anchor']==H:d[r['candidate_id']].append(r)
result=[]
for r in M:
 rs=d[r['candidate_id']];p=prior[r['candidate_id']];sides={x['side'] for x in rs};stable=(len(sides)==1 and len(rs)==len(files));side=next(iter(sides)) if len(sides)==1 else 'CONFLICT';shs=[x for x in rs if x['SH_aLRT']!='']
 nce={x['NCBI_event'] for x in rs};ote={x.get('OTL_event','UNAVAILABLE') for x in rs}
 spec_nc=all(x['NCBI_event']=='SPECIATION_COMPATIBLE' for x in rs)
 dup_nc=all(x['NCBI_event']=='DUPLICATION_OVERLAP' for x in rs)
 # OTL partial mapping may still confirm exact overlap evidence; speciation
 # label is explicitly incomplete and not elevated to confirmed tier.
 spec_ot=bool('OTL' in trees) and all(x.get('OTL_event') in ('SPECIATION_COMPATIBLE','PARTIAL_SPECIATION_COMPATIBLE') and x.get('OTL_candidate_mapped') for x in rs)
 dup_ot=bool('OTL' in trees) and all(x.get('OTL_event') in ('DUPLICATION_OVERLAP','PARTIAL_DUPLICATION_OVERLAP') and x.get('OTL_candidate_mapped') for x in rs)
 strong=bool(shs) and min(float(x['SH_aLRT']) for x in shs)>=80
 ext=r['prior_external'] in ('BTRC_OMA_tree_supported','BTRC_Ensembl_tree_supported')
 high_quality='LOW_OCCUPANCY' not in p['flags'] and 'COMPOSITION_TEST' not in p['flags']
 if r['candidate_id']=='BTRC_00002':status='REFERENCE_BTRC'
 elif r['candidate_id']=='BTRC_00004':status='REFERENCE_FBXW11_PARALOG'
 elif not stable or not high_quality:status='REVIEW_TOPOLOGY_OR_QC'
 elif side=='FBXW11_SIDE' and dup_nc and strong and dup_ot:status='SUPPORTED_PARALOG_TO_BTRC'
 elif side=='BTRC_SIDE' and spec_nc and spec_ot and strong:status='SUPPORTED_BTRC_ORTHOLOG'
 elif side=='BTRC_SIDE' and ext and not any('DUPLICATION' in v for v in nce|ote):status='EXTERNAL_CORROBORATED_BTRC_CANDIDATE'
 elif side=='BTRC_SIDE' and spec_nc and not any('DUPLICATION' in v for v in ote):status='BTRC_SPECIATION_COMPATIBLE'
 elif side=='OUTSIDE' and spec_nc and spec_ot and strong:status='SUPPORTED_PRE_DUPLICATION_COORTHOLOG_CANDIDATE'
 elif side=='OUTSIDE' and spec_nc and not any('DUPLICATION' in v for v in ote):status='PRE_DUPLICATION_SPECIATION_COMPATIBLE'
 elif side=='FBXW11_SIDE' and dup_nc:status='FBXW11_PARALOG_CANDIDATE'
 else:status='REVIEW_EVENT_UNRESOLVED'
 result.append(dict(**r,previous_stability=p['stable_across_rooted_sensitivity'],previous_flags=p['flags'],preferred_tree_count=len(rs),stable_preferred_trees=stable,branch=side,NCBI_MRCA_events=';'.join(sorted(nce)),OTL_MRCA_events=';'.join(sorted(ote)),NCBI_speciation_all=spec_nc,OTL_speciation_compatible_all=spec_ot,NCBI_duplication_all=dup_nc,OTL_duplication_compatible_all=dup_ot,min_SH_aLRT=min([float(x['SH_aLRT']) for x in shs],default=''),all_SH_aLRT_ge80=strong,external_evidence=ext,QC_pass=high_quality,reconciliation_status=status))
write(P/'candidate_reconciliation.csv',result)
counts=collections.Counter(r['reconciliation_status'] for r in result);print('species coverage',{k:len(v.lookup) for k,v in trees.items()});print('counts',counts)
print('stable branch counts',collections.Counter(r['branch'] for r in result if r['stable_preferred_trees']))
print('anchor splits',[{k:r[k] for k in r if k in ('method','NCBI_LCA','OTL_LCA','NCBI_overlap_taxids','NCBI_overlap_species','OTL_overlap_taxids','SH_aLRT','NCBI_event','OTL_event')} for r in all_nodes if r['anchor_split']])
q=dict(records=len(M),taxids=len(taxmeta),normalized_species=len(set(species.values())),species_tree_coverage={k:len(v.lookup) for k,v in trees.items()},methods=list(files),counts=dict(counts),stable_branches=dict(collections.Counter(r['branch'] for r in result if r['stable_preferred_trees'])),anchor_split_nodes=[r for r in all_nodes if r['anchor_split']])
(P/'reconciliation_QC.json').write_text(json.dumps(q,indent=2))
