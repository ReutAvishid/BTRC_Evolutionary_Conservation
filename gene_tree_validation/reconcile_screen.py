"""Conservative gene-tree/taxonomy screening, not formal species-tree reconciliation."""
import csv,collections,json,sys
from pathlib import Path
from Bio import Phylo
P=Path('gene_tree_validation');A=Path('gene_tree_v2')
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def write(p,r):
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
by=collections.defaultdict(set)
for r in read(A/'gene_tree_tip_membership.csv'):by[r['tip']].add(r['taxid'])
lin={r['taxid']:r['lineage_taxids'].split(';') for r in read(A/'species_taxonomy_metadata.csv')}
names={}
for r in read(A/'species_taxonomy_metadata.csv'):names.update(zip(r['lineage_taxids'].split(';'),r['lineage_names'].split(';')))
def lca(s):
 if not s:return ''
 x=''
 for a in zip(*(lin[t] for t in s)):
  if len(set(a))!=1:break
  x=a[0]
 return x
def setkey(s,alltips):
 a=frozenset(s);b=frozenset(alltips-s);return min((a,b),key=lambda x:(len(x),tuple(sorted(x))))
def tree_audit(path,method):
 t=Phylo.read(path,'newick');alltips={x.name for x in t.get_terminals()};support={}
 for c in t.get_nonterminals():
  if c is t.root:continue
  label=c.name or c.confidence
  support[setkey({x.name for x in c.get_terminals()},alltips)]=label
 a={x.name:x for x in t.get_terminals()};t.root_with_outgroup(a['OUT_FBXW7'])
 split=t.common_ancestor(a['HUMAN_BTRC'],a['HUMAN_FBXW11'])
 tips={};tax={};result=[]
 for i,c in enumerate(t.find_clades(order='postorder')):
  if c.is_terminal():tips[c]={c.name};tax[c]=by[c.name];continue
  tips[c]=set.union(*(tips[k] for k in c.clades));tax[c]=set.union(*(tax[k] for k in c.clades))
  taxa=[tax[k] for k in c.clades];overlap=set.union(*(a&b for j,a in enumerate(taxa) for b in taxa[j+1:])) if len(taxa)>1 else set()
  ancestor=lca(tax[c]);children=[lca(s) for s in taxa]
  e='ROOT_CONTAINS_OUTGROUP' if 'OUT_FBXW7' in tips[c] else 'DUPLICATION_CANDIDATE_SPECIES_OVERLAP' if overlap else 'SPECIATION_COMPATIBLE_TAXONOMY_ONLY' if ancestor not in children else 'DISJOINT_TAXA_LCA_AMBIGUOUS'
  raw=support.get(setkey(tips[c],alltips)) if c is not t.root else None
  sh=float(str(raw).split('/')[-1]) if method in ('IQ_fixed_SH','IQ_snapshot_SH') and raw is not None else ''
  result.append(dict(method=method,node=f'N{i}',human_anchor_split=c is split,tip_count=len(tips[c]),taxon_count=len(tax[c]),taxonomic_LCA=names.get(ancestor,''),child_taxonomic_LCAs=';'.join(names.get(x,'') for x in children),overlap_taxon_count=len(overlap),overlap_taxids=';'.join(sorted(overlap)),overlap_fraction_of_smaller_child=round(len(overlap)/min(map(len,taxa)),4) if min(map(len,taxa)) else '',event_screen=e,raw_edge_label=raw,SH_aLRT=sh))
 return result
results=[]
for p,k in [(P/'fixed_fasttree.treefile','IQ_fixed_SH'),(P/'QC_filtered.nwk','QC_filtered'),(P/'high_occupancy_columns.nwk','trim95'),(A/'WD40_IQTREE_intermediate_snapshot.nwk','IQ_initial')]:
 results+=tree_audit(p,k)
if (P/'snapshot_SH.iqtree').exists():results+=tree_audit(P/'snapshot_SH.treefile','IQ_snapshot_SH')
write(P/'taxonomy_event_screen.csv',results)
print([r for r in results if r['human_anchor_split']])
