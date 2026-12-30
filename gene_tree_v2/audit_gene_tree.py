#!/usr/bin/env python3
"""Root the inferred tree at FBXW7, map every tip to candidate loci and
produce a conservative species-overlap/taxonomic-LCA audit. No final
orthology calls from the tree alone."""
import csv,json,glob,collections,pathlib,xml.etree.ElementTree as ET,sys,argparse,re
from Bio import Phylo
P=pathlib.Path('gene_tree_v2')
def write(n,rows):
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read(n):return list(csv.DictReader((P/n).open(encoding='utf-8-sig')))
def tax(r):return str(int(float(r['taxid'])))
lineage={}; names={}; ranks={}
for f in P.glob('taxonomy_*.xml'):
 for x in ET.parse(f).getroot().findall('Taxon'):
  t=x.findtext('TaxId'); chain=[]
  for a in x.findall('LineageEx/Taxon')+[x]:
   k=a.findtext('TaxId');chain.append(k);names[k]=a.findtext('ScientificName','');ranks[k]=a.findtext('Rank','')
  lineage[t]=chain
def lca(ts):
 ch=[lineage[t] for t in ts if t in lineage]
 if not ch:return ''
 prev=''
 for a in zip(*ch):
  if len(set(a))!=1:break
  prev=a[0]
 return prev
M=read('gene_tree_tip_membership.csv'); by=collections.defaultdict(list)
for r in M:by[r['tip']].append(r)
wanted={tax(r) for r in M};assert wanted<=set(lineage)
anc=collections.defaultdict(set)
for t in wanted:
 ch=lineage[t]
 for a,b in zip(ch,ch[1:]):anc[a].add(b)
# taxonomy scaffold retains polytomies and sample leaves, even if sampled species is ancestor of sampled subspecies.
def nw(k):
 kids=[nw(x) for x in sorted(anc[k],key=int)]
 if k in wanted:kids.append('T'+k)
 return '('+','.join(kids)+')N'+k if kids else 'N'+k
root=lca(wanted);(P/'species_taxonomy_scaffold.nwk').write_text(nw(root)+';\n')
write('species_taxonomy_metadata.csv',[dict(taxid=t,species=names[t],rank=ranks[t],lineage_taxids=';'.join(lineage[t]),lineage_names=';'.join(names[k] for k in lineage[t])) for t in sorted(wanted,key=int)])
def supp(c,typ):
 if c.is_terminal():return ('','')
 if typ=='IQTREE':
  s=c.name or str(c.confidence or '');parts=s.split('/')
  if len(parts)==2:
   try:return (float(parts[0]),float(parts[1]))
   except:pass
  return ('','')
 return (c.confidence if c.confidence is not None else '', '')
def main():
 p=argparse.ArgumentParser();p.add_argument('tree');p.add_argument('--method',choices=['IQTREE','FASTTREE'],required=True);p.add_argument('--prefix',required=True);a=p.parse_args()
 tr=Phylo.read(a.tree,'newick');leaves={c.name:c for c in tr.get_terminals()};assert set(leaves)==set(by)|{'OUT_FBXW7'}
 all_names=set(leaves)
 def splitkey(c):
  x=frozenset(q.name for q in c.get_terminals());y=frozenset(all_names-x)
  return min((x,y),key=lambda z:(len(z),tuple(sorted(z))))
 edge_support={splitkey(c):supp(c,a.method) for c in tr.get_nonterminals() if c is not tr.root}
 tr.root_with_outgroup(leaves['OUT_FBXW7']);tr.ladderize()
 # support belongs to edge bipartition, never to a node on the reroot path
 for c in tr.get_nonterminals():
  sh,uf=edge_support.get(splitkey(c),('',''))
  if c is tr.root:sh=uf=''
  if a.method=='IQTREE':c.name=f'{sh}/{uf}' if sh!='' and uf!='' else None;c.confidence=None
  else:c.confidence=sh if sh!='' else None;c.name=None
 Phylo.write(tr,P/(a.prefix+'_rooted.nwk'),'newick')
 parents={c:p for p in tr.find_clades() for c in p.clades}
 ts={};tips={};details={};rows=[]
 for i,c in enumerate(tr.find_clades(order='postorder')):
  if c.is_terminal():ts[c]={tax(r) for r in by.get(c.name,[])};tips[c]={c.name};continue
  ts[c]=set().union(*(ts[x] for x in c.clades));tips[c]=set().union(*(tips[x] for x in c.clades))
  child=[ts[x] for x in c.clades];overlap=set().union(*(x&y for j,x in enumerate(child) for y in child[j+1:])) if len(child)>1 else set()
  taxmap=lca(ts[c]);child_lca=[lca(s) for s in child];sh,uf=supp(c,a.method)
  event='SPECIES_OVERLAP_DUPLICATION_CANDIDATE' if overlap else ('DISJOINT_TAXA_LCA_AMBIGUOUS' if taxmap in child_lca else 'DISJOINT_TAXA_SPECIATION_COMPATIBLE')
  if 'OUT_FBXW7' in tips[c]:event='OUTGROUP_ROOT_NOT_RECONCILED'
  details[c]=dict(node_id=f'N{i:04d}',tips=len(tips[c]),taxa=len(ts[c]),taxonomic_lca=taxmap,taxonomic_lca_name=names.get(taxmap,''),child_lca=';'.join(child_lca),overlap_taxa=len(overlap),overlap_taxids=';'.join(sorted(overlap)),event=event,SH_aLRT=sh if a.method=='IQTREE' else '',UFBoot=uf,fasttree_local_support=sh if a.method=='FASTTREE' else '',supported=(a.method=='IQTREE' and isinstance(sh,float) and isinstance(uf,float) and sh>=80 and uf>=95))
  rows.append(details[c])
 humanb=leaves['HUMAN_BTRC'];humanf=leaves['HUMAN_FBXW11'];split=tr.common_ancestor(humanb,humanf)
 bside=next(c for c in split.clades if 'HUMAN_BTRC' in tips[c]);fside=next(c for c in split.clades if 'HUMAN_FBXW11' in tips[c])
 assert bside!=fside
 out=[]
 for r in M:
  tip=leaves[r['tip']];t=tax(r);side='BTRC_SIDE' if r['tip'] in tips[bside] else 'FBXW11_SIDE' if r['tip'] in tips[fside] else 'OUTSIDE_HUMAN_ANCHOR_SPLIT'
  hb=tr.common_ancestor(tip,humanb);hf=tr.common_ancestor(tip,humanf)
  def node(c):
   if c.is_terminal():return {'node_id':'IDENTICAL_ALIGNMENT_TIP','event':'IDENTICAL_ALIGNMENT_TIP_UNRESOLVED','SH_aLRT':'','UFBoot':'','fasttree_local_support':'','supported':False}
   return details[c]
  b=node(hb);f=node(hf)
  out.append(dict(**r,anchor_side=side,MRCA_BTRC=b['node_id'],BTRC_event=b['event'],BTRC_SH_aLRT=b['SH_aLRT'],BTRC_UFBoot=b['UFBoot'],BTRC_fasttree_support=b['fasttree_local_support'],MRCA_FBXW11=f['node_id'],FBXW11_event=f['event'],FBXW11_SH_aLRT=f['SH_aLRT'],FBXW11_UFBoot=f['UFBoot'],FBXW11_fasttree_support=f['fasttree_local_support'],strict_orthology_status='REFERENCE_BTRC' if r['candidate_id']=='BTRC_00002' else 'REVIEW_PENDING_ROOT_AND_RECONCILIATION',method=a.method))
 write(a.prefix+'_node_audit.csv',rows);write(a.prefix+'_candidate_tree_audit.csv',out)
 qc=dict(method=a.method,tree_tips=len(leaves),represented_records=len(out),species_taxa=len(wanted),rooted_at='OUT_FBXW7',split=details[split],btrc_side_node=node(bside),fbxw11_side_node=node(fside),anchor_side_counts=dict(collections.Counter(x['anchor_side'] for x in out)),events=dict(collections.Counter(x['event'] for x in rows)),strong_nodes=sum(x['supported'] for x in rows),mouse_BTRC=node(tr.common_ancestor(humanb,leaves['MOUSE_BTRC'])),mouse_FBXW11=node(tr.common_ancestor(humanf,leaves['MOUSE_FBXW11'])),strict_status=dict(collections.Counter(x['strict_orthology_status'] for x in out)))
 (P/(a.prefix+'_QC.json')).write_text(json.dumps(qc,indent=2));print(json.dumps(qc,indent=2))
if __name__=='__main__':main()
