import csv, collections, json, html, pathlib, re
from Bio import Phylo
p=pathlib.Path('gene_tree_v2')
def read(n):return list(csv.DictReader((p/n).open(encoding='utf-8-sig')))
rows=read('exploratory_candidate_tree_audit.csv')
by=collections.defaultdict(list)
for r in rows:by[r['tip']].append(r)
comp=read('intermediate_topology_comparison.csv')
changed={r['candidate_id'] for r in comp if r['anchor_side_fasttree']!=r['anchor_side_iqtree_snapshot']}
failed=set(re.findall(r'^\s*\d+\s+(\S+)\s+[\d.]+%\s+failed', (p/'run.log').read_text(),re.M))
with (p/'priority_review.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['candidate_id','tip','protein_id','species','taxonomic_group','topology_changed','low_occupancy','composition_test_failed','identical_WD40_multi_taxon','anchor_side']);w.writeheader()
 for r in rows:
  flags=[r['candidate_id'] in changed,r['low_occupancy']=='True',r['tip'] in failed,int(r['identical_WD40_taxa'])>1]
  if any(flags):w.writerow(dict(candidate_id=r['candidate_id'],tip=r['tip'],protein_id=r['protein_id'],species=r['species'],taxonomic_group=r['taxonomic_group'],topology_changed=flags[0],low_occupancy=flags[1],composition_test_failed=flags[2],identical_WD40_multi_taxon=flags[3],anchor_side=r['anchor_side']))
tree=Phylo.read(p/'exploratory_rooted.nwk','newick')
tree.ladderize()
tips=tree.get_terminals(); ys={t:35+i*19 for i,t in enumerate(tips)}; dep=tree.depths(); maxdep=max(dep.values()); scale=680/maxdep
def y(c):
 if c not in ys:ys[c]=sum(y(k) for k in c.clades)/len(c.clades)
 return ys[c]
y(tree.root)
colors={'BTRC_SIDE':'#087e83','FBXW11_SIDE':'#5346a1','OUTSIDE_HUMAN_ANCHOR_SPLIT':'#78838f'}
svg=[]
for c in tree.find_clades():
 x=30+dep[c]*scale
 if c.clades:
  svg.append(f'<path d="M{x:.1f},{min(y(k) for k in c.clades):.1f} V{max(y(k) for k in c.clades):.1f}" stroke="#aab4bc" fill="none"/>')
  for k in c.clades:svg.append(f'<path d="M{x:.1f},{y(k):.1f} H{30+dep[k]*scale:.1f}" stroke="#8392a0" fill="none"/>')
 else:
  rr=by.get(c.name,[]); r=rr[0] if rr else {}; color=colors.get(r.get('anchor_side'),'#d26e25')
  label=c.name+' | '+(r.get('species','Homo sapiens')+' | '+r.get('protein_id','FBXW7 outgroup'))+(f' | {len(rr)} records' if len(rr)>1 else '')
  if any(a['candidate_id'] in changed for a in rr):label+=' | topology changes'
  svg.append(f'<circle cx="{x:.1f}" cy="{y(c):.1f}" r="3" fill="{color}"/><text x="{x+8:.1f}" y="{y(c)+4:.1f}" fill="{color}" font-size="12">{html.escape(label)}</text>')
(p/'BTRC_exploratory_tree.html').write_text('<!doctype html><meta charset="utf-8"><title>WD40 exploratory tree</title><style>body{font:15px Arial;margin:24px;color:#203040}svg{font-family:Arial}h1{font-size:23px}</style><h1>WD40 gene tree — exploratory FastTree</h1><p>349 tips (348 unique aligned sequences + FBXW7). Identical sequences share tips; see gene_tree_tip_membership.csv for all 654 records.</p><p><span style="color:#087e83">BTRC side</span> · <span style="color:#5346a1">FBXW11 side</span> · <span style="color:#78838f">Outside anchor split</span> · <span style="color:#d26e25">Outgroup</span>. Labels are provisional, not final orthology.</p><svg xmlns="http://www.w3.org/2000/svg" width="1500" height="'+str(70+19*len(tips))+'">'+''.join(svg)+'</svg>',encoding='utf-8')
print('changed',len(changed),'failed tips',len(failed),'failed records',sum(r['tip'] in failed for r in rows),'review count',sum(1 for _ in read('priority_review.csv')))
print(collections.Counter(r['taxonomic_group'] for r in rows if r['candidate_id'] in changed))
