"""Audit MRCA overlap with disputed source annotations excluded; no change to archived trees."""
import pandas as pd
from Bio import Phylo
from pathlib import Path
P=Path('orthology_final')
R=pd.read_csv('orthology_locus_corrected/revised_654_locus_classification.csv')
D=R[R.reconciliation_status=='REVIEW_BTRC_LOCUS_DUPLICATION_CONFLICT']
M=pd.read_csv('gene_tree_v2/gene_tree_tip_membership.csv')
files={'full_FastTree':'gene_tree_v2/WD40_exploratory_FastTree.nwk','fixed_SH':'gene_tree_validation/fixed_fasttree.treefile','ML_snapshot_SH':'gene_tree_validation/snapshot_SH.treefile','ML_later_SH':'gene_species_reconciliation/later_snapshot_SH.treefile','QC_filtered':'gene_tree_validation/QC_filtered.nwk','trim95':'gene_tree_validation/high_occupancy_columns.nwk'}
masks={'CATTLE_ONLY':['WD0154','WD0155'],'CATTLE_FERRET':['WD0154','WD0155','WD0340'],'ALL_FOUR':['WD0154','WD0155','WD0340','WD0055']}
out=[]
def analyze(method,path,maskname,mask,kind):
 t=Phylo.read(path,'newick');ms=M[~M.tip.isin(mask)]
 tips={x.name:x for x in t.get_terminals()};t.root_with_outgroup(tips['OUT_FBXW7'])
 # Keep original topology in projection; exclude disputed tips from taxon membership only.
 mr=t.common_ancestor(tips['HUMAN_BTRC'],tips['HUMAN_FBXW11'])
 side=next(c for c in mr.clades if tips['HUMAN_BTRC'] in c.get_terminals())
 bside={z.name for z in side.get_terminals()}
 tx=ms.groupby('tip').taxid.apply(set).to_dict()
 for r in R[R.reconciliation_status.isin(['REVIEW_BTRC_LOCUS_DUPLICATION_CONFLICT','EXTERNAL_CORROBORATED_BTRC_CANDIDATE','LOCUS_EXTERNALLY_CORROBORATED_BTRC_CANDIDATE'])].itertuples():
  if r.tip not in tips or r.tip in mask:continue
  c=t.common_ancestor(tips[r.tip],tips['HUMAN_BTRC'])
  sets=[set().union(*(tx.get(x.name,set()) for x in b.get_terminals())) for b in c.clades]
  overlap=set().union(*(a&b for i,a in enumerate(sets) for b in sets[i+1:]))
  out.append(dict(candidate_id=r.candidate_id,method=method,analysis=kind,mask=maskname,side='BTRC_SIDE' if r.tip in bside else 'NOT_BTRC_SIDE',n_overlap=len(overlap),overlap_taxids=';'.join(map(str,sorted(overlap))),mrca_identical_tip=c.is_terminal()))
for name,mask in masks.items():
 for met,f in files.items():analyze(met,f,name,mask,'FIXED_TOPOLOGY_MASK')
for name,mask in [('confirmed_crosssource',masks['CATTLE_FERRET']),('all_four',masks['ALL_FOUR'])]:
 for typ in ['full','qc','trim']:
  path=P/f'{name}_{typ}.nwk'
  if path.exists() and path.stat().st_size>0:analyze(typ,path, 'CATTLE_FERRET' if name=='confirmed_crosssource' else 'ALL_FOUR',mask,'REESTIMATED_FASTTREE')
O=pd.DataFrame(out);O.to_csv(P/'sensitivity_candidate_tree_audit.csv',index=False,encoding='utf-8-sig')
print(O[O.candidate_id.isin(D.candidate_id)].groupby(['analysis','mask','method']).agg(n=('candidate_id','size'),BTRC_side=('side',lambda s:s.eq('BTRC_SIDE').sum()),overlap=('n_overlap',lambda s:(s>0).sum())).to_string())
