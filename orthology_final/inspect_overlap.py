import pandas as pd
from Bio import Phylo
from pathlib import Path
R=pd.read_csv('orthology_locus_corrected/revised_654_locus_classification.csv')
D=R[R.reconciliation_status=='REVIEW_BTRC_LOCUS_DUPLICATION_CONFLICT']
M=pd.read_csv('gene_tree_v2/gene_tree_tip_membership.csv')
P=pd.read_csv('gene_species_reconciliation/pairwise_anchor_reconciliation.csv')
N=pd.read_csv('gene_species_reconciliation/gene_node_reconciliation.csv')
files={'full_FastTree':'gene_tree_v2/WD40_exploratory_FastTree.nwk','fixed_SH':'gene_tree_validation/fixed_fasttree.treefile','ML_snapshot_SH':'gene_tree_validation/snapshot_SH.treefile','ML_later_SH':'gene_species_reconciliation/later_snapshot_SH.treefile','QC_filtered':'gene_tree_validation/QC_filtered.nwk','trim95':'gene_tree_validation/high_occupancy_columns.nwk'}
out=[];pairs=[]
for method,path in files.items():
 t=Phylo.read(path,'newick'); tips={x.name:x for x in t.get_terminals()};t.root_with_outgroup(tips['OUT_FBXW7']); nodes={f'N{i}':c for i,c in enumerate(t.find_clades(order='postorder')) if not c.is_terminal()}
 for r in D.itertuples():
  p=P[(P.method==method)&(P.candidate_id==r.candidate_id)&(P.anchor=='HUMAN_BTRC')].iloc[0]
  if p.mrca_node=='IDENTICAL_TIP':continue
  c=nodes[p.mrca_node];assert c is t.common_ancestor(tips[r.tip],tips['HUMAN_BTRC'])
  child=[M[M.tip.isin([x.name for x in b.get_terminals()])] for b in c.clades]
  taxa=set().union(*(set(a.taxid)&set(b.taxid) for i,a in enumerate(child) for b in child[i+1:]))
  n=N[(N.method==method)&(N.node==p.mrca_node)].iloc[0];assert len(taxa)==n.NCBI_overlap_taxids
  hi=next(i for i,b in enumerate(c.clades) if tips['HUMAN_BTRC'] in b.get_terminals());ci=next(i for i,b in enumerate(c.clades) if tips[r.tip] in b.get_terminals())
  out.append(dict(candidate_id=r.candidate_id,species=r.species,taxid=r.taxid,method=method,node=p.mrca_node,NCBI_event=p.NCBI_event,OTL_event=p.OTL_event,SH_aLRT=p.SH_aLRT,local_support=p.local_support,overlap_taxids=';'.join(map(str,sorted(taxa))),n_overlap=len(taxa),candidate_taxid_overlap=r.taxid in taxa,anchor_taxid_overlap=9606 in taxa,child_candidate_n=len(child[ci]),child_human_n=len(child[hi])))
  for tax in taxa:
   a=child[ci][child[ci].taxid==tax];b=child[hi][child[hi].taxid==tax]
   for x in a.itertuples():
    for y in b.itertuples():
     pairs.append(dict(candidate_id=r.candidate_id,method=method,node=p.mrca_node,overlap_taxid=tax,overlap_species=x.species,candidate_side_id=x.candidate_id,human_side_id=y.candidate_id,candidate_side_locus=x.locus_group,human_side_locus=y.locus_group,candidate_side_tip=x.tip,human_side_tip=y.tip,candidate_side_gene=x.gene_symbol,human_side_gene=y.gene_symbol,candidate_side_sha=x.full_sequence_sha256,human_side_sha=y.full_sequence_sha256,candidate_side_prior=x.prior_external,human_side_prior=y.prior_external))
O=pd.DataFrame(out);B=pd.DataFrame(pairs);O.to_csv('orthology_final/39_mrca_node_audit.csv',index=False);B.to_csv('orthology_final/overlap_locus_pairs.csv',index=False)
print(O.groupby('method').agg(n=('candidate_id','size'),dup=('n_overlap',lambda s:(s>0).sum()),candidate_self_overlap=('candidate_taxid_overlap','sum'),human_self_overlap=('anchor_taxid_overlap','sum')).to_string())
print('distinct overlap taxa',B.overlap_species.value_counts().to_string())
print('Distinct pairs')
print(B.drop_duplicates(['candidate_side_id','human_side_id'])[['overlap_species','candidate_side_id','human_side_id','candidate_side_locus','human_side_locus','candidate_side_gene','human_side_gene','candidate_side_prior','human_side_prior']].to_string(index=False))
print('39 candidates')
print(D[['candidate_id','species','gene_symbol','locus_group','locus_evidence_sources','min_SH_aLRT']].to_string(index=False))
