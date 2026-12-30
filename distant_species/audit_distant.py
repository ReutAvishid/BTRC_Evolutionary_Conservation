"""Frozen project audit: identify pre-duplication beta-TrCP family candidates without selecting on pocket conservation."""
from pathlib import Path
import pandas as pd,numpy as np,zipfile
from Bio import Phylo
P=Path('distant_species')
def read(f):return pd.read_csv(f,low_memory=False)
def save(x,f):x.to_csv(P/f,index=False,encoding='utf-8-sig')
A=read('targeted_locus_followup/BTRC_9677_updated_locus_audit.csv')
R=read('orthology_final/final_654_locus_ledger.csv')
M=read('orthology_final/final_897_membership_ledger.csv')
F=read('fragment_rescue/fragment_497_membership_placement.csv')
V=read('orthology_final/final_455_model_ledger.csv')
Q=read('pocket30_properties/target_models_455_complete.csv')
pair=read('gene_species_reconciliation/pairwise_anchor_reconciliation.csv')
with zipfile.ZipFile('inputs/BTRC_OMA_V2_results(1).zip') as z:E=pd.read_csv(z.open('BTRC_OMA_V2/external_orthology_V2.csv'),low_memory=False)
def distances(path):
 t=Phylo.read(path,'newick');tips={x.name:x for x in t.get_terminals()}
 # compute all three distances to reference and outgroup, with original edge lengths
 return pd.DataFrame([dict(tip=k,d_BTRC=t.distance(v,tips['HUMAN_BTRC']),d_FBXW11=t.distance(v,tips['HUMAN_FBXW11']),d_outgroup=t.distance(v,tips['OUT_FBXW7'])) for k,v in tips.items()])
base=distances('gene_tree_v2/WD40_exploratory_FastTree.nwk')
aug=distances('fragment_rescue/augmented_all.nwk')
ml=distances('gene_species_reconciliation/later_snapshot_SH.treefile')
r=R.merge(base,on='tip',validate='many_to_one').merge(ml[['tip','d_BTRC']].rename(columns={'d_BTRC':'d_BTRC_ML'}),on='tip',validate='many_to_one')
r['taxon_scope']=np.where(r.taxonomic_group.eq('Vertebrata'),'VERTEBRATA','NONVERTEBRATE_REVIEW')
# The prior external system was designed to reject outside topology for BTRC-specific calls.
D=E[E.group.ne('Vertebrata')&E.OMA_V2_BTRC.eq('exact_sequence_taxon_hit')].merge(A[['candidate_id','accession','archived_taxid','sequence_hash','identity_status','updated_locus_group','updated_locus_tier','prior_domain_status']],on='candidate_id',suffixes=('','_audit'),validate='one_to_one')
assert len(D)==25
D['exact_source_key']=D.accession.eq(D.accession_audit)&D.accession.eq(D.verified_accession)&D.taxid.eq(D.archived_taxid)&D.sequence_hash.eq(D.sequence_hash_audit)&D.uniprot_status.eq('exact_sequence_taxon_match')&D.identity_status.eq('EXACT_RECORD_TAXON')
assert D.exact_source_key.all()
D=D.merge(r[['candidate_id','locus_group','taxid','tip','protein_id','QC_pass','stable_preferred_trees','augmented_unchanged','branch','d_BTRC','d_BTRC_ML','d_FBXW11','d_outgroup','NCBI_MRCA_events','OTL_MRCA_events','min_SH_aLRT']],left_on='updated_locus_group',right_on='locus_group',how='left',suffixes=('','_rep'),validate='many_to_one')
b=pair.groupby('candidate_id').agg(anchor_methods=('method','size'),outside_both_all=('side',lambda x:x.eq('OUTSIDE').all()),duplication_any_NCBI=('NCBI_event',lambda x:x.str.contains('DUPLICATION').any()),duplication_any_OTL=('OTL_event',lambda x:x.str.contains('DUPLICATION').any())).reset_index()
D=D.merge(b,left_on='candidate_id_rep',right_on='candidate_id',suffixes=('','_pair'),how='left',validate='many_to_one')
D['same_confirmed_locus']=D.updated_locus_tier.eq('CONFIRMED')&D.taxid.eq(D.taxid_rep)
repQC=D.same_confirmed_locus&D.QC_pass.eq(True)&D.stable_preferred_trees.eq(True)&D.augmented_unchanged.eq(True)&D.anchor_methods.eq(12)&D.outside_both_all.eq(True)&D.duplication_any_NCBI.eq(False)&D.duplication_any_OTL.eq(False)
# Same exact locus Drosophila representative PASS, donor is REVIEW. Independently curated NCBI 42504 and UniProt O44382 (gene level only).
D['curated_slmb_gene_support']=D.updated_locus_group.eq('CONFIRMED|7227|NCBI:42504')
D['family_candidate']=repQC&(D.domain_status.eq('PASS')|D.curated_slmb_gene_support)
D['family_evidence_tier']=np.select([D.family_candidate&D.domain_status.eq('PASS'),D.family_candidate&D.curated_slmb_gene_support],['FAMILY_CANDIDATE_OMA_PASS','FAMILY_CANDIDATE_CURATED_GENE_REP_PASS'],default='HOLD_LOCUS_OR_DOMAIN_QC')
# Ensure representative domain pass, not inference from fold/pocket.
rep_pass=A.set_index('candidate_id').prior_domain_status
assert D.loc[D.family_candidate,'candidate_id_rep'].map(rep_pass).eq('PASS').all()
cols=['candidate_id','accession','taxid','species','group','OMA_V2_BTRC','OMA_V2_FBXW11','OMA_V2_ids','OMA_relation_types','ensembl_one2one','exact_source_key','domain_status','updated_locus_tier','updated_locus_group','same_confirmed_locus','candidate_id_rep','protein_id','tip','QC_pass','stable_preferred_trees','augmented_unchanged','anchor_methods','outside_both_all','duplication_any_NCBI','duplication_any_OTL','NCBI_MRCA_events','OTL_MRCA_events','min_SH_aLRT','d_BTRC','d_BTRC_ML','d_FBXW11','d_outgroup','curated_slmb_gene_support','family_evidence_tier']
save(D[cols],'25_external_nonvertebrate_evidence.csv')
family=D[D.family_candidate].drop_duplicates('updated_locus_group').copy()
save(family[cols],'family_candidate_loci.csv')
fset=set(family.updated_locus_group)
r['distant_family_class']=np.where(r.locus_group.isin(fset),'EXTERNAL_FAMILY_CANDIDATE',np.where(r.taxonomic_group.ne('Vertebrata'),'OTHER_OUTSIDE_UNRESOLVED',r.final_locus_class))
save(r,'654_loci_distance_screen.csv')
# Every one of the 897 structure membership records, including unlinked. Linked distances use locus representative;
# unlinked placement uses the actual fragment sequence if present. Do not transfer orthology across species.
assert M.candidate_ids.is_unique==False or len(M)==897
key=['sequence_key','representative_accession','taxid']
assert not M.duplicated(key).any() and not F.duplicated(key).any()
j=M.merge(A[['candidate_id','archived_taxid','taxonomic_group','identity_status','prior_domain_status','updated_locus_tier','updated_locus_group']],left_on='candidate_ids',right_on='candidate_id',how='left',validate='many_to_one')
assert len(j)==897 and j.candidate_id.notna().all()
j=j.merge(r[['locus_group','tip','d_BTRC','d_BTRC_ML','d_FBXW11','d_outgroup']],on='locus_group',how='left',validate='many_to_one')
j=j.merge(F[key+['tip','branch','strict_domain_QC','stable_augmented_branch','rescue_tier']].rename(columns={k:'fragment_'+k for k in ['tip','branch','strict_domain_QC','stable_augmented_branch','rescue_tier']}),on=key,how='left',validate='one_to_one')
j['placement_tip']=j.tip.where(j.link_status.eq('MAPPED_TO_RECONCILED_LOCUS'),j.fragment_tip)
j=j.merge(aug.rename(columns={x:'aug_'+x for x in ['d_BTRC','d_FBXW11','d_outgroup']}),left_on='placement_tip',right_on='tip',how='left',suffixes=('','_aug'),validate='many_to_one')
j['distance_scope']=np.select([j.link_status.eq('MAPPED_TO_RECONCILED_LOCUS')&j.tree_representative_exact_full_sequence.eq(True),j.link_status.eq('MAPPED_TO_RECONCILED_LOCUS'),j.fragment_tip.notna()],['EXACT_REP_SEQUENCE','LOCUS_REP_PROXY','FRAGMENT_TIP'],default='NO_TREE_DISTANCE')
j['family_member']=j.locus_group.isin(fset)&j.link_status.eq('MAPPED_TO_RECONCILED_LOCUS')&j.stable_link.eq(True)&j.taxid.eq(j.archived_taxid)
j['nonvertebrate']=j.taxonomic_group.ne('Vertebrata')
j['distant_ge_0_1']=j.aug_d_BTRC.ge(.1)
save(j,'897_memberships_distant_audit.csv')
# Pure family models only; do not mix with other unclassified memberships.
g=j.groupby('sequence_key').agg(all_family=('family_member','all'),any_family=('family_member','any'),any_nonvertebrate=('nonvertebrate','any'),all_nonvertebrate=('nonvertebrate','all'),any_distant=('distant_ge_0_1','any'),min_distance=('aug_d_BTRC','min'),max_distance=('aug_d_BTRC','max'),taxid_count=('taxid','nunique')).reset_index()
v=V.merge(g,on='sequence_key',validate='one_to_one')
# Geometry and sequence metrics are evaluated AFTER selection.
v=v.merge(Q[['sequence_key','strict_structure_QC70','identity_pct','chemical_class_pct','free_Jaccard','free_volume_ratio','fit30_RMSD_A_p70']].rename(columns={'free_Jaccard':'user30_free_Jaccard','free_volume_ratio':'user30_free_volume_ratio','fit30_RMSD_A_p70':'user30_RMSD'}),on='sequence_key',validate='one_to_one')
save(v,'455_models_distance_screen.csv')
save(v[v.all_family],'family_candidate_models.csv')
# Former strict inclusion stays unchanged; taxonomy is pending for every nonvertebrate.
family_models=v[v.all_family]
jm=j[j.sequence_key.isin(family_models.sequence_key)]
names=jm.groupby('sequence_key').agg(species=('species',lambda s:'; '.join(sorted(set(s.dropna().astype(str))))),taxonomic_group=('taxonomic_group',lambda s:'; '.join(sorted(set(s.dropna().astype(str))))),loci=('locus_group',lambda s:'; '.join(sorted(set(s.dropna().astype(str)))))).reset_index()
save(family_models.merge(names,on='sequence_key')[['sequence_key','model_accession','species','taxonomic_group','loci','min_distance','max_distance','strict_mapping','strict_structure_QC70','identity_pct','chemical_class_pct','user30_RMSD','user30_free_Jaccard','user30_free_volume_ratio']],'family_model_summary.csv')
# Far vertebrate BTRC-side: focus on previously unresolved loci, excluding FBXW11; threshold only descriptive.
far=r[r.taxonomic_group.eq('Vertebrata')&r.d_BTRC.ge(.1)&r.branch.isin(['BTRC_SIDE','CONFLICT'])]
save(far,'distant_vertebrate_BTRC_or_conflict.csv')
print('25 records: ',D.family_evidence_tier.value_counts().to_dict())
print('family loci',len(family),family.taxid.nunique(),family.groupby('group').size().to_dict())
print('nonvertebrate model counts',v.any_nonvertebrate.sum(),v.all_nonvertebrate.sum(),'distant',v.any_distant.sum(),'distance mapped',v.max_distance.notna().sum())
print('family models',len(family_models),'strict sequence',family_models.strict_mapping.sum(),'strict geometry',family_models.strict_structure_QC70.sum())
print(pd.read_csv(P/'family_model_summary.csv')[['species','model_accession','max_distance','strict_mapping','strict_structure_QC70','identity_pct','user30_RMSD']].sort_values('max_distance',ascending=False).to_string(index=False))
print('far vertebrates:\n',far[['species','protein_id','branch','d_BTRC','final_locus_class','QC_pass','stable_preferred_trees']].sort_values('d_BTRC',ascending=False).to_string(index=False))
# Secondary topology-only tier. These are not verified orthologs.
r2=r.merge(b,on='candidate_id',validate='one_to_one')
r2['representative_domain_status']=r2.candidate_id.map(rep_pass)
ok=r2.taxonomic_group.ne('Vertebrata')&r2.QC_pass&r2.stable_preferred_trees&r2.augmented_unchanged&r2.anchor_methods.eq(12)&r2.outside_both_all&~r2.duplication_any_NCBI&~r2.duplication_any_OTL&r2.representative_domain_status.eq('PASS')&r2.d_BTRC.lt(r2.d_outgroup)&r2.d_FBXW11.lt(r2.d_outgroup)
S=r2[ok].copy()
S['family_tier']=np.where(S.locus_group.isin(fset),'EXTERNAL_FAMILY_CANDIDATE','TOPOLOGY_ONLY_FAMILY_CANDIDATE')
S['digestive_taxonomy_status']='REVIEW_PENDING_RESEARCHER'
save(S,'84_family_loci_two_evidence_tiers.csv')
assert set(fset)<=set(S.locus_group)
j['topology_family_member']=j.locus_group.isin(S.locus_group)&j.stable_link.eq(True)&j.taxid.eq(j.archived_taxid)
ms=j.groupby('sequence_key').topology_family_member.all();v['all_topology_family']=v.sequence_key.map(ms)
save(v,'455_models_distance_screen.csv');save(j,'897_memberships_distant_audit.csv')
save(v[v.all_topology_family],'52_topology_family_models.csv')
n=j.groupby('sequence_key').agg(species=('species',lambda s:'; '.join(sorted(set(s.dropna().astype(str))))),taxonomic_group=('taxonomic_group',lambda s:'; '.join(sorted(set(s.dropna().astype(str))))),loci=('locus_group',lambda s:'; '.join(sorted(set(s.dropna().astype(str))))),all_exact_rep=('distance_scope',lambda s:s.eq('EXACT_REP_SEQUENCE').all())).reset_index()
sel=v[v.all_topology_family].merge(n,on='sequence_key',validate='one_to_one')
save(sel[['sequence_key','model_accession','species','taxonomic_group','loci','all_family','all_exact_rep','min_distance','max_distance','strict_mapping','strict_structure_QC70','identity_pct','chemical_class_pct','user30_RMSD','user30_free_Jaccard','user30_free_volume_ratio']],'52_topology_family_model_summary.csv')
# Report existing measures stratified by independent orthology evidence, no re-estimation or outcome filtering.
masks={'CORE_BTRC':v.final_model_class.eq('CORE_BTRC'),'EXTENDED_BTRC':v.final_model_class.isin(['CORE_BTRC','EXTENDED_BTRC_ONLY']),'EXTERNAL_FAMILY':v.all_family,'TOPOLOGY_FAMILY_ALL':v.all_topology_family,'TOPOLOGY_ONLY_MODELS':v.all_topology_family&~v.all_family}
ctrl=read('pocket30_properties/matched_properties_by_model.csv')
geo=read('pocket30_main/matched_geometry_by_model.csv')
rows=[]
for name,mask in masks.items():
 x=v[mask&v.strict_mapping];h=x[x.strict_structure_QC70];c=ctrl[ctrl.sequence_key.isin(x.sequence_key)&ctrl['mode'].eq('DUAL_AGREE')&ctrl.metric.eq('identity_pct')];z=geo[geo.sequence_key.isin(x.sequence_key)&geo.spacing_A.eq(1)&geo.threshold.eq(70)]
 rows.append(dict(group=name,models=mask.sum(),sequence_QC=len(x),geometry_QC=len(h),mean_identity=x.identity_pct.mean(),mean_chemical_class=x.chemical_class_pct.mean(),median_RMSD_A=h.user30_RMSD.median(),median_free_volume_ratio=h.user30_free_volume_ratio.median(),median_free_Jaccard=h.user30_free_Jaccard.median(),matched_identity_n=len(c),mean_control_identity=c.controls_mean.mean(),matched_geometry_n=len(z),median_Jaccard_delta=z.delta_Jaccard.median()))
summary=pd.DataFrame(rows);save(summary,'distant_family_pocket_comparison.csv')
print('84 family candidates',len(S),'taxids',S.taxid.nunique(),'pure models',len(sel),'exact rep',sel.all_exact_rep.sum())
print(summary.to_string(index=False))
