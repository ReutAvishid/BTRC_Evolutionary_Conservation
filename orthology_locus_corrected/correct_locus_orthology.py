#!/usr/bin/env python3
"""Frozen-evidence correction. Run from original BTRC project root.
No new external database queries, alignments or structural calculations."""
from pathlib import Path
import zipfile, pandas as pd, numpy as np
P=Path('orthology_locus_corrected'); P.mkdir(exist_ok=True)
def read(f): return pd.read_csv(f,low_memory=False)
def save(df,n): df.to_csv(P/n,index=False,encoding='utf-8-sig')
A=read('targeted_locus_followup/BTRC_9677_updated_locus_audit.csv')
R=read('gene_species_reconciliation/candidate_reconciliation.csv')
S=read('fragment_rescue/core_654_stability_audit.csv')
M=read('gene_species_reconciliation/structure_897_membership_reconciliation.csv')
V=read('conservation_final/model_metrics_455.csv')
G=read('conservation_final/group_assignments.csv')
oldA=read('BTRC_Group_A_130_to_current_orthology_audit.csv')
with zipfile.ZipFile('inputs/BTRC_OMA_V2_results(1).zip') as z:
    E=pd.read_csv(z.open('BTRC_OMA_V2/external_orthology_V2.csv'),low_memory=False)
assert len(A)==9677 and len(R)==654 and R.locus_group.is_unique and len(M)==897 and len(V)==455 and V.sequence_key.is_unique
labels=['BTRC_OMA_tree_supported','BTRC_Ensembl_tree_supported']
D=A[A.prior_OMA_classification.isin(labels)].merge(E,on='candidate_id',suffixes=('_audit','_source'),validate='one_to_one')
assert len(D)==131
same=lambda x,y: x.fillna('').astype(str).eq(y.fillna('').astype(str))
D['exact_archived_key']=same(D.accession_audit,D.accession_source)&D.archived_taxid.eq(D.taxid)&same(D.sequence_hash_audit,D.sequence_hash_source)&same(D.accession_source,D.verified_accession)
D['source_OMA']=D.OMA_V2_BTRC.eq('exact_sequence_taxon_hit')
D['source_Ensembl']=D.ensembl_one2one.eq(True)
D['donor_valid']=D.exact_archived_key&D.identity_status.eq('EXACT_RECORD_TAXON')&D.updated_locus_tier.eq('CONFIRMED')&D.updated_locus_group.str.startswith('CONFIRMED|')&D.OMA_V2_classification.eq(D.prior_OMA_classification)&(D.source_OMA|D.source_Ensembl)&D.OMA_V2_FBXW11.eq('no_hit_not_exclusion')&D.WD40_branch.eq('BTRC_anchor_branch')&D.tree_agreement.eq(True)&D.uniprot_status.eq('exact_sequence_taxon_match')&D.domain_status.eq('PASS')&D.prior_domain_status.eq('PASS')
assert D.donor_valid.all()
assert D.apply(lambda r: r.updated_locus_group.split('|')[1]==str(int(r.taxid)),axis=1).all()
D=D[['candidate_id','accession_audit','archived_taxid','archived_species','sequence_hash_audit','updated_locus_group','prior_OMA_classification','OMA_V2_BTRC','OMA_V2_FBXW11','OMA_V2_ids','OMA_relation_types','ensembl_ids','source_OMA','source_Ensembl','WD40_branch','prior_accession_conflict','exact_archived_key','donor_valid']]
save(D,'verified_131_evidence_records.csv')
# Check archived opposing evidence among all records sharing any donor locus.
C=A[A.updated_locus_group.isin(D.updated_locus_group)].merge(E,on='candidate_id',suffixes=('_audit','_source'),validate='one_to_one')
C['opposing']=C.OMA_V2_FBXW11.eq('exact_sequence_taxon_hit')|C.WD40_branch.str.contains('FBXW11',case=False,na=False)
opposing=set(C.loc[C.opposing,'updated_locus_group'])
save(C[['candidate_id','updated_locus_group','OMA_V2_classification','OMA_V2_BTRC','OMA_V2_FBXW11','WD40_branch','opposing']],'same_locus_conflict_audit.csv')
assert set(D.updated_locus_group)<=set(R.locus_group)
R['prior_reconciliation_status']=R.reconciliation_status
R['augmented_unchanged']=R.candidate_id.map(S.set_index('candidate_id').unchanged).eq(True)
R['duplication_overlap_flag']=R.NCBI_MRCA_events.fillna('').str.contains('DUPLICATION')|R.OTL_MRCA_events.fillna('').str.contains('DUPLICATION')
R['locus_external_donor_count']=0
R['locus_donor_accessions']='';R['locus_donor_ids']='';R['locus_evidence_sources']='';R['direct_rep_evidence']=False
R['correction_reason']='UNCHANGED_NO_NEW_LOCUS_EVIDENCE'
DIRECT='EXTERNAL_CORROBORATED_BTRC_CANDIDATE'
LOCUS='LOCUS_EXTERNALLY_CORROBORATED_BTRC_CANDIDATE'
CONFLICT='REVIEW_BTRC_LOCUS_DUPLICATION_CONFLICT'
SUP={DIRECT,LOCUS,'SUPPORTED_BTRC_ORTHOLOG'}
for i,r in R.iterrows():
    d=D[D.updated_locus_group.eq(r.locus_group)]
    if d.empty: continue
    assert d.archived_taxid.eq(r.taxid).all()
    direct=(d.candidate_id.eq(r.candidate_id)|(d.accession_audit.eq(r.archived_accession)&d.sequence_hash_audit.eq(r.full_sequence_sha256))).any()
    R.loc[i,['locus_external_donor_count','locus_donor_accessions','locus_donor_ids','locus_evidence_sources','direct_rep_evidence']]=[len(d),';'.join(d.accession_audit),';'.join(d.candidate_id),';'.join(k for k,v in [('OMA',d.source_OMA.any()),('Ensembl',d.source_Ensembl.any())] if v),direct]
    if not (r.QC_pass and r.stable_preferred_trees and r.augmented_unchanged and r.branch=='BTRC_SIDE') or r.locus_group in opposing:
        R.loc[i,'correction_reason']='REVIEW_QC_TOPOLOGY_OR_OPPOSING_EXTERNAL'
    elif r.duplication_overlap_flag:
        R.loc[i,['reconciliation_status','correction_reason']]=[CONFLICT,'ARCHIVED_LOCUS_SUPPORT_BUT_DUPLICATION_FLAG']
    else:
        R.loc[i,['reconciliation_status','correction_reason']]=[DIRECT if direct else LOCUS,'EXACT_REPRESENTATIVE_EVIDENCE' if direct else 'SAME_CONFIRMED_TAXON_LOCUS_EVIDENCE']
assert R.loc[R.prior_reconciliation_status.eq(DIRECT),'reconciliation_status'].isin(SUP).all()
save(R,'revised_654_locus_classification.csv')
save(R[R.reconciliation_status.isin(SUP)],'revised_BTRC_supported_loci.csv')
save(R.groupby(['prior_reconciliation_status','reconciliation_status'],dropna=False).size().rename('loci').reset_index(),'locus_status_transitions.csv')
oldA=oldA.merge(R[['locus_group','reconciliation_status','correction_reason','locus_evidence_sources','locus_donor_accessions']],left_on='updated_locus_group',right_on='locus_group',suffixes=('_old','_revised'),validate='many_to_one')
assert len(oldA)==130 and oldA.locus_group.nunique()==105
save(oldA,'old_A_130_reclassified.csv')
# Original 897 memberships linked only by same locus and exact taxon.
M['prior_reconciliation_status']=M.reconciliation_status
M['reclassified_locus_support']=False
M['locus_evidence_sources']=''
li=M.link_status.eq('MAPPED_TO_RECONCILED_LOCUS')
j=M.loc[li,['tree_representative','locus_group','taxid']].merge(R[['candidate_id','locus_group','taxid','reconciliation_status','locus_evidence_sources']],left_on=['tree_representative','locus_group','taxid'],right_on=['candidate_id','locus_group','taxid'],how='left',validate='many_to_one')
assert j.reconciliation_status.notna().all()
M.loc[li,'reconciliation_status']=j.reconciliation_status.to_numpy()
M.loc[li,'locus_evidence_sources']=j.locus_evidence_sources.to_numpy()
M['reclassified_locus_support']=M.reconciliation_status.isin(SUP)
save(M,'revised_897_memberships.csv')
M['stable_link']=li&M.stable_preferred_trees.eq(True)&M.tree_representative.map(S.set_index('candidate_id').unchanged).eq(True)
model=M.groupby('sequence_key').agg(all_members_BTRC_supported=('reclassified_locus_support','all'),all_members_stable=('stable_link','all'),linked_memberships=('stable_link','sum'),memberships=('sequence_key','size'),supported_memberships=('reclassified_locus_support','sum'))
V['prior_exclusive_evidence']=V.exclusive_evidence
V=V.merge(model.reset_index(),on='sequence_key',validate='one_to_one',suffixes=('','_revised'))
pure=V.all_members_BTRC_supported&V.all_members_stable_revised&~V.reference_anchor&V.coverage_cohort.eq('PREVIOUS_LOCUS_LINKED')
assert pure[V.prior_exclusive_evidence.eq('PRIMARY_BTRC')].all()
V.loc[pure,'exclusive_evidence']='PRIMARY_BTRC'
save(V,'revised_455_model_classification.csv')
save(V.groupby(['prior_exclusive_evidence','exclusive_evidence']).size().rename('models').reset_index(),'model_status_transitions.csv')
G=G[~G.group.isin(['PRIMARY_BTRC','PRIMARY_BTRC_EXACT_LINK'])]
for name,mask in [('PRIMARY_BTRC',pure),('PRIMARY_BTRC_EXACT_LINK',pure&V.all_exact_full)]:
    G=pd.concat([G,V.loc[mask,['sequence_key','strict_mapping']].assign(group=name)],ignore_index=True)
save(G,'revised_group_assignments.csv')
# Reaggregate existing per-model 30-residue results, no new geometry.
Q=read('pocket30_properties/target_models_455_complete.csv').drop(columns='exclusive_evidence').merge(V[['sequence_key','exclusive_evidence']],on='sequence_key',validate='one_to_one')
save(Q,'revised_455_pocket30_properties.csv')
primary=G[G.group.isin(['PRIMARY_BTRC','PRIMARY_FBXW11'])&G.strict_mapping]
def stat(x):
    x=pd.to_numeric(x,errors='coerce').dropna()
    return dict(n=len(x),mean=x.mean(),median=x.median(),q1=x.quantile(.25),q3=x.quantile(.75))
rows=[]
for name,g in Q.merge(primary[['sequence_key','group']],on='sequence_key').groupby('group'):
    for met in ['identity_pct','chemical_class_pct','charge_class_pct','polarity_class_pct','aromatic_pct','hbond_donor_pct','hbond_acceptor_pct','hydropathy_KD_absdelta','residue_volume_A3_absdelta','fit30_RMSD_A_p70','free_Jaccard','free_volume_ratio','model_free_A3','SASA_ratio']:
        h=g[g.strict_structure_QC70] if met in ['free_Jaccard','free_volume_ratio','model_free_A3','SASA_ratio','fit30_RMSD_A_p70'] else g
        rows.append(dict(group=name,metric=met,**stat(h[met])))
save(pd.DataFrame(rows),'revised_primary_pocket30_summary.csv')
rows=[]
for (name,mode,metric),g in read('pocket30_properties/matched_properties_by_model.csv').merge(primary[['sequence_key','group']],on='sequence_key').groupby(['group','mode','metric']):
    rows.append(dict(group=name,mode=mode,metric=metric,target_mean=g.target.mean(),control_mean=g.controls_mean.mean(),**stat(g.delta)))
save(pd.DataFrame(rows),'revised_primary_matched_properties.csv')
print(R.reconciliation_status.value_counts().to_string())
print('OLD A:',oldA.groupby('reconciliation_status_revised').agg(records=('accession','size'),loci=('locus_group','nunique')).to_string())
print('MODELS:', V.groupby('exclusive_evidence').agg(models=('sequence_key','size'),strict=('strict_mapping','sum'),full30p70=('full30_p70','sum')).to_string())
print('SUPPORTED LOCI:',R[R.reconciliation_status.isin(SUP)].taxid.nunique(),'taxa')
# Complete 9,677 record ledger: locus-level status is context, not per-protein proof.
ledger=A.merge(R[['locus_group','candidate_id','reconciliation_status','locus_evidence_sources','correction_reason']],left_on='updated_locus_group',right_on='locus_group',how='left',suffixes=('','_tree'),validate='many_to_one')
ledger['own_verified_external_evidence']=ledger.candidate_id.isin(D.candidate_id)
ledger['classification_scope']=np.where(ledger.reconciliation_status.notna()&ledger.updated_locus_tier.eq('CONFIRMED'),'LOCUS_CONTEXT_ONLY','NOT_RECONCILED')
ledger.loc[ledger.classification_scope.eq('NOT_RECONCILED'),'reconciliation_status']='NOT_RECONCILED'
save(ledger[['candidate_id','accession','archived_taxid','archived_species','sequence_hash','identity_status','prior_domain_status','updated_locus_group','updated_locus_tier','candidate_id_tree','prior_OMA_classification','own_verified_external_evidence','classification_scope','reconciliation_status','locus_evidence_sources','correction_reason']],'revised_9677_record_ledger.csv')
assert len(ledger)==9677
