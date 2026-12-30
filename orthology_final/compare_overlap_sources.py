"""Inspect the four source-confounded pairs using frozen full sequences and database records."""
import pandas as pd,json,glob
from Bio import SeqIO,Align
B=pd.read_csv('orthology_final/overlap_locus_pairs.csv').drop_duplicates(['candidate_side_id','human_side_id'])
A=pd.read_csv('targeted_locus_followup/BTRC_9677_updated_locus_audit.csv',low_memory=False).set_index('candidate_id')
seq={r.id.split('|')[0]:str(r.seq) for r in SeqIO.parse('targeted_locus_followup/proposed_confirmed_representatives.fasta','fasta')}
al=Align.PairwiseAligner();al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-5;al.extend_gap_score=-.5
N={}
for f in glob.glob('all_locus_mapping/gene_cache/ncbi*'):
 j=json.load(open(f));N.update({k:v for k,v in j.get('result',{}).items() if isinstance(v,dict)})
G=json.load(open('targeted_locus_followup/cache/ensembl_parent_gene_lookup.json'))
decisions={
'BTRC_00303':('SAME_BTRC_CROSSREF_DIFFERENT_HYBRID_ASSEMBLIES','NCBI-side records carry the same archived Ensembl gene ENSBIXG00000012371; Angus/Brahman alternate assembly, not independent locus proof.'),
'BTRC_02617':('SAME_REGION_NEAR_EXACT_BRAHMAN_COORDINATES','Ensembl and NCBI chr26 negative-strand interval endpoints differ by 9 and 62 bases (1-based); source assembly bridge plausible.'),
'BTRC_02599':('OLD_ASSEMBLY_COORDINATE_MATCH_LIKELY','NCBI location history matches old Ensembl interval within 287 bases; scaffold accession bridge not independently verified. Archived accession is mouse, but ferret sequence recovered via exact Ensembl protein.'),
'BTRC_02618':('UNRESOLVED_CROSS_ASSEMBLY','Old Ensembl BTRC gene projection versus NCBI BTRC; distinct scaffolds, no assembly coordinate bridge, and lower full-sequence identity. Cannot prove same locus or duplication.')}
out=[]
for r in B.itertuples():
 x,y=seq[r.candidate_side_id],seq[r.human_side_id];z=al.align(x,y)[0].counts();a=A.loc[r.candidate_side_id];b=A.loc[r.human_side_id];label,note=decisions[r.candidate_side_id];ncbi=str(b.current_ncbi_gene_ids).split(';')[0]
 out.append(dict(taxid=r.overlap_taxid,species=r.overlap_species,candidate_side_id=r.candidate_side_id,human_side_id=r.human_side_id,candidate_side_locus=r.candidate_side_locus,human_side_locus=r.human_side_locus,first_protein=a.followup_resolved_protein_id if pd.notna(a.followup_resolved_protein_id) else a.accession,second_protein=b.accession,first_length=len(x),second_length=len(y),aligned_residues=z.identities+z.mismatches,identity_pct=100*z.identities/(z.identities+z.mismatches),first_coverage=100*(z.identities+z.mismatches)/len(x),second_coverage=100*(z.identities+z.mismatches)/len(y),first_source_coord=a.followup_source_coordinates,second_source_coord=b.ncbi_reference_coordinates_1based,second_raw_Ensembl=b.raw_ensembl_gene_ids,NCBI_location_history=json.dumps(N.get(ncbi,{}).get('locationhist',[])),Ensembl_gene_metadata=json.dumps(G.get(str(a.followup_source_locus),{})),assessment=label,note=note))
pd.DataFrame(out).to_csv('orthology_final/overlap_source_adjudication.csv',index=False,encoding='utf-8-sig')
