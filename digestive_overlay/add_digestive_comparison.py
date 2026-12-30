"""Add anatomical comparison labels to completed conservation results; no rerun of sequence/structure computations."""
from pathlib import Path
import pandas as pd,numpy as np
P=Path('digestive_overlay')
def read(f):return pd.read_csv(f,low_memory=False)
v=read('distant_species/455_models_distance_screen.csv')
m=read('distant_species/897_memberships_distant_audit.csv')
c=read('pocket30_properties/matched_properties_by_model.csv')
g=read('pocket30_main/matched_geometry_by_model.csv')
n=m.groupby('sequence_key').agg(species=('species',lambda s:'; '.join(sorted(set(s)))),taxonomic_group=('taxonomic_group',lambda s:'; '.join(sorted(set(s)))),loci=('locus_group',lambda s:'; '.join(sorted(set(s.dropna().astype(str)))))).reset_index()
v=v.merge(n,on='sequence_key',validate='one_to_one',suffixes=('','_membership'))
v['research_group']=np.select([v.final_model_class.eq('CORE_BTRC'),v.final_model_class.eq('EXTENDED_BTRC_ONLY'),v.all_family,v.all_topology_family],['CORE_BTRC','EXTENDED_BTRC','EXTERNAL_FAMILY','TOPOLOGY_ONLY_FAMILY'],default='OUTSIDE_MAIN_COMPARISON')
v=v[v.strict_mapping&v.research_group.ne('OUTSIDE_MAIN_COMPARISON')].copy()
assert len(v)==123 and v.sequence_key.is_unique
v=v.merge(c[c['mode'].eq('DUAL_AGREE')&c.metric.eq('identity_pct')][['sequence_key','target','controls_mean','delta']].rename(columns={'target':'target_identity_pct','controls_mean':'control_identity_pct','delta':'identity_delta_pp'}),on='sequence_key',how='left',validate='one_to_one')
v=v.merge(g[g.spacing_A.eq(1)&g.threshold.eq(70)][['sequence_key','target_Jaccard','control_Jaccard','delta_Jaccard']],on='sequence_key',how='left',validate='one_to_one')
labels={'Ridgeia piscesae':('GUT_ABSENT_ADULT','ANATOMIC_COMPARISON_GUT_ABSENT','https://pubmed.ncbi.nlm.nih.gov/31197593/'),'Ciona savignyi':('COMPLETE_GUT_NO_DISTINCT_HEAD','ANATOMIC_COMPARISON_COMPLETE_GUT','https://www.ncbi.nlm.nih.gov/books/NBK586932/'),'Branchiostoma floridae':('COMPLETE_GUT','ANATOMIC_COMPARISON_COMPLETE_GUT','https://www.dacollege.org/uploads/stdmat/zoo-sem3-Pharynx-of-Branchiostoma.pdf'),'Holothuria leucospilota':('COMPLETE_GUT_NO_DISTINCT_HEAD','ANATOMIC_COMPARISON_COMPLETE_GUT','https://www.fao.org/4/i1918e/i1918e.pdf')}
v['digestive_state']=v.species.map({k:x[0] for k,x in labels.items()}).fillna('NOT_INDIVIDUALLY_ASSESSED')
v['anatomical_comparison']=v.species.map({k:x[1] for k,x in labels.items()}).fillna('NOT_ASSIGNED')
v['anatomy_source']=v.species.map({k:x[2] for k,x in labels.items()})
cols=['sequence_key','model_accession','species','taxonomic_group','loci','research_group','digestive_state','anatomical_comparison','anatomy_source','min_distance','max_distance','strict_mapping','strict_structure_QC70','identity_pct','chemical_class_pct','user30_RMSD','user30_free_volume_ratio','target_identity_pct','control_identity_pct','identity_delta_pp','target_Jaccard','control_Jaccard','delta_Jaccard']
v[cols].to_csv(P/'123_models_with_digestive_overlay.csv',index=False,encoding='utf-8-sig')
x=v[v.anatomical_comparison.ne('NOT_ASSIGNED')][cols]
assert len(x)==4
x.to_csv(P/'4_anatomical_comparison_models.csv',index=False,encoding='utf-8-sig')
print(x[['species','research_group','digestive_state','identity_pct','control_identity_pct','user30_RMSD']].to_string(index=False))
print(v.research_group.value_counts().to_string())
