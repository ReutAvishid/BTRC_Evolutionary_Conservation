"""Reference sensitivity for FBXW11: same MSA-homologous sites, compare to human FBXW11."""
import pandas as pd,numpy as np
from pathlib import Path
O=Path('pocket30_properties')
p=pd.read_csv('physchem/amino_acid_property_definitions.csv').set_index('aa')
d=pd.read_csv(O/'all120_mapping_and_properties.csv')
cross=pd.read_csv('controlresults/full_reference_crossmap.csv').set_index('pdb_position')
d['FBXW11_aa']=d.pdb_position.map(cross.FBXW11_aa)
g=pd.read_csv('conservation_final/group_assignments.csv');g=g[g.strict_mapping&g.group.isin(['PRIMARY_FBXW11','AUGMENTED_BRANCH_FBXW11'])]
x=d.merge(g,on='sequence_key')
# Only complete dual-agreement models
n=x.groupby(['group','sequence_key']).mapping_agree.sum();ok=n[n==120].reset_index()[['group','sequence_key']]
x=x.merge(ok,on=['group','sequence_key'])
for cat in ['identity','chemical_class','charge_class','polarity_class','aromatic','hbond_donor','hbond_acceptor']:
 x[cat]=x.msa_aa.eq(x.FBXW11_aa) if cat=='identity' else x.msa_aa.map(p[cat]).eq(x.FBXW11_aa.map(p[cat]))
 x[cat]=x[cat]*100
for c in ['hydropathy_KD','residue_volume_A3']:x[c+'_absdelta']=(x.msa_aa.map(p[c])-x.FBXW11_aa.map(p[c])).abs()
metrics=['identity','chemical_class','charge_class','polarity_class','aromatic','hbond_donor','hbond_acceptor','hydropathy_KD_absdelta','residue_volume_A3_absdelta']
m=x.groupby(['group','sequence_key','region'])[metrics].mean().reset_index()
rows=[]
for (group,key),v in m.groupby(['group','sequence_key']):
 v=v.set_index('region')[metrics];t=v.loc['TARGET'];b=v.drop('TARGET').mean()
 for met in metrics:rows.append(dict(group=group,sequence_key=key,metric=met,target=t[met],control_mean=b[met],delta=t[met]-b[met]))
r=pd.DataFrame(rows);r.to_csv(O/'FBXW11_reference_matched_by_model.csv',index=False)
s=r.groupby(['group','metric']).agg(n=('delta','size'),target_mean=('target','mean'),control_mean=('control_mean','mean'),target_median=('target','median'),control_median=('control_mean','median'),delta_median=('delta','median')).reset_index();s.to_csv(O/'FBXW11_reference_sensitivity_summary.csv',index=False)
ref=d[['region','pdb_position','ref_aa','FBXW11_aa']].drop_duplicates();ref['identical']=ref.ref_aa.eq(ref.FBXW11_aa);ref.to_csv(O/'human_BTRC_FBXW11_region_reference_comparison.csv',index=False)
print(s.to_string(index=False));print(ref.groupby('region').identical.agg(['sum','count']))
