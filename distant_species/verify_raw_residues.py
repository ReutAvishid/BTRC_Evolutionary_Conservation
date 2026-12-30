"""Independently read original model CIF C-alpha amino-acid identities at the existing TM mapping coordinates."""
import pandas as pd,zipfile,io
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Data.PDBData import protein_letters_3to1
P='distant_species/'
s=pd.read_csv(P+'52_topology_family_model_summary.csv')
a=pd.read_csv('pocket30_alignment/BTRC_30_residue_mapping_audit.csv')
a=a[a.sequence_key.isin(s.sequence_key)]
assert len(a)==52*30
out=[]
with zipfile.ZipFile('inputs/BTRC_downloaded_structures_V2_results(1).zip') as z:
 for key,x in a.groupby('sequence_key'):
    d=MMCIF2Dict(io.StringIO(z.read('structures/'+key+'.cif').decode()))
    names=['label_atom_id','auth_asym_id','label_seq_id','label_comp_id','B_iso_or_equiv','pdbx_PDB_model_num','label_alt_id']
    ca={}
    for atom,chain,pos,aa,b,model,alt in zip(*(d['_atom_site.'+n] for n in names)):
      if atom=='CA' and chain=='A' and model=='1' and alt in ['.','?','A']:
       ca[int(pos)]=(protein_letters_3to1.get(aa,'X'),float(b))
    for r in x.itertuples():
      p=int(r.TM_target_position);actual,b=ca[p]
      out.append(dict(sequence_key=key,accession=r.accession,label=r.reference_label,position=p,reference_aa=r.reference_aa,msa_aa=r.msa_aa,TM_aa=r.TM_aa,raw_structure_aa=actual,pLDDT=b,agree=actual==r.TM_aa==r.msa_aa==r.reference_aa))
o=pd.DataFrame(out);o.to_csv(P+'raw_CIF_1560_residue_QC.csv',index=False,encoding='utf-8-sig')
assert o.agree.all() and (o.pLDDT>=70).all()
print('raw rows',len(o),'all sequence agreements',o.agree.sum(),'>=90',sum(o.pLDDT>=90))
