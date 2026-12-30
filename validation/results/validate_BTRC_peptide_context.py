"""Sensitivity: receptor-only vs receptor+experimental peptide, both without NRX.
SEP treated as ATOM, retaining experimental phosphate coordinates. No relaxation."""
import argparse, shutil
from pathlib import Path
import pandas as pd, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import analyze_BTRC_subpocket_conservation as sub
from validate_BTRC_experimental_ligand_sites import ligand_instances,cavity_ligand,contacts,ENTRIES
from geometry_helpers import heavy,coords,transform
def chain_pdb(path,at):
    with open(path,'w') as f:
        for i,r in enumerate(at.itertuples(),1):
            nm=f" {r.atom:<3}" if len(r.atom)<4 and len(r.el)==1 else f"{r.atom:<4}"
            f.write(f"ATOM  {i:5d} {nm:4s} {r.aa3:3s} {r.chain}{r.pos:4d}    {r.x:8.3f}{r.y:8.3f}{r.z:8.3f}  1.00{r.b:6.2f}          {r.el:>2s}\n")
        f.write('TER\nEND\n')
def main():
    p=argparse.ArgumentParser();p.add_argument('--cif',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--fpocket',required=True);a=p.parse_args()
    sub.pdb=chain_pdb;exe=str(Path(a.fpocket).resolve()) if Path(a.fpocket).is_file() else shutil.which(a.fpocket)
    ref=heavy((a.cif/'1P22.cif').read_bytes(),'A',True);ref=ref[ref.pos.between(222,569)]
    rows=[];candidates=[]
    for eid in ['6M90','6M91','6M92','6M93']:
        prot,cond,ch,comp=ENTRIES[eid];path=a.cif/(eid+'.cif');d=MMCIF2Dict(str(path));raw=(a.out/(eid+'_A_TMalign.txt')).read_text()
        # use sequence-resolved crop from main stage's TM-align mapping (independent of ligand).
        at=heavy(path.read_bytes(),'A',True);ra=ref[ref.atom=='CA'].sort_values('pos')
        # infer crop from target alignment string by searching observed CA sequence; unique exact substring
        lines=raw.splitlines();i=next(i for i,l in enumerate(lines) if 'denotes residue pairs' in l);t=lines[i+1].replace('-','')
        ca=at[at.atom=='CA'].sort_values('pos');from Bio.SeqUtils import seq1
        s=''.join(seq1(x) for x in ca.aa3);j=s.index(t);assert s.count(t)==1
        at=at[at.pos.between(ca.pos.iloc[j],ca.pos.iloc[j+len(t)-1])].copy();at['chain']='A';at[['x','y','z']]=transform(coords(at),raw)
        pep=heavy(path.read_bytes(),'C',True,True);pep['chain']='C';pep[['x','y','z']]=transform(coords(pep),raw)
        assert not set(pep.pos)&set(at.pos)
        combined=pd.concat([at,pep],ignore_index=True)
        pockets=sub.detect(combined,exe)
        for (pos,label),arr in ligand_instances(d,'A',comp):
            lig=transform(arr[:,1:],raw);ct=contacts(combined,lig);pct=contacts(pep,lig)
            if not pct:continue
            opts=[]
            for j,b in pockets.items():
                r=dict(ligand_key=f'{eid}_A_{comp}_{pos}',pocket_id=j,n_complex_contacts=len(ct),n_peptide_contacts=len(pct),**cavity_ligand(b,lig,ct));opts.append(r);candidates.append(r)
            b=max([x for x in opts if x['eligible']],key=lambda x:x['score'],default=None)
            r=dict(ligand_key=f'{eid}_A_{comp}_{pos}',detected=b is not None,n_pockets=len(pockets))
            if b:r.update(b)
            rows.append(r)
        print(eid,len(pockets),flush=True)
    pd.DataFrame(rows).to_csv(a.out/'peptide_context_ligand_validation.csv',index=False);pd.DataFrame(candidates).to_csv(a.out/'peptide_context_all_candidates.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':main()
