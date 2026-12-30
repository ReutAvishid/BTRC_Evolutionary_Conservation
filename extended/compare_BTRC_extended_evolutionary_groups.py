#!/usr/bin/env python3
"""Descriptive case-study comparison; orthology and anatomy never inferred from pocket similarity."""
from pathlib import Path
import argparse, hashlib, json, re, subprocess, tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio.Align import PairwiseAligner, substitution_matrices
from geometry_helpers import heavy,coords,pdb,clearance,transform
from analyze_BTRC_subpocket_conservation import detect,mask,unpack,overlap,map_full,aa_by_pos
from analyze_BTRC_pocket_geometry import makegrid,compare
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

def summarize(d,groups,metrics):
    rows=[]
    for group, q in d.groupby(groups,dropna=False,sort=False):
        group=group if isinstance(group,tuple) else (group,)
        for m in metrics:
            v=q[m].dropna()
            rows.append(dict(zip(groups,group))|dict(metric=m,n_total=len(q),n_valid=len(v),median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75),mean=v.mean(),minimum=v.min(),maximum=v.max()))
    return pd.DataFrame(rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=Path,default=Path(__file__).parent);ap.add_argument('--tmalign',required=True);ap.add_argument('--fpocket',required=True);a=ap.parse_args()
    S=a.base/'source'; O=a.base/'results'; O.mkdir(exist_ok=True); read=lambda n:pd.read_csv(S/(n+'.csv')); save=lambda d,n:d.to_csv(O/(n+'.csv'),index=False)
    t=read('TM_align_integrated_models');g=read('geometry_integrated_models');r=read('pocket_mapping_comparison');mem=read('representative_membership');orth=read('orthology_candidates');p=read('all_pocket_model_metrics');pa=read('paired_model_effects');chem=read('amino_acid_property_definitions').set_index('aa').chemical_class.to_dict()
    assert t.sequence_key.is_unique and g.sequence_key.is_unique and len(t)==455 and set(t.sequence_key)==set(g.sequence_key)==set(mem.sequence_key)
    assert len(r)==455*23 and not r.duplicated(['sequence_key','pdb_position']).any()
    # Keep original species memberships, not one representative label per identical protein.
    assert mem.taxid.notna().all(); assert not mem.duplicated().any()
    for k in 'ABCD':assert set(mem.loc[mem.study_group==k,'sequence_key'])==set(t.loc[t[k]==1,'sequence_key'])
    t['evolutionary_group']=np.select([t.D==1,t.C==1,t.A==1,t.B==1],['D_FBXW11_supported','C_unverified','AB_BTRC_supported','AB_BTRC_supported'],default='ERROR')
    assert not (t.evolutionary_group=='ERROR').any();assert not ((t.C+t.D>1)|((t.C+t.D>0)&(t.A+t.B>0))).any()
    t['orthology_label']=t.evolutionary_group.map({'AB_BTRC_supported':'BTRC_ortholog_supported_not_final','C_unverified':'unresolved_do_not_label_nonortholog','D_FBXW11_supported':'FBXW11_paralog_supported'})
    t['exclusive_group']=np.select([t.D==1,(t.C==1)&t.review_flag,t.C==1,t.A==1],['D_FBXW11','C_prior_RMSD_outliers','C_other','A_including_AB_overlap'],default='B_only')
    t['mapping_QC']=np.where(t.pocket_agree_n==23,'CORE_23_agree','REVIEW_mapping')
    t['anatomy_rule']=np.where(t.C==1,'REVIEW_provisional','INCLUDE_provisional')
    # Preserve all evidence for a hash: do not arbitrarily select one of many accession/taxid rows.
    oo=orth[orth.sequence_hash.isin(t.sequence_key)].copy()
    save(oo[['sequence_hash','accession','taxid','species','group','validation_status','orthology_verdict','ensembl_one2one','screen_status']],'orthology_evidence_all_source_records')
    ev=oo.groupby('sequence_hash').agg(evidence_records=('accession','size'),source_statuses=('validation_status',lambda x:';'.join(sorted(set(x.dropna())))),source_taxids=('taxid','nunique')).reset_index().rename(columns={'sequence_hash':'sequence_key'})
    t=t.merge(ev,on='sequence_key',validate='one_to_one')
    # Identical denominator for all 23 positions: missing sites are separately reported, identities are only among mapped sites.
    r['mapped']=r.struct_aa.isin(chem);r['identity']=np.where(r.mapped,r.ref_aa==r.struct_aa,np.nan);r['chemistry']=np.where(r.mapped,r.ref_aa.map(chem)==r.struct_aa.map(chem),np.nan)
    r['chemistry70']=r.chemistry.where(r.struct_plddt>=70);r['identity70']=r.identity.where(r.struct_plddt>=70)
    rm=r.groupby('sequence_key').agg(mapped_sites=('mapped','sum'),pocket_identity=('identity','mean'),pocket_chemistry=('chemistry','mean'),pocket_identity70=('identity70','mean'),pocket_chemistry70=('chemistry70','mean'),n70=('identity70','count')).reset_index()
    assert np.allclose(t.set_index('sequence_key').pocket_struct_identity.sort_index(),rm.set_index('sequence_key').pocket_identity.sort_index(),equal_nan=True)
    t=t.merge(rm,on='sequence_key',validate='one_to_one')
    cols=['free_Jaccard','free_volume_ratio','free_A3','fpocket_Druggability Score','fpocket_Volume','fpocket_eligible']
    t=t.merge(g[['sequence_key']+cols],on='sequence_key',validate='one_to_one')
    p=p[(p.spacing_A==.75)&p.ref_pocket.isin([1,5,11])].copy();assert len(p)==455*3
    for k in [1,5,11]:
        v=p[p.ref_pocket==k][['sequence_key','fixed_free_Jaccard','fixed_volume_ratio','lining_identity','lining_chemical_class','detected','volume_A3','druggability_score']]
        t=t.merge(v.rename(columns={col:f'P{k}_{col}' for col in v if col!='sequence_key'}),on='sequence_key',validate='one_to_one')
        q=pa[(pa.spacing_A==.75)&(pa.target_pocket==k)&(pa.metric=='fixed_free_Jaccard')]
        t=t.merge(q[['sequence_key','delta']].rename(columns={'delta':f'P{k}_vs_controls_delta'}),on='sequence_key',validate='one_to_one')
    metrics=['aligned_seq_identity','pocket_identity','pocket_chemistry','pocket_identity70','pocket_chemistry70','TM_reference','domain_RMSD_A','new_domainfit_pocket_RMSD_70_A','prior_local_pocket_RMSD70_A','free_Jaccard','free_volume_ratio','free_A3']+[f'P{k}_{m}' for k in [1,5,11] for m in ['fixed_free_Jaccard','fixed_volume_ratio','lining_identity','lining_chemical_class','detected','volume_A3','druggability_score','vs_controls_delta']]
    save(t,'integrated_455_models');save(summarize(t,['evolutionary_group'],metrics),'group_summary_all');save(summarize(t,['exclusive_group'],metrics),'group_summary_exclusive');save(summarize(t,['evolutionary_group','mapping_QC'],metrics),'group_summary_mapping_QC')
    save(summarize(t,['anatomy_rule'],metrics),'anatomy_comparison_confounded')
    save(summarize(t[t.C==1],['taxonomic_group'],metrics),'C_clade_summary')
    rr=r.merge(t[['sequence_key','evolutionary_group','exclusive_group','mapping_QC']],on='sequence_key',validate='many_to_one')
    save(rr,'residue_level_mapping_all');save(summarize(rr,['evolutionary_group','pdb_position'],['identity','chemistry','identity70','chemistry70','struct_domainfit_deviation_A']),'residue_group_summary')
    membership=mem.merge(t[['sequence_key','evolutionary_group','mapping_QC']+metrics],on='sequence_key',validate='many_to_one')
    # A/B membership overlap removed within species/group; identical sequences can occur in multiple species.
    membership=membership.drop_duplicates(['sequence_key','taxid','evolutionary_group']);save(membership,'species_model_membership')
    bysp=membership.groupby(['evolutionary_group','taxid'])[metrics].median().reset_index()
    counts=membership.groupby(['evolutionary_group','taxid']).agg(n_unique_model_keys=('sequence_key','nunique'),species=('species','first'),tax_group=('group','first')).reset_index()
    bysp=bysp.merge(counts,on=['evolutionary_group','taxid'],validate='one_to_one');save(bysp,'species_medians');save(summarize(bysp,['evolutionary_group'],metrics),'species_weighted_group_summary')
    ab=bysp[bysp.evolutionary_group=='AB_BTRC_supported'];d=bysp[bysp.evolutionary_group=='D_FBXW11_supported'];pair=ab.merge(d,on='taxid',suffixes=('_AB','_D'),validate='one_to_one')
    for m in metrics:pair[m+'_delta_D_minus_AB']=pair[m+'_D']-pair[m+'_AB']
    save(pair,'paired_species_AB_D');pair['comparison']='D_minus_AB';save(summarize(pair,['comparison'],[m+'_delta_D_minus_AB' for m in metrics]),'paired_species_summary')
    # External crystallographic controls. Primary chain A/B or D chosen in advance; alternate domain starts are sensitivity checks.
    ref=heavy((a.base/'cif/1P22.cif').read_bytes(),'A',True);ref=ref[ref.pos.between(222,569)].reset_index(drop=True)
    refaa=aa_by_pos(ref);sites=set(read('residue_mapping').pdb_position);pep=coords(read('reference_contact_peptide_atoms'));grid,dst,ind=makegrid(pep,.75,5);rc=clearance(grid,ref)
    R=read('reference_alpha_spheres');L=read('reference_lining_residues')
    refs={int(i):dict(mask=mask(q[['x','y','z']].to_numpy(),q.radius.to_numpy(),.75),res=set(L[L.ref_pocket==i].position)) for i,q in R.groupby('ref_pocket') if i in [1,5,11]}
    assert set(refs)=={1,5,11} and all(b['res'] for b in refs.values())
    for b in refs.values():b['g']=unpack(b['mask'])*.75;b['free']=clearance(b['g'],ref)>=1.4
    # Fbw7 author seq = UniProt+2000, Cdc4 author = UniProt. Outer bounds span propeller including last blade.
    setups=[('2OVR','B','FBXW7',2360,2707,'primary'),('2OVR','B','FBXW7',2370,2707,'crop_sensitivity'),('1NEX','D','Cdc4',365,744,'primary'),('1NEX','D','Cdc4',375,744,'crop_sensitivity'),('3SMR','A','WDR5',24,334,'primary'),('5GSA','A','EED',76,441,'primary')]
    rows=[];maps=[];local=[];candidates=[]
    for eid,ch,protein,lo,hi,variant in setups:
        rawc=(a.base/'cif'/f'{eid}.cif').read_bytes(); at=heavy(rawc,ch,True);at=at[at.pos.between(lo,hi)].reset_index(drop=True);ta=aa_by_pos(at)
        name=f'{eid}_{ch}_{variant}';print('external',name,len(ta),flush=True)
        with tempfile.TemporaryDirectory() as tmp:
            q=Path(tmp);pdb(q/'target.pdb',at[at.atom=='CA'].sort_values('pos'));pdb(q/'ref.pdb',ref[ref.atom=='CA'].sort_values('pos'))
            output=subprocess.run([a.tmalign,str(q/'target.pdb'),str(q/'ref.pdb'),'-m',str(q/'mat.txt')],capture_output=True,text=True,check=True);raw=output.stdout+'\n'+(q/'mat.txt').read_text()
        (O/(name+'_TMalign.txt')).write_text(raw); mp=map_full(raw,at,ref)
        # Independent sequence-based mapping (BLOSUM62), not treated as proof of homology for remote controls.
        aln=PairwiseAligner();aln.mode='global';aln.substitution_matrix=substitution_matrices.load('BLOSUM62');aln.open_gap_score=-10;aln.extend_gap_score=-.5
        rp=sorted(refaa);tp=sorted(ta);aa=aln.align(''.join(refaa[k] for k in rp),''.join(ta[k] for k in tp))[0]
        seqmp={rp[i]:tp[j] for (u,v),(w,z) in zip(*aa.aligned) for i,j in zip(range(u,v),range(w,z))}
        at[['x','y','z']]=transform(coords(at),raw);tc=at[at.atom=='CA'].set_index('pos');rrc=ref[ref.atom=='CA'].set_index('pos')
        dev=[];ident=[];cm=[];agree=0
        for s in sorted(sites):
            pos=mp.get(s);same=pos is not None and seqmp.get(s)==pos;agree+=same
            if pos is not None:
                distance=float(np.linalg.norm(tc.loc[pos,['x','y','z']].to_numpy(float)-rrc.loc[s,['x','y','z']].to_numpy(float)));dev.append(distance);ident.append(ta[pos]==refaa[s]);cm.append(chem[ta[pos]]==chem[refaa[s]])
            else:distance=np.nan
            maps.append(dict(structure=name,protein=protein,reference_position=s,reference_aa=refaa[s],TM_position=pos,TM_aa=ta.get(pos),sequence_position=seqmp.get(s),mapping_agreement=same,deviation_A=distance))
        tmvals=re.findall(r'TM-score=\s*([0-9.]+)',raw);rmsd=float(re.search(r'Aligned length=\s*\d+, RMSD=\s*([\d.]+)',raw)[1])
        dct=dict(structure=name,protein=protein,pdb=eid,chain=ch,variant=variant,crop_start=lo,crop_end=hi,n_CA=len(ta),n_aligned=len(mp),TM_reference=float(tmvals[1]),domain_RMSD_A=rmsd,aligned_seq_identity=np.mean([refaa[x]==ta[y] for x,y in mp.items()]),mapped_sites=len(dev),pocket_mapping_agree_n=agree,pocket_identity=np.mean(ident),pocket_chemistry=np.mean(cm),domainfit_pocket_RMSD_A=np.sqrt(np.mean(np.square(dev))),anatomy_rule='EXCLUDE_fungi' if protein=='Cdc4' else 'INCLUDE_human',interpretation='exploratory_geometry_not_verified_site_homology',orthology_label={'FBXW7':'distinct_FBXW7_paralog','Cdc4':'distinct_Cdc4_FBXW7_family_outgroup','WDR5':'distinct_WDR5_WD40_control','EED':'distinct_EED_WD40_control'}[protein])
        dct.update(compare(clearance(grid,at),rc,dst,ind,.75,4,1.4));rows.append(dct)
        pockets=detect(at,a.fpocket)
        for pk in pockets.values():pk['mask']=mask(pk['xyz'],pk['rad'],.75)
        for i,b in refs.items():
            new=clearance(b['g'],at)>=1.4;old=b['free'];J=(new&old).sum()/(new|old).sum();mapped={mp[s] for s in b['res'] if s in mp};cov=len(mapped)/len(b['res']);opts=[]
            for j,x in pockets.items():
                alpha,_,_=overlap(b['mask'],x['mask']);rec=len(mapped&x['res'])/len(mapped) if mapped else 0
                entry=dict(structure=name,protein=protein,ref_pocket=i,target_pocket=j,alpha_Jaccard=alpha,lining_recall=rec,mapping_coverage=cov,eligible=alpha>=.25 and rec>=.5 and cov>=.8,volume_A3=x['desc']['Volume'],druggability_score=x['desc']['Druggability Score']);opts.append(entry);candidates.append(entry)
            elig=[x for x in opts if x['eligible']];best=max(elig,key=lambda x:x['alpha_Jaccard']*x['lining_recall']) if elig else {}
            local.append(dict(structure=name,protein=protein,variant=variant,ref_pocket=i,fixed_free_Jaccard=J,fixed_volume_ratio=new.sum()/old.sum(),mapping_coverage=cov,detected=bool(best),**{k:best.get(k,np.nan) for k in ['target_pocket','alpha_Jaccard','lining_recall','volume_A3','druggability_score']}))
    assert len(local)==len(setups)*3 and len(candidates)>0
    ext=pd.DataFrame(rows);save(ext,'external_structural_comparison');save(pd.DataFrame(maps),'external_residue_mapping');save(pd.DataFrame(local),'external_subpocket_comparison');save(pd.DataFrame(candidates),'external_all_fpocket_candidates')
    groups=['AB_BTRC_supported','C_unverified','D_FBXW11_supported'];colors=['#357f99','#d99535','#7772aa'];labels=['BTRC supported (AB)','Unverified (C)','FBXW11 (D)']
    fig,axes=plt.subplots(2,3,figsize=(13,8));pl=[('aligned_seq_identity','WD40 aligned identity'),('pocket_identity','23-site identity (mapped)'),('pocket_chemistry','Chemical-class match'),('TM_reference','TM-score (reference)'),('free_Jaccard','Interface fixed-space Jaccard'),('P1_fixed_free_Jaccard','Pocket 1 fixed-space Jaccard')]
    for ax,(m,title) in zip(axes.flat,pl):
        bp=ax.boxplot([t.loc[t.evolutionary_group==k,m].dropna() for k in groups],tick_labels=['AB','C','D'],patch_artist=True,showfliers=True)
        for b,c in zip(bp['boxes'],colors):b.set_facecolor(c);b.set_alpha(.7)
        ax.set_title(title);ax.set_ylim(-.03,1.04);ax.grid(axis='y',alpha=.2)
    fig.suptitle('455 unique model sequences | groups are descriptive, not independent species');fig.tight_layout();fig.savefig(O/'evolutionary_group_comparison.png',dpi=180);plt.close(fig)
    prim=ext[ext.variant=='primary'];fig,axes=plt.subplots(1,3,figsize=(13,4.5))
    for ax,m,title in zip(axes,['TM_reference','pocket_identity','free_Jaccard'],['TM-score','Mapped residue identity','Fixed-space overlap']):
        med=[t[t.evolutionary_group==k][m].median() for k in groups];ax.bar(['AB','C','D']+prim.protein.tolist(),med+prim[m].tolist(),color=colors+['#9b9b9b']*len(prim));ax.tick_params(axis='x',rotation=45);ax.set_ylim(0,1.05);ax.set_title(title);ax.grid(axis='y',alpha=.2)
    fig.suptitle('Group medians vs individual experimental controls (exploratory spatial alignment)');fig.tight_layout();fig.savefig(O/'external_controls_comparison.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5));data=[t[t.exclusive_group==k].free_Jaccard for k in ['A_including_AB_overlap','B_only','C_other','C_prior_RMSD_outliers','D_FBXW11']];ax.boxplot(data,tick_labels=['A','B only','C other','C prior outliers','D'],showfliers=True);ax.set_ylabel('Fixed-space Jaccard');ax.grid(axis='y',alpha=.2);ax.set_title('C outliers retained, not reclassified as non-orthologs');fig.tight_layout();fig.savefig(O/'C_outlier_comparison.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4.6));m='P1_fixed_free_Jaccard_delta_D_minus_AB';ax.hist(pair[m].dropna(),bins=24,color='#7772aa');ax.axvline(0,color='black',ls='--');ax.set_xlabel('FBXW11 minus BTRC | per-taxon median Pocket 1 Jaccard');ax.set_ylabel('Taxa');ax.set_title(f'Same-taxon comparison (n={len(pair)}; not phylogenetically independent)');fig.tight_layout();fig.savefig(O/'paired_species_P1.png',dpi=180);plt.close(fig)
    qc={'unique_models':len(t),'groups':t.evolutionary_group.value_counts().to_dict(),'core_models':int((t.pocket_agree_n==23).sum()),'all_membership_rows':len(mem),'taxid_counts':bysp.groupby('evolutionary_group').size().to_dict(),'paired_taxids':len(pair),'taxonomy_review_models':int((t.anatomy_rule=='REVIEW_provisional').sum()),'external_primary':len(prim),'external_crop_sensitivity':len(ext)-len(prim),'excluded_original_models':0,'missing_prior_model_joins':0,'all_residue_rows':len(rr),'notes':'No new orthology claims; original groups and provisional taxonomy retained. External controls are individual experimental PDB structures, not an evolutionary sample. No inferential p-values.'}
    (O/'QC.json').write_text(json.dumps(qc,indent=2));print(json.dumps(qc,indent=2));print(prim[['protein','TM_reference','aligned_seq_identity','mapped_sites','pocket_mapping_agree_n','pocket_identity','pocket_chemistry','free_Jaccard']].to_string(index=False))
    manifest=[{'path':str(f.relative_to(a.base)),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in sorted(list(S.glob('*'))+list((a.base/'cif').glob('*')))];save(pd.DataFrame(manifest),'input_manifest')
if __name__=='__main__':main()
