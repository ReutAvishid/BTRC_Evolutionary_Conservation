#!/usr/bin/env python3
"""Paired comparison to reference-selected size/exposure controls. No phylogenetic p-values."""
import argparse, io, zipfile, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import SeqIO
from geometry_helpers import zread,table
TARGET=(1,5,11)
def read(p,n):return pd.read_csv(p/n)
def fasta(raw):return {r.id:str(r.seq) for r in SeqIO.parse(io.StringIO(raw.decode()),'fasta')}
def qmap(seq,start):
    p=start-1;out={}
    for i,a in enumerate(seq,1):
        if a!='-':p+=1;out[p]=(i,a)
    return out
def consurf(O,allref,tm,orth,con):
    R=table(tm,'reference_coordinate_index.csv');r=table(orth,'region_audit.csv').set_index('scan_id');c=table(orth,'orthology_candidates.csv');shared=fasta(zread(orth,'WD40_alignment.fasta'))
    A={}
    for q,acc in [('S000002','Q9Y297'),('S000004','Q9UKB1')]:
        rr=r.loc[q];seq=c.loc[(c.scan_id==q)&(c.accession==acc),'sequence'].iloc[0];assert shared[q].replace('-','')==seq[int(rr.start)-1:int(rr.end)]
        A[q]=qmap(shared[q],int(rr.start))
    rev={col:(p,a) for p,(col,a) in A['S000004'].items()}
    mp=[]
    for rr in R.itertuples():
        p=int(rr.human_position);col,aa=A['S000002'][p];assert aa==rr.aa
        d,da=rev.get(col,(None,None));mp.append(dict(pdb_position=rr.pdb_position,BTRC_position=p,BTRC_aa=aa,FBXW11_position=d,FBXW11_aa=da))
    mp=pd.DataFrame(mp);prev=table(con,'residue_mapping.csv');chk=mp.merge(prev,on='pdb_position',suffixes=('_new','_previous'))
    for a in ['BTRC_position','BTRC_aa','FBXW11_position','FBXW11_aa']:assert chk[a+'_new'].equals(chk[a+'_previous']) or (chk[a+'_new']==chk[a+'_previous']).all()
    mp.to_csv(O/'full_reference_crossmap.csv',index=False)
    old=table(con,'all_consurf_positions.csv');rows=[]
    for g in ['A','AB','ABC','D','DB']:
        d=old[old.dataset==g].copy()
        if g=='DB':
            d=d[d.atom_chain=='A']; assert d.atom_pos.is_unique
            d=mp.merge(d,left_on='pdb_position',right_on='atom_pos',suffixes=('','_old'))
            d=d[(d.BTRC_aa==d.atom_aa)&(d.BTRC_aa==d.query_aa)]
        else:
            pos='FBXW11_position' if g=='D' else 'BTRC_position';aa='FBXW11_aa' if g=='D' else 'BTRC_aa'
            assert d.reference_position.is_unique
            d=mp.merge(d,left_on=pos,right_on='reference_position',suffixes=('','_old'))
            assert (d[aa]==d.query_aa).all()
        for q in allref.itertuples():
            v=d[d.pdb_position==q.position]
            row=dict(dataset=g,ref_pocket=q.ref_pocket,pdb_position=q.position,BTRC_aa=q.aa,is_contact=q.is_contact)
            if len(v):
                assert len(v)==1
                r=v.iloc[0];row.update(grade=r.grade,score=r.score,low_confidence=r.low_confidence,alignment_identity=r.identity,occupancy=r.occupancy)
            rows.append(row)
    d=pd.DataFrame(rows);d.to_csv(O/'consurf_lining_scores.csv',index=False)
    sums=[]
    for (g,p),q in d.groupby(['dataset','ref_pocket']):
        h=q[q.grade.notna()&(q.low_confidence==False)]
        sums.append(dict(dataset=g,ref_pocket=p,n_lining=len(q),n_mapped=q.grade.notna().sum(),n_reliable=len(h),median_grade=h.grade.median(),fraction_grade_8_9=(h.grade>=8).mean(),median_score=h.score.median(),median_alignment_identity=h.alignment_identity.median()))
    s=pd.DataFrame(sums);s.to_csv(O/'consurf_pocket_summary.csv',index=False)
    return s
def best_matches(c,expected):
    # Independent per reference: same thresholds for targets and controls, no global assignment competition.
    rows=[]
    for level,j,r in [('lenient',.15,.35),('primary',.25,.50),('strict',.35,.65)]:
        q=c[(c.alpha_Jaccard>=j)&(c.lining_recall>=r)&(c.mapping_coverage>=.8)].copy()
        q=q.sort_values(['sequence_key','ref_pocket','score','target_pocket'],ascending=[True,True,False,True]).drop_duplicates(['sequence_key','ref_pocket'])
        q=expected.merge(q,on=['sequence_key','ref_pocket'],how='left',validate='one_to_one')
        q['detected']=q.target_pocket.notna().astype(int);q['threshold']=level;rows.append(q)
    return pd.concat(rows,ignore_index=True)
def grouper(d):
    out={g:d[d[g]==1] for g in 'ABCD'}
    out.update(ALL=d,CORE421=d[d.pocket_agree_n==23],REVIEW34=d[d.pocket_agree_n!=23],C_outlier=d[(d.C==1)&(d.review_flag==True)],C_other=d[(d.C==1)&(d.review_flag==False)])
    return out
def describe(d,metric):
    d=d[d[metric].notna()].copy()
    if d.empty:return dict(n=0,n_species=0,n_clades=0,median=np.nan,mean=np.nan,q25=np.nan,q75=np.nan,positive_fraction=np.nan,species_median=np.nan,clade_equal_median=np.nan)
    sp=d.groupby(['taxonomic_group','species'],dropna=False)[metric].median().reset_index()
    cl=sp.groupby('taxonomic_group',dropna=False)[metric].median()
    return dict(n=len(d),n_species=len(sp),n_clades=len(cl),median=d[metric].median(),mean=d[metric].mean(),q25=d[metric].quantile(.25),q75=d[metric].quantile(.75),positive_fraction=(d[metric]>0).mean(),species_median=sp[metric].median(),clade_equal_median=cl.median())
def main():
    ap=argparse.ArgumentParser()
    for s in ['control','targets','tm','orthology','consurf']:ap.add_argument('--'+s,type=Path,required=True)
    a=ap.parse_args();O=a.control;T=a.targets
    selection=read(O,'reference_control_selection.csv');pairs=selection[selection.selected].copy()
    psets={i:pairs[pairs.target_pocket==i].control_pocket.tolist() for i in TARGET}
    s=table(a.tm,'TM_align_integrated_models.csv');meta=['sequence_key','accession','species','taxonomic_group','A','B','C','D','pocket_agree_n','review_flag']
    assert len(s)==455 and s.sequence_key.is_unique
    audit=read(O,'run_audit.csv');assert len(audit)==455
    c=pd.concat([read(O,'all_candidate_pairs.csv'),read(T,'all_candidate_pairs.csv')],ignore_index=True);assert not c.duplicated(['sequence_key','ref_pocket','target_pocket']).any()
    allref=pd.concat([read(O,'reference_lining_residues.csv'),read(T,'reference_lining_residues.csv')],ignore_index=True);ref=pd.concat([read(O,'reference_subpockets.csv'),read(T,'reference_subpockets.csv')],ignore_index=True);ref.to_csv(O/'all_reference_pockets.csv',index=False)
    assert set(allref.ref_pocket)==set(pairs.control_pocket)|set(TARGET)
    cs=consurf(O,allref,a.tm,a.orthology,a.consurf)
    f=pd.concat([read(O,'fixed_local_geometry.csv'),read(T,'fixed_local_geometry.csv')],ignore_index=True)
    assert not f.duplicated(['sequence_key','ref_pocket','spacing_A']).any()
    expected=f[f.spacing_A==.75][['sequence_key','ref_pocket']]
    b=best_matches(c,expected)
    b=b.merge(s[meta],on='sequence_key',validate='many_to_one');b.to_csv(O/'independent_matches_all_pockets.csv',index=False)
    # Check whether two reference pockets chose the same target pocket, recorded rather than suppressed.
    q=b[(b.threshold=='primary')&(b.detected==1)];dup=q[q.duplicated(['sequence_key','target_pocket'],keep=False)]
    dup.to_csv(O/'shared_candidate_audit.csv',index=False)
    bf=b[b.threshold=='primary'][['sequence_key','ref_pocket','detected','druggability_score','alpha_Jaccard','volume_A3','fpocket_SASA_A2']]
    f=f.merge(bf,on=['sequence_key','ref_pocket'],validate='many_to_one')
    f['volume_closeness']=-abs(np.log(f.fixed_volume_ratio.replace(0,np.nan))) # larger is closer to reference
    f.to_csv(O/'all_pocket_model_metrics.csv',index=False)
    fields=['fixed_free_Jaccard','volume_closeness','lining_identity','lining_chemical_class','detected','druggability_score','alpha_Jaccard']
    metrics=[]
    for g,z in grouper(f[f.spacing_A==.75]).items():
        for i,q in z.groupby('ref_pocket'):
            row=dict(group=g,ref_pocket=i,n_models=len(q),n_detected=int(q.detected.sum()))
            for k in fields:
                row[k+'_median']=q[k].median();row[k+'_n']=q[k].notna().sum()
            row['detected_fraction']=q.detected.mean();row['fixed_volume_ratio_median']=q.fixed_volume_ratio.median();metrics.append(row)
    pd.DataFrame(metrics).to_csv(O/'all_pocket_group_summary.csv',index=False)
    effects=[];paired=[]
    for h in [.75,1.0]:
        ff=f[f.spacing_A==h]
        for i,controls in psets.items():
            tar=ff[ff.ref_pocket==i].set_index('sequence_key');ctl=ff[ff.ref_pocket.isin(controls)]
            for k in fields:
                # All 3 controls required; ligandability and match-geometry are conditional; report n.
                wide=ctl.pivot(index='sequence_key',columns='ref_pocket',values=k).reindex(columns=controls)
                valid=wide.notna().all(axis=1)
                avg=wide.mean(axis=1,skipna=False)
                t=tar.join(avg.rename('control_mean')).join(valid.rename('valid')).copy()
                t['target']=t[k];t['delta']=t.target-t.control_mean
                t['target_pocket']=i;t['metric']=k;t['spacing_A']=h
                t['all_lining_QC']=tar.mapping_coverage.ge(.8)&tar.lining_plddt_ge70_fraction.ge(.8)
                cov=ctl.assign(qc=(ctl.mapping_coverage>=.8)&(ctl.lining_plddt_ge70_fraction>=.8)).pivot(index='sequence_key',columns='ref_pocket',values='qc').reindex(columns=controls)
                t['all_lining_QC'] &= cov.fillna(False).all(axis=1)
                for g,z in grouper(t).items():
                    for flag in [False,True]:
                        q=z[z.all_lining_QC] if flag else z
                        de=describe(q,'delta');effects.append(dict(group=g,target_pocket=i,metric=k,spacing_A=h,lining_QC_required=flag,target_median=q.loc[q.delta.notna(),'target'].median(),control_mean_median=q.loc[q.delta.notna(),'control_mean'].median(),**de))
                paired.append(t.reset_index()[meta+['target_pocket','metric','spacing_A','target','control_mean','delta','all_lining_QC']])
    E=pd.DataFrame(effects);E.to_csv(O/'paired_effect_summary.csv',index=False);P=pd.concat(paired,ignore_index=True);P.to_csv(O/'paired_model_effects.csv',index=False)
    # Single-control comparisons and leave-one-out sensitivity on CORE; no p-values.
    one=[]
    primary=f[(f.spacing_A==.75)&(f.pocket_agree_n==23)]
    for i,ctl in psets.items():
        t=primary[primary.ref_pocket==i].set_index('sequence_key')
        for j in ctl:
            u=primary[primary.ref_pocket==j].set_index('sequence_key')
            for k in fields:
                z=t[[*meta[1:],k]].copy();z['delta']=t[k]-u[k];one.append(dict(target_pocket=i,control_pocket=j,metric=k,target_median=t[k].median(),control_median=u[k].median(),**describe(z,'delta')))
    pd.DataFrame(one).to_csv(O/'single_control_sensitivity.csv',index=False)
    # Detection thresholds, including unmatched as zero, paired target minus mean controls.
    det=[]
    for (g,z) in grouper(b).items():
        for lev,q in z.groupby('threshold'):
            for i,ctl in psets.items():
                w=q[q.ref_pocket.isin([i]+ctl)].pivot(index='sequence_key',columns='ref_pocket',values='detected').reindex(columns=[i]+ctl).dropna()
                det.append(dict(group=g,threshold=lev,target_pocket=i,n=len(w),target_rate=w[i].mean(),control_rate=w[ctl].mean(axis=1).mean(),difference=(w[i]-w[ctl].mean(axis=1)).mean()))
    de=pd.DataFrame(det);de.to_csv(O/'detection_threshold_comparison.csv',index=False)
    # ConSurf grade scales are within run; targets vs controls same run only; no pseudo-replication across residues.
    cc=[]
    for g,q in cs.groupby('dataset'):
        for i,ctl in psets.items():
            t=q[q.ref_pocket==i].iloc[0];u=q[q.ref_pocket.isin(ctl)]
            for k in ['median_grade','fraction_grade_8_9','median_alignment_identity']:
                cc.append(dict(dataset=g,target_pocket=i,metric=k,target=t[k],control_mean=u[k].mean() if u[k].notna().all() else np.nan,delta=t[k]-u[k].mean() if u[k].notna().all() else np.nan,target_n_reliable=t.n_reliable,control_n_reliable=int(u.n_reliable.sum())))
    CC=pd.DataFrame(cc);CC.to_csv(O/'consurf_matched_control_summary.csv',index=False)
    # Figures: paired primary CORE effects plus ConSurf and detection sensitivity, not inference.
    x=np.arange(3); core=E[(E.group=='CORE421')&(E.spacing_A==.75)&(~E.lining_QC_required)]
    fig,axes=plt.subplots(1,3,figsize=(12,4))
    for ax,k,lab in zip(axes,['fixed_free_Jaccard','lining_identity','lining_chemical_class'],['Fixed geometry Jaccard','Lining identity','Chemical class']):
        q=core[core.metric==k].set_index('target_pocket').loc[list(TARGET)];ax.bar(x-.18,q.target_median,.34,label='Target');ax.bar(x+.18,q.control_mean_median,.34,label='Matched controls');ax.set_xticks(x,[f'P{i}' for i in TARGET]);ax.set_ylim(0,1.05);ax.set_title(lab)
    axes[0].legend();fig.tight_layout();fig.savefig(O/'CORE_target_control_geometry_chemistry.png',dpi=180);plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,i in zip(axs,TARGET):
        q=de[(de.group=='CORE421')&(de.target_pocket==i)].set_index('threshold').loc[['lenient','primary','strict']]
        ax.bar(x-.18,q.target_rate,.34,label='Target');ax.bar(x+.18,q.control_rate,.34,label='Controls');ax.set_xticks(x,['Lenient','Primary','Strict'],rotation=20);ax.set_title(f'Pocket {i}');ax.set_ylim(0,1.05)
    axs[0].set_ylabel('Detection fraction');axs[0].legend();fig.tight_layout();fig.savefig(O/'matched_detection_sensitivity.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4.8));gs=['A','AB','ABC','D','DB'];xx=np.arange(len(gs))
    for j,i in enumerate(TARGET):
        q=CC[(CC.metric=='median_grade')&(CC.target_pocket==i)].set_index('dataset').loc[gs];ax.bar(xx+(j-1)*.25,q.delta,.24,label=f'Pocket {i}')
    ax.axhline(0,color='black',lw=.8);ax.set_xticks(xx,gs);ax.set_ylabel('Target median grade - mean of control medians');ax.legend();fig.tight_layout();fig.savefig(O/'consurf_target_control.png',dpi=180);plt.close(fig)
    # Each clade is displayed equally; no formal phylogenetic significance claim.
    pp=P[(P.spacing_A==.75)&(P.metric=='fixed_free_Jaccard')&(P.pocket_agree_n==23)]
    cl=pp.groupby(['target_pocket','taxonomic_group','species']).delta.median().reset_index().groupby(['target_pocket','taxonomic_group']).delta.agg(['median','size']).reset_index();cl.to_csv(O/'clade_geometry_effects.csv',index=False)
    fig,ax=plt.subplots(figsize=(10,5));w=cl.pivot(index='taxonomic_group',columns='target_pocket',values='median'); im=ax.imshow(w.T,aspect='auto',cmap='coolwarm',vmin=-.3,vmax=.3);ax.set_xticks(np.arange(len(w)),w.index,rotation=55,ha='right');ax.set_yticks(np.arange(3),[f'P{i}' for i in TARGET]);fig.colorbar(im,ax=ax,label='Median paired Jaccard difference');fig.tight_layout();fig.savefig(O/'clade_geometry_effects.png',dpi=180);plt.close(fig)
    qc=dict(n_expected=455,n_control_pass=int((audit.status=='PASS').sum()),n_control_failed=int((audit.status!='PASS').sum()),n_reference_controls=len(set(pairs.control_pocket)),n_reference_targets=3,n_model_pocket_rows=len(expected),n_shared_candidate_rows=len(dup),input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [a.tm,a.orthology,a.consurf]})
    (O/'integration_QC.json').write_text(json.dumps(qc,indent=2));print(qc);print(core[['target_pocket','metric','n','target_median','control_mean_median','median','species_median','clade_equal_median']].to_string(index=False));print(CC.to_string(index=False))
if __name__=='__main__':main()
