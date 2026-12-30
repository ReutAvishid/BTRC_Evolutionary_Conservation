#!/usr/bin/env python3
"""Reuse existing MSA, TM-align, geometry and ConSurf. Fixed 30-site target and C1/C2/C3."""
from pathlib import Path
import zipfile,hashlib
import numpy as np,pandas as pd
O=Path('pocket30_properties')
def save(d,n):pd.DataFrame(d).to_csv(O/n,index=False,encoding='utf-8-sig')
def fasta(s):
 d={}
 for l in s.splitlines():
  if l.startswith('>'): k=l[1:].split()[0];assert k not in d;d[k]=''
  else:d[k]+=l.strip().upper()
 return d
def posmap(s,start):return {p:i for p,i in enumerate([i for i,a in enumerate(s) if a!='-'],start)}
def stat(v):
 v=pd.Series(v).dropna()
 return dict(n=len(v),mean=v.mean(),median=v.median(),q1=v.quantile(.25),q3=v.quantile(.75),min=v.min(),max=v.max())
R=pd.read_csv('pocket30_main/reference_regions.csv')
regions={r.region:[(int(x[1:]),x[0]) for x in r.residues.split(';')] for r in R.itertuples()}
assert list(regions)==['TARGET','C1','C2','C3'] and all(len(v)==30 for v in regions.values())
props=pd.read_csv('physchem/amino_acid_property_definitions.csv').set_index('aa')
cats=['chemical_class','charge_class','polarity_class','aromatic','hbond_donor','hbond_acceptor']
nums=['hydropathy_KD','residue_volume_A3']
coords=pd.read_csv('tmresults/reference_coordinate_index.csv').set_index('pdb_position')
cross=pd.read_csv('controlresults/full_reference_crossmap.csv').set_index('pdb_position')
ref_ca_keys=list(coords.index); ref_ca_seq=''.join(coords.aa)
z=zipfile.ZipFile('inputs/BTRC_orthology_results.zip')
msa=fasta(z.read('BTRC_orthology/WD40_alignment.fasta').decode())
reg=pd.read_csv(z.open('BTRC_orthology/region_audit.csv')).set_index('scan_id')
cand=pd.read_csv(z.open('BTRC_orthology/orthology_candidates.csv'),low_memory=False)
candgroups={k:g for k,g in cand.groupby('sequence_hash')}
a=pd.read_csv('tmresults/TM_align_all_models.csv')
prev=pd.read_csv('simonetta5_analysis/Simonetta_30_mapping_audit.csv').set_index(['sequence_key','pdb_position'])
refcols=posmap(msa['S000002'],int(reg.loc['S000002','start']))
refDcols=posmap(msa['S000004'],int(reg.loc['S000004','start']))
for rr in coords.itertuples():
 assert cross.loc[rr.Index,'BTRC_position']==rr.human_position
 c=refcols[rr.human_position];assert msa['S000002'][c]==rr.aa
 assert refDcols[cross.loc[rr.Index,'FBXW11_position']]==c
 assert msa['S000004'][c]==cross.loc[rr.Index,'FBXW11_aa']
rows=[]
for r in a.itertuples():
 key=r.sequence_key; gg=candgroups[key]
 assert gg.sequence.nunique()==gg.scan_id.nunique()==1
 full=gg.sequence.iloc[0];scan=gg.scan_id.iloc[0];s=msa[scan];start,end=int(reg.loc[scan,'start']),int(reg.loc[scan,'end'])
 assert hashlib.sha256(full.encode()).hexdigest()==key
 assert (start,end)==(r.domain_start,r.domain_end) and s.replace('-','')==full[start-1:end]
 assert r.target_CA_coverage==1 and r.target_CA_n==end-start+1
 raw=Path('tmresults/TM_align_raw',key+'.txt').read_text().splitlines();i=next(i for i,l in enumerate(raw) if 'denotes residue pairs' in l)
 ta,ra=raw[i+1].strip(),raw[i+3].strip();assert len(ta)==len(ra) and ta.replace('-','')==full[start-1:end] and ra.replace('-','')==ref_ca_seq
 tm={};ti=start;ri=0
 for x,y in zip(ta,ra):
  if x!='-' and y!='-':tm[ref_ca_keys[ri]]=ti
  ti+=x!='-';ri+=y!='-'
 assert len(tm)==r.aligned_n
 cm={i:p for p,i in posmap(s,start).items()}
 for region,sites in regions.items():
  for pp,aa in sites:
   assert coords.loc[pp,'aa']==aa
   col=refcols[coords.loc[pp,'human_position']];mpos=cm.get(col);ma=s[col];tpos=tm.get(pp);t=full[tpos-1] if tpos else '-'
   assert mpos is None or full[mpos-1]==ma
   agree=mpos is not None and mpos==tpos
   if region=='TARGET':
    v=prev.loc[key,pp];assert (pd.isna(v.msa_target_position) and mpos is None) or v.msa_target_position==mpos
    assert ((pd.isna(v.TM_target_position) and tpos is None) or v.TM_target_position==tpos) and v.msa_aa==ma and v.TM_aa==t
   row=dict(sequence_key=key,accession=r.accession,region=region,pdb_position=pp,label=aa+str(pp),ref_aa=aa,msa_aa=ma,TM_aa=t,msa_position=mpos,TM_position=tpos,mapping_agree=agree,msa_col=col+1)
   for method,nt in [('MSA',ma),('TM',t)]:
    if nt not in props.index:continue
    row[method+'_identity']=int(aa==nt)
    for c in cats:row[method+'_'+c]=int(props.loc[aa,c]==props.loc[nt,c])
    for n in nums:
     dd=props.loc[nt,n]-props.loc[aa,n];row[method+'_'+n+'_delta']=dd;row[method+'_'+n+'_absdelta']=abs(dd)
   rows.append(row)
d=pd.DataFrame(rows);assert len(d)==455*120;save(d,'all120_mapping_and_properties.csv')
groups=pd.read_csv('conservation_final/group_assignments.csv')
strictgroups=groups[groups.strict_mapping]
summary=[];pair=[];model=[]
for (key,region),v in d.groupby(['sequence_key','region']):
 for method in ['MSA','TM']:
  n=v[method+'_identity'].notna().sum();agree=v.mapping_agree.sum()
  row=dict(sequence_key=key,region=region,method=method,mapped_n=n,agreement_n=agree)
  for c in ['identity']+cats:row[c+'_pct']=v[method+'_'+c].mean()*100 if n==30 else np.nan
  for c in nums:
   for e in ['delta','absdelta']:row[c+'_'+e]=v[method+'_'+c+'_'+e].mean() if n==30 else np.nan
  model.append(row)
m=pd.DataFrame(model);save(m,'region_properties_by_model.csv')
metrics=[c+'_pct' for c in ['identity']+cats]+[c+'_'+e for c in nums for e in ['delta','absdelta']]
# strict all 120 sites vs independent sequence and structural sensitivity; no gaps.
for key,v in m.groupby('sequence_key'):
 for mode,mt in [('DUAL_AGREE','MSA'),('MSA_ONLY','MSA'),('TM_ONLY','TM')]:
  x=v[v.method==mt].set_index('region')
  if not (x.mapped_n==30).all() or (mode=='DUAL_AGREE' and not (x.agreement_n==30).all()):continue
  for met in metrics:
   t=x.loc['TARGET',met];b=x.drop('TARGET')[met]
   pair.append(dict(sequence_key=key,mode=mode,metric=met,target=t,controls_mean=b.mean(),C1=b.C1,C2=b.C2,C3=b.C3,delta=t-b.mean()))
p=pd.DataFrame(pair);save(p,'matched_properties_by_model.csv')
for (group,mode,met),v in p.merge(strictgroups,on='sequence_key').groupby(['group','mode','metric']):
 summary.append(dict(group=group,mode=mode,metric=met,target_mean=v.target.mean(),control_mean=v.controls_mean.mean(),target_median=v.target.median(),control_median=v.controls_mean.median(),positive_fraction=v.delta.gt(0).mean(),**{k:val for k,val in stat(v.delta).items()}))
save(summary,'matched_properties_summary.csv')
# Per-residue substitution and species-level audit; tabulate each group only over strict target mapping
v=d[(d.region=='TARGET')&d.mapping_agree&d.MSA_identity.notna()]
vv=v.merge(strictgroups,on='sequence_key')
per=[]
for (g,lab),x in vv.groupby(['group','label']):
 per.append(dict(group=g,label=lab,n=len(x),observed_counts=';'.join(f'{k}:{n}' for k,n in x.msa_aa.value_counts().items()),identity_pct=x.MSA_identity.mean()*100,**{c+'_pct':x['MSA_'+c].mean()*100 for c in cats},**{n+'_mean_absdelta':x['MSA_'+n+'_absdelta'].mean() for n in nums}))
save(per,'target_residue_summary.csv')
member=pd.read_csv('gene_species_reconciliation/structure_897_membership_reconciliation.csv')
mutation=v[v.MSA_identity==0].merge(member,on='sequence_key',how='left')
save(mutation,'target_substitutions_with_species.csv')
# Re-map historical ConSurf from previous full-domain runs in the reference coordinate map
cs=pd.read_csv('deliver/all_consurf_positions.csv')
csrows=[]
for ds,u in cs.groupby('dataset'):
 for area,sites in regions.items():
  for pp,aa in sites:
   q=cross.loc[pp]
   u0=u[(u.atom_chain=='A')&(u.atom_pos==pp)] if ds=='DB' else u[u.reference_position==(q.FBXW11_position if ds=='D' else q.BTRC_position)]
   expected=q.FBXW11_aa if ds=='D' else aa
   row=dict(dataset=ds,region=area,label=aa+str(pp),expected_query_aa=expected,status='unmapped')
   if len(u0)==1:
    x=u0.iloc[0];assert x.query_aa==expected,(ds,pp,x.query_aa,expected)
    if ds=='DB':assert x.atom_aa==aa
    row.update(status='mapped',grade=x.grade,low_confidence=x.low_confidence,score=x.score,msa_total=x.msa_total)
   elif len(u0)>1:raise ValueError((ds,pp,len(u0)))
   csrows.append(row)
c=pd.DataFrame(csrows);save(c,'historical_ConSurf_all120.csv')
csum=[]
for (ds,area),x in c.groupby(['dataset','region']):
 v=x[(x.status=='mapped')&(x.low_confidence==False)&x.grade.notna()]
 csum.append(dict(dataset=ds,region=area,sites=len(x),mapped=(x.status=='mapped').sum(),reliable=len(v),grade8_9=v.grade.ge(8).sum(),fraction_grade8_9=v.grade.ge(8).mean(),mean_grade=v.grade.mean(),median_grade=v.grade.median()))
save(csum,'historical_ConSurf_region_summary.csv')
# 455 unique-model table + 897 membership table, geometry from previous run (target of fixed ROI)
target=m[(m.region=='TARGET')&(m.method=='MSA')].drop(columns=['region','method'])
geo=pd.read_csv('pocket30_main/geometry_by_model_region.csv');geo=geo[(geo.region=='TARGET')&(geo.spacing_A==1)].drop(columns=['region','spacing_A'])
old=pd.read_csv('conservation_final/model_metrics_455.csv')[['sequence_key','model_accession','branch','exclusive_evidence','strict_mapping','fit30_RMSD_A_p70','domain_RMSD_A','TM_reference']]
t=old.merge(target,on='sequence_key',validate='one_to_one').merge(geo,on='sequence_key',validate='one_to_one')
save(t,'target_models_455.csv')
save(member.merge(t,on='sequence_key',validate='many_to_one',suffixes=('','_model')),'target_memberships_897.csv')
print(pd.DataFrame(summary).query("group in ['PRIMARY_BTRC','PRIMARY_FBXW11','AUGMENTED_BRANCH_BTRC','AUGMENTED_BRANCH_FBXW11'] and metric in ['identity_pct','chemical_class_pct','hydropathy_KD_absdelta','residue_volume_A3_absdelta']").to_string(index=False))
print('ConSurf',pd.DataFrame(csum).to_string(index=False))
