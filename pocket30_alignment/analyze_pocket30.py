from pathlib import Path
import collections, hashlib, html, json, zipfile
import pandas as pd

R=Path(__file__).resolve().parent.parent
O=Path(__file__).resolve().parent
labels='Y271 R285 G308 S309 L311 S325 A349 L351 H352 K365 R367 R390 A391 A392 N394 S407 G408 D409 R410 R431 G432 I433 A434 S448 D449 L472 R474 Y488 R521 F523'.split()
p=[int(x[1:]) for x in labels]; refseq=''.join(x[0] for x in labels)
AA=set('ACDEFGHIKLMNPQRSTVWY')
def fasta(s):
    d={}
    for l in s.splitlines():
        if l.startswith('>'): k=l[1:].split()[0]; assert k not in d; d[k]=''
        else: d[k]+=l.strip().upper()
    return d
def posmap(s,start):
    pos=start-1; m={}
    for i,a in enumerate(s):
        if a!='-': pos+=1; m[pos]=i
    return m
def colmap(s,start):return {i:p for p,i in posmap(s,start).items()}
z=zipfile.ZipFile(R/'inputs/BTRC_orthology_results.zip')
msa=fasta(z.read('BTRC_orthology/WD40_alignment.fasta').decode())
reg=pd.read_csv(z.open('BTRC_orthology/region_audit.csv')).set_index('scan_id')
cand=pd.read_csv(z.open('BTRC_orthology/orthology_candidates.csv'),low_memory=False)
models=pd.read_csv(R/'extended/results/integrated_455_models.csv')
leaves=pd.read_csv(R/'tree_delivery/BTRC_phylogenetic_leaf_annotations.csv')
cross=pd.read_csv(R/'controlresults/full_reference_crossmap.csv').set_index('pdb_position').loc[p]
coords=pd.read_csv(R/'tmresults/reference_coordinate_index.csv').set_index('pdb_position')
old=pd.read_csv(R/'tmresults/pocket_mapping_comparison.csv')
oldindex=old.set_index(['sequence_key','pdb_position'])
assert len(models)==455 and models.sequence_key.is_unique and models.status.eq('PASS').all()
assert set(models.sequence_key)==set(leaves.sequence_key)
assert len(set(map(len,msa.values())))==1
assert ''.join(cross.BTRC_aa)==''.join(coords.loc[p].aa)==refseq
assert list(cross.BTRC_position)==list(coords.loc[p].human_position)
ref=msa['S000002']; rs=int(reg.loc['S000002','start']); re=int(reg.loc['S000002','end'])
refcols=posmap(ref,rs); pc=[refcols[int(h)] for h in cross.BTRC_position]
rfull=cand.loc[cand.scan_id.eq('S000002'),'sequence'].drop_duplicates().item()
assert ref.replace('-','')==rfull[rs-1:re]
assert ''.join(ref[i] for i in pc)==refseq
dref=msa['S000004']; ds=int(reg.loc['S000004','start']); de=int(reg.loc['S000004','end'])
dfull=cand.loc[cand.scan_id.eq('S000004'),'sequence'].drop_duplicates().item()
assert dref.replace('-','')==dfull[ds-1:de]
assert [posmap(dref,ds)[int(h)] for h in cross.FBXW11_position]==pc
assert ''.join(dref[i] for i in pc)==''.join(cross.FBXW11_aa)
ref_ca_seq=''.join(coords.aa); ref_ca_keys=list(coords.index)
candgroups={k:g for k,g in cand.groupby('sequence_hash')}
leafgroups={k:g for k,g in leaves.groupby('sequence_key')}
rows=[]; details=[]; members=[]
for r in models.itertuples():
    key=r.sequence_key; g=candgroups[key]
    assert g.sequence.nunique()==g.scan_id.nunique()==1
    full=g.sequence.iloc[0]; scan=g.scan_id.iloc[0]; s=msa[scan]
    start,end=int(reg.loc[scan,'start']),int(reg.loc[scan,'end'])
    assert hashlib.sha256(full.encode()).hexdigest()==key
    assert (start,end)==(r.domain_start,r.domain_end)
    assert s.replace('-','')==full[start-1:end]
    assert r.target_CA_coverage==1 and r.target_CA_n==end-start+1
    # Exact CA coverage was verified against the CIF files in the original TM-align run.
    raw=(R/'tmresults/TM_align_raw'/f'{key}.txt').read_text().splitlines()
    i=next(i for i,l in enumerate(raw) if 'denotes residue pairs' in l)
    ta,ra=raw[i+1].strip(),raw[i+3].strip()
    assert len(ta)==len(ra) and ta.replace('-','')==full[start-1:end] and ra.replace('-','')==ref_ca_seq
    tm={}; ti=start; ri=0
    for a,b in zip(ta,ra):
        if a!='-' and b!='-':tm[ref_ca_keys[ri]]=ti
        ti+=a!='-'; ri+=b!='-'
    assert len(tm)==r.aligned_n
    cm=colmap(s,start); aletters=[]; stats=collections.Counter()
    group='+'.join(k for k in 'ABCD' if getattr(r,k))
    l=leafgroups[key]; names=l[l.representative_accession.eq(r.accession)]
    assert len(names)==1
    name=names.protein_name.iloc[0]; species=names.species.iloc[0]; taxonomy=names.group.iloc[0]
    assert pd.notna(species)
    for label,pp,col in zip(labels,p,pc):
        mpos=cm.get(col); ma=s[col]; tpos=tm.get(pp); aa=full[tpos-1] if tpos else '-'
        assert mpos is None or full[mpos-1]==ma
        if pp in old.pdb_position.values:
            v=oldindex.loc[key,pp]; assert (pd.isna(v.struct_position) and tpos is None) or tpos==v.struct_position
            assert (pd.isna(v.struct_aa) and tpos is None) or aa==v.struct_aa
        status='agree' if mpos is not None and mpos==tpos else ('both_unmapped' if mpos is None and tpos is None else 'review')
        stats[status]+=1
        typ='identical' if ma==label[0] else ('gap' if ma=='-' else ('unknown' if ma not in AA else 'substitution'))
        stats[typ]+=1; aletters.append(ma)
        details.append(dict(sequence_key=key,species=species,accession=r.accession,group=group,reference_label=label,pdb_position=pp,BTRC_position=int(cross.loc[pp,'BTRC_position']),FBXW11_position=int(cross.loc[pp,'FBXW11_position']),reference_aa=label[0],msa_column_1based=col+1,msa_target_position=mpos,msa_aa=ma,TM_target_position=tpos,TM_aa=aa,mapping_status=status,comparison=typ))
    row=dict(species=species,accession=r.accession,group=group,protein_name=name,taxonomic_group=taxonomy,scan_id=scan,**dict(zip(labels,aletters)),pocket_sequence=''.join(aletters),identical_of_30=stats['identical'],substitutions=stats['substitution'],gaps=stats['gap'],unknown=stats['unknown'],identity_pct_all30=round(stats['identical']/30*100,2),mapping_agree_of_30=stats['agree'],mapping_review=stats['review'],both_unmapped=stats['both_unmapped'],member_records=len(l),previous_mapping_QC=r.mapping_QC,sequence_key=key)
    rows.append(row)
    for lr in l.itertuples():
        members.append(dict(sequence_key=key,model_accession=r.accession,representative_accession=lr.representative_accession,species=lr.species,study_group=lr.study_group,protein_name=lr.protein_name,taxid=lr.taxid,pocket_sequence=row['pocket_sequence']))
x=pd.DataFrame(rows); x['group_sort']=x.group.map({'A':0,'A+B':1,'B':2,'C':3,'D':4}); x=x.sort_values(['group_sort','species','accession']).drop(columns='group_sort')
d=pd.DataFrame(details); assert len(d)==455*30
reference=dict(species='Homo sapiens (REFERENCE)',accession='Q9Y297 | 1P22:A',group='REFERENCE',protein_name='BTRC / beta-TrCP1',taxonomic_group='Vertebrata',scan_id='S000002',**dict(zip(labels,refseq)),pocket_sequence=refseq,identical_of_30=30,substitutions=0,gaps=0,unknown=0,identity_pct_all30=100,mapping_agree_of_30=30,mapping_review=0,both_unmapped=0)
out=pd.concat([pd.DataFrame([reference]),x],ignore_index=True)
out.to_csv(O/'BTRC_30_residue_alignment_455.csv',index=False,encoding='utf-8-sig')
d.to_csv(O/'BTRC_30_residue_mapping_audit.csv',index=False)
member_df=pd.DataFrame(members)
member_df.to_csv(O/'BTRC_model_species_membership.csv',index=False)
member_aln=member_df.copy()
member_aln[labels]=pd.DataFrame(member_aln.pocket_sequence.map(list).tolist(),index=member_aln.index)
member_aln=member_aln[['species','representative_accession','study_group','protein_name']+labels+['pocket_sequence','model_accession','sequence_key','taxid']]
member_ref=dict(species='Homo sapiens (REFERENCE)',representative_accession='Q9Y297 | 1P22:A',study_group='REFERENCE',protein_name='BTRC / beta-TrCP1',**dict(zip(labels,refseq)),pocket_sequence=refseq)
pd.concat([pd.DataFrame([member_ref]),member_aln.sort_values(['study_group','species','representative_accession'])],ignore_index=True).to_csv(O/'BTRC_30_residue_alignment_all_representatives.csv',index=False,encoding='utf-8-sig')
cross.assign(reference_label=labels,msa_column_1based=[i+1 for i in pc]).to_csv(O/'BTRC_reference_30_positions.csv')
def summary(g):
    return dict(models=len(g),complete_30_matches=int(g.identical_of_30.eq(30).sum()),identical=int(g.identical_of_30.sum()),substitutions=int(g.substitutions.sum()),gaps=int(g.gaps.sum()),unknown=int(g.unknown.sum()),identity_pct_all30=100*g.identical_of_30.sum()/(30*len(g)),models_with_mapping_review=int(g.mapping_review.gt(0).sum()),mapping_agree_sites=int(g.mapping_agree_of_30.sum()),mapping_review_sites=int(g.mapping_review.sum()),both_unmapped_sites=int(g.both_unmapped.sum()),unique_patterns=g.pocket_sequence.nunique())
summary_rows=[dict(group='ALL',**summary(x))]+[dict(group=k,**summary(g)) for k,g in x.groupby('group',sort=False)]
pd.DataFrame(summary_rows).to_csv(O/'BTRC_30_group_summary.csv',index=False)
res=[]
for label,g in d.groupby('reference_label',sort=False):
    res.append(dict(reference_label=label,**dict(collections.Counter(g.comparison)),agreement=int(g.mapping_status.eq('agree').sum()),review=int(g.mapping_status.eq('review').sum()),observed_AA_counts='; '.join(f'{k}:{v}' for k,v in g.msa_aa.value_counts().items())))
pd.DataFrame(res).fillna(0).to_csv(O/'BTRC_30_residue_summary.csv',index=False)
with open(O/'BTRC_30_residue_alignment_455.fasta','w') as f:
    f.write('>REFERENCE_1P22_A_Q9Y297 selected_noncontiguous_30_sites\n'+refseq+'\n')
    for t in x.itertuples():f.write(f'>{t.accession}|{t.scan_id}|{t.group}|{t.species.replace(" ","_")}\n{t.pocket_sequence}\n')
# Static HTML, reference always sticky; color by identity and outline structural disagreements.
lookup={(z.sequence_key,z.reference_label):z for z in d.itertuples()}
h=html.escape
parts=['''<!doctype html><html lang="he"><meta charset="utf-8"><title>β-TrCP | 30 residues — 455 models</title><style>
body{font-family:Arial,sans-serif;color:#163347;background:#f6f8fa;margin:24px}h1{font-size:25px}p{line-height:1.6}.controls{display:flex;gap:14px;align-items:center;margin:15px 0;flex-wrap:wrap}input,select{padding:8px;border:1px solid #9bafb9;background:#fff;font-size:14px;border-radius:5px}.scroll{overflow:auto;max-height:72vh;border:1px solid #b8c9d1;background:white}table{border-collapse:separate;border-spacing:0;font:13px Arial;white-space:nowrap}th,td{padding:6px 8px;border-bottom:1px solid #e6edf0;text-align:center}thead th{position:sticky;top:0;background:#ddebf0;height:24px;z-index:5}thead tr.reference th{top:37px;background:#c7e4df;height:24px;z-index:4;font-family:monospace}.species{text-align:left;min-width:195px;position:sticky;left:0;background:#f1f5f7;z-index:2}thead .species{z-index:8!important}.aa{font:bold 14px monospace;min-width:25px}.identical{background:#d8eee8}.substitution{background:#f7c9b9}.gap{background:#e4e7ea}.unknown{background:#f0e2ad}.review{box-shadow:inset 0 0 0 2px #8737a4}.legend span{display:inline-block;padding:5px 10px;margin:2px}.muted{color:#526779;font-size:13px}
</style><h1 dir="rtl">β-TrCP — השוואת 30 שיירי הכיס ב-455 מבנים</h1><p dir="rtl">העמודות לפי מספור 1P22:A; השורה הראשונה היא חלבון הייחוס. כל שורה אחרת מייצגת רצף מלא ייחודי עם מודל מבני. האותיות מתוך יישור WD40; מסגרת סגולה מציינת מיפוי שאינו מוסכם עם TM-align.</p>
<div class="legend" dir="rtl"><span class="identical">זהות</span><span class="substitution">החלפה</span><span class="gap">פער ביישור</span><span class="unknown">שייר לא ידוע</span><span class="review">מיפוי לבדיקה</span></div><div class="controls"><input id="q" placeholder="Search species / accession / scan ID"><select id="g"><option value="">All groups</option><option>A</option><option>A+B</option><option>B</option><option>C</option><option>D</option></select><label><input id="diff" type="checkbox"> Non-identical only</label><label><input id="review" type="checkbox"> Mapping review only</label><span id="n">455 / 455</span></div><div class="scroll"><table><thead><tr>''']
headers=['Species','Accession','Group','Scan ID']+labels+['Match /30','Mapping agree /30']
for j,v in enumerate(headers):parts.append(f'<th class="{"species" if j==0 else ""}">{h(v)}</th>')
parts.append('</tr><tr class="reference">')
for j,v in enumerate(['Homo sapiens (REFERENCE)','Q9Y297 / 1P22:A','REF','S000002']+list(refseq)+['30','30']):parts.append(f'<th class="{"species" if j==0 else ""}">{h(v)}</th>')
parts.append('</tr></thead><tbody>')
for r in x.to_dict('records'):
    parts.append(f'<tr data-group="{h(r["group"])}" data-diff="{int(r["identical_of_30"]!=30)}" data-review="{int(r["mapping_review"]>0)}">')
    for j,k in enumerate(['species','accession','group','scan_id']):parts.append(f'<td class="{"species" if j==0 else ""}">{h(str(r[k]))}</td>')
    for l in labels:
        a=lookup[r['sequence_key'],l]; cls=a.comparison+(' review' if a.mapping_status=='review' else '')
        tip=f'{l} | MSA: {a.msa_aa} @ {a.msa_target_position} | TM-align: {a.TM_aa} @ {a.TM_target_position}'
        parts.append(f'<td class="aa {cls}" title="{h(tip,quote=True)}">{h(a.msa_aa)}</td>')
    parts.append(f'<td>{r["identical_of_30"]}</td><td>{r["mapping_agree_of_30"]}</td></tr>')
parts.append('''</tbody></table></div><script>const rows=[...document.querySelectorAll("tbody tr")];function update(){let n=0;let q=document.querySelector("#q").value.toLowerCase(),g=document.querySelector("#g").value,df=document.querySelector("#diff").checked,rv=document.querySelector("#review").checked;for(const r of rows){let show=r.textContent.toLowerCase().includes(q)&&(!g||r.dataset.group===g)&&(!df||r.dataset.diff==="1")&&(!rv||r.dataset.review==="1");r.hidden=!show;n+=show}document.querySelector("#n").textContent=n+" / 455"}document.querySelectorAll("input,select").forEach(el=>el.addEventListener("input",update));</script></html>''')
(O/'BTRC_30_residue_alignment_455.html').write_text(''.join(parts),encoding='utf-8')
print(pd.DataFrame(summary_rows).to_string(index=False));print('Reference',refseq,'members',len(members),'species',x.species.nunique())
print(pd.DataFrame(res).to_string(index=False))
