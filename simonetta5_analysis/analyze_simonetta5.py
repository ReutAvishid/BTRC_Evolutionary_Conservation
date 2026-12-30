from pathlib import Path
import pandas as pd
import numpy as np
import html
import json
import zipfile
from collections import Counter
R=Path(__file__).resolve().parent.parent
O=Path(__file__).resolve().parent
P=R/'pocket30_alignment'
src=pd.read_csv(P/'BTRC_30_residue_alignment_455.csv')
d=pd.read_csv(P/'BTRC_30_residue_mapping_audit.csv')
r=pd.read_csv(P/'BTRC_reference_30_positions.csv')
c=pd.read_csv(R/'deliver/all_consurf_positions.csv')
qc=pd.read_csv(R/'deliver/alignment_QC.csv')
labels=r.reference_label.tolist()
five=['R410','R431','G432','A434','L472']; rest=[s for s in labels if s not in five]
sets={'Simonetta_5':five,'All_30':labels,'Other_25':rest}
assert len(src)==456 and src.iloc[0].group=='REFERENCE' and len(d)==455*30 and not d.duplicated(['sequence_key','reference_label']).any()
x=src.iloc[1:].copy();assert x.sequence_key.nunique()==455 and set(x.sequence_key)==set(d.sequence_key) and set(labels)==set(d.reference_label)
assert all(src.iloc[0][p]==p[0] for p in labels)
assert (d.reference_aa==d.reference_label.str[0]).all()
assert (d.groupby('sequence_key').size()==30).all()
agree_counts=d.groupby('sequence_key').mapping_status.apply(lambda s:s.eq('agree').sum())
core=set(agree_counts[agree_counts.eq(30)].index);assert len(core)==421
assert all(x.set_index('sequence_key')[p].sort_index().equals(d[d.reference_label.eq(p)].set_index('sequence_key').msa_aa.sort_index()) for p in labels)
d['site_set']=np.where(d.reference_label.isin(five),'Simonetta_5','Other_25')
d['exact']=d.comparison.eq('identical')
d['core421']=d.sequence_key.isin(core)
d['tm_exact']=d.TM_aa.eq(d.reference_aa)
def stats(z, nsites):
    N=z.sequence_key.nunique(); den=len(z); ok=z.exact.sum()
    complete=z.groupby('sequence_key').exact.sum().eq(nsites).sum()
    agreed=z.mapping_status.eq('agree')
    ag_n=agreed.sum(); ag_match=z.loc[agreed,'exact'].sum()
    assert den==N*nsites
    return dict(models=N,sites=nsites,site_model_pairs=den,identical=int(ok),substitutions=int(z.comparison.eq('substitution').sum()),gaps=int(z.comparison.eq('gap').sum()),unknown=int(z.comparison.eq('unknown').sum()),identity_pct=100*ok/den,complete_match_models=int(complete),complete_match_pct=100*complete/N,all_positions_agree_models=int(z.groupby('sequence_key').mapping_status.apply(lambda v:v.eq('agree').all()).sum()),mapping_review_sites=int(z.mapping_status.eq('review').sum()),both_unmapped_sites=int(z.mapping_status.eq('both_unmapped').sum()),agreed_sites=int(ag_n),identity_pct_agreed_sites=100*ag_match/ag_n if ag_n else np.nan)
summary=[]; residue=[]
for cohort,dd in [('ALL455',d),('CORE421',d[d.core421])]:
    for group,z in [('ALL',dd)]+list(dd.groupby('group',sort=False)):
        for k,s in sets.items():
            summary.append(dict(cohort=cohort,group=group,site_set=k,**stats(z[z.reference_label.isin(s)],len(s))))
        for p in labels:
            zz=z[z.reference_label.eq(p)]
            residue.append(dict(cohort=cohort,group=group,residue=p,site_set='Simonetta_5' if p in five else 'Other_25',**stats(zz,1),observed_counts='; '.join(f'{aa}:{n}' for aa,n in zz.msa_aa.value_counts().items())))
S=pd.DataFrame(summary); RS=pd.DataFrame(residue)
S.to_csv(O/'Simonetta_5_vs_30_group_summary.csv',index=False); RS.to_csv(O/'Simonetta_residue_summary.csv',index=False)
# Independent mapping sensitivity: only agreed position pairs (not arbitrary sequence identity filtering).
# Existing ConSurf scores are remapped from full sequence positions, not old 23-site selection.
cs=[]
for dataset in ['A','AB','ABC','D','DB']:
    sub=c[c.dataset.eq(dataset)]
    assert len(sub)>0
    for v in r.itertuples():
        if dataset=='DB':
            q=sub[sub.atom_chain.eq('A') & sub.atom_pos.eq(v.pdb_position)]
        else:
            pos=v.FBXW11_position if dataset=='D' else v.BTRC_position
            q=sub[sub.reference_position.eq(pos)]
        assert len(q)==1,(dataset,v.reference_label,len(q))
        a=q.iloc[0]; expected=v.FBXW11_aa if dataset=='D' else v.BTRC_aa
        assert a.query_aa==expected and expected==v.BTRC_aa
        if dataset=='DB':assert a.atom_aa==expected
        cs.append(dict(dataset=dataset,reference_label=v.reference_label,site_set='Simonetta_5' if v.reference_label in five else 'Other_25',pdb_position=v.pdb_position,BTRC_position=v.BTRC_position,FBXW11_position=v.FBXW11_position,query_aa=a.query_aa,grade=int(a.grade),score=a.score,low_confidence=bool(a.low_confidence),confidence_interval=a.confidence_interval,msa_identity=a.identity,msa_occupancy=a.occupancy,msa_total=int(a.msa_total)))
C=pd.DataFrame(cs); C.to_csv(O/'Simonetta_ConSurf_residue_scores.csv',index=False)
csum=[]
for ds,z in C.groupby('dataset',sort=False):
    for k,sites in sets.items():
        s=z[z.reference_label.isin(sites)]; hi=s[~s.low_confidence]
        csum.append(dict(dataset=ds,site_set=k,n_sequences=int(s.msa_total.iloc[0]),sites=len(s),grade_8_9=int(s.grade.ge(8).sum()),mean_grade=s.grade.mean(),median_grade=s.grade.median(),low_confidence=int(s.low_confidence.sum()),reliable_sites=len(hi),reliable_grade_8_9=int(hi.grade.ge(8).sum()),reliable_mean_grade=hi.grade.mean(),reliable_median_grade=hi.grade.median()))
CS=pd.DataFrame(csum);CS.to_csv(O/'Simonetta_ConSurf_summary.csv',index=False)
# Alignment table: one row each model, reference row first.
out=src[['species','accession','group','scan_id']+five].copy()
for label,ls in sets.items():
    out[label+'_matches']=(src[ls]==[p[0] for p in ls]).sum(axis=1)
    out[label+'_identity_pct']=(100*out[label+'_matches']/len(ls)).round(4)
out['Simonetta_5_sequence']=src[five].agg(''.join,axis=1)
for label,ls in sets.items():
    ac=d[d.reference_label.isin(ls)].groupby('sequence_key').mapping_status.apply(lambda s:s.eq('agree').sum())
    out[label+'_mapping_agree']=src.sequence_key.map(ac);out.loc[0,label+'_mapping_agree']=len(ls)
out['CORE421']=src.sequence_key.isin(core);out.loc[0,'CORE421']=True
out['sequence_key']=src.sequence_key
assert out.Simonetta_5_matches.iloc[1:].sum()==d[d.site_set.eq('Simonetta_5')].exact.sum()
out.to_csv(O/'Simonetta_5_alignment_455.csv',index=False,encoding='utf-8-sig')
d.to_csv(O/'Simonetta_30_mapping_audit.csv',index=False)
with open(O/'Simonetta_5_alignment_455.fasta','w') as f:
    f.write('>REFERENCE_1P22_A_Q9Y297\n'+''.join(p[0] for p in five)+'\n')
    for q in out.iloc[1:].itertuples():f.write(f'>{q.accession}|{q.scan_id}|{q.group}|{q.species.replace(" ","_")}\n{q.Simonetta_5_sequence}\n')
print(S[(S.group=='ALL')].to_string(index=False))
print(CS.to_string(index=False))
print(RS[(RS.group=='ALL')&(RS.cohort=='ALL455')&RS.residue.isin(five)][['residue','identical','substitutions','gaps','identity_pct','mapping_review_sites','identity_pct_agreed_sites','observed_counts']].to_string(index=False))
# compact HTML report
h=html.escape
def fmt(v):return f'{v:.2f}'
G=['ALL','A','A+B','B','C','D']
names={'Simonetta_5':'5 — Simonetta','All_30':'30 — כלל הכיס','Other_25':'25 — יתר השיירים'}
colors={'Simonetta_5':'#176d68','All_30':'#587caa','Other_25':'#a26b40'}
def table_row(vals,tag='td'):return '<tr>'+''.join(f'<{tag}>{v}</{tag}>' for v in vals)+'</tr>'
p=['''<!doctype html><html lang="he" dir="rtl"><meta charset="utf-8"><title>β-TrCP | Simonetta: 5 vs 30</title><style>
*{box-sizing:border-box}body{font-family:Arial,sans-serif;color:#193747;background:#f5f8f9;margin:0;line-height:1.6}.page{max-width:1440px;margin:auto;padding:24px}h1{font-size:30px;line-height:1.25;margin:0 0 12px}h2{margin:30px 0 12px;font-size:23px}h3{font-size:17px}section{background:white;border:1px solid #d6e1e5;border-radius:10px;padding:20px;margin:14px 0}.small{color:#526a75;font-size:14px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:10px}.metric{background:#eef5f4;border-radius:8px;padding:12px}.metric strong{font-size:27px;color:#176d68;display:block}.scroll{overflow:auto;max-height:68vh;border:1px solid #d8e3e7}table{border-collapse:separate;border-spacing:0;width:100%;font-size:14px;white-space:nowrap}td,th{padding:7px 10px;text-align:center;border-bottom:1px solid #e3ebee}th{background:#e5eef1;font-weight:700}thead th{position:sticky;top:0;z-index:3}thead .ref th{top:37px;background:#cee8e1;z-index:2}.name{text-align:left;position:sticky;left:0;background:#f0f5f6;z-index:1}thead .name{z-index:4}.aa{font-family:monospace;font-weight:bold;font-size:16px}.match{background:#d8eee8}.sub{background:#f7c9b9}.gap{background:#e4e7ea}.unknown{background:#f0e2ad}.review{box-shadow:inset 0 0 0 2px #8d3aaf}.low{box-shadow:inset 0 0 0 2px #8d3aaf}.legend{display:flex;gap:8px;flex-wrap:wrap}.legend span{padding:4px 8px;border-radius:4px}.controls{display:flex;gap:12px;align-items:center;flex-wrap:wrap;margin:15px 0}input,select{padding:7px;font-size:14px;border:1px solid #a2b5bf;border-radius:5px;background:#fff}.bars{display:grid;grid-template-columns:90px 1fr;gap:8px;align-items:center;direction:ltr}.barline{display:flex;align-items:center;gap:8px;height:22px}.barbg{background:#eef1f2;flex:1;height:12px;border-radius:3px;overflow:hidden}.fill{height:100%}.barval{font-size:13px;min-width:64px;text-align:right}.chip{display:inline-block;background:#d8eee8;padding:3px 9px;margin:3px;color:#174e48;font-weight:bold;border-radius:4px}.note{background:#fff8e9;border-right:4px solid #d1a352;padding:12px}.mono{font-family:monospace;direction:ltr}.grade{font-weight:bold}.ltr{direction:ltr}a{color:#176d68}@media(max-width:600px){.page{padding:10px}section{padding:12px}}
</style><div class="page"><h1>β-TrCP — שימור אבולוציוני של 5 שיירי Simonetta</h1><p>השוואה ל־30 שיירי הכיס שהוגדרו ידנית ול־25 השיירים הנותרים, במאגר הקיים של 455 מודלים ייחודיים. המספור מתייחס ל־1P22:A.</p>''']
ss=S.query("cohort=='ALL455' and group=='ALL'").set_index('site_set')
p.append('<div class="grid">'+''.join(f'<div class="metric">{names[k]}<strong>{fmt(ss.loc[k,"identity_pct"])}%</strong><span>{int(ss.loc[k,"complete_match_models"])} / 455 התאמה מלאה</span></div>' for k in sets)+'</div>')
p.append('<section><h2>1. הגדרת השיירים</h2><div dir="ltr">'+''.join(f'<span class="chip">{p0}</span>' for p0 in five)+'</div><p>חמשת השיירים מתוארים ב-Simonetta et al. (2019) באינטראקציה עם NRX-1933: A434/L472 מרכיבים את הצד של β-TrCP בכיס ההידרופובי; G432 יוצר קשר מימן דרך שלד החלבון; R410/R431 סמוכים לקבוצה האניונית ו-R431 מקיים אינטראקציה עם הטבעת הארומטית. זו תת-קבוצה של 30, לא אתר קישור עצמאי. מקור: <a href="https://doi.org/10.1038/s41467-019-09358-9">Simonetta et al., Nature Communications (2019), Fig. 2, PDB 6M93</a>.</p></section>')
p.append('<section><h2>2. זהות רצפית לפי קבוצה</h2><div class="legend">'+''.join(f'<span style="background:{colors[k]};color:white">{names[k]}</span>' for k in sets)+'</div><div class="bars">')
for g in G:
    p.append(f'<b>{g}</b><div>')
    for k in sets:
        val=S.query("cohort=='ALL455' and group==@g and site_set==@k").identity_pct.item()
        p.append(f'<div class="barline"><div class="barbg"><div class="fill" style="width:{val}%;background:{colors[k]}"></div></div><b class="barval">{fmt(val)}%</b></div>')
    p.append('</div>')
p.append('</div><p class="small">אחוזים מכלל זוגות שייר–מודל (פערים ואי-ידועים במכנה). A+B נספרת פעם אחת; C מועמדים ללא אורתולוגיה ודאית; D פרלוג FBXW11.</p>')
for cohort in ['ALL455','CORE421']:
    p.append(f'<h3>{cohort} — '+('כל המודלים' if cohort=='ALL455' else 'מיפוי רצפי ומבני מסכים בכל 30 השיירים')+'</h3><div class="scroll"><table dir="ltr"><thead>')
    p.append(table_row(['Group','N','Set','Identical / total','Identity','Full match models','Mapping review sites','Agreed-only identity'],'th')+'</thead><tbody>')
    for g in G:
        for k in sets:
            zz=S.query("cohort==@cohort and group==@g and site_set==@k")
            if zz.empty:continue
            q=zz.iloc[0]
            p.append(table_row([g,q.models,k,f'{q.identical}/{q.site_model_pairs}',fmt(q.identity_pct)+'%',f'{q.complete_match_models}/{q.models}',q.mapping_review_sites,fmt(q.identity_pct_agreed_sites)+'%']))
    p.append('</tbody></table></div>')
p.append('</section>')
p.append('<section><h2>3. שימור ברמת השייר — 5 שיירי Simonetta</h2><div class="scroll"><table dir="ltr"><thead>'+table_row(['Residue','Identical / 455','Identity','Substitutions','Gaps','Mapping review','Agreed-only identity','AA counts'],'th')+'</thead><tbody>')
z=RS.query("cohort=='ALL455' and group=='ALL'").set_index('residue')
for k in five:
    q=z.loc[k];p.append(table_row([k,f'{q.identical}/455',fmt(q.identity_pct)+'%',q.substitutions,q.gaps,q.mapping_review_sites,fmt(q.identity_pct_agreed_sites)+'%',h(q.observed_counts)]))
p.append('</tbody></table></div></section>')
p.append('<section><h2>4. ConSurf — ניתוח המבוסס על עץ אבולוציוני</h2><p>מיפוי כל 30 השיירים לדירוגים המקוריים של חמש ההרצות (לא חושב ConSurf מחדש). A/AB/ABC לקבוצות מצטברות; D ל-FBXW11; DB מאגר מקורי של 1P22:A. דירוגים 8–9 מוגדרים כגבוהים; מסגרת סגולה היא ביטחון נמוך. הדרגות יחסיות לכל הרצה ואין להשוותן כציון מוחלט בין עצים.</p><div class="scroll"><table dir="ltr"><thead>'+table_row(['Dataset','N sequences']+five,'th')+'</thead><tbody>')
gradecolors=['#9ed6e4','#bee6e9','#dceef0','#eef4f5','#ffffff','#f0e2e5','#d9b0c2','#b56d95','#863c73']
for ds in ['A','AB','ABC','D','DB']:
    q=C[C.dataset.eq(ds)].set_index('reference_label'); p.append(f'<tr><td>{ds}</td><td>{q.msa_total.iloc[0]}</td>')
    for k in five:
        v=q.loc[k];p.append(f'<td class="grade {"low" if v.low_confidence else ""}" style="background:{gradecolors[v.grade-1]};color:{"white" if v.grade>=8 else "#173747"}" title="score {v.score}; low confidence {v.low_confidence}">{v.grade}</td>')
    p.append('</tr>')
p.append('</tbody></table></div><h3>השוואה בתוך כל הרצה</h3><div class="scroll"><table dir="ltr"><thead>'+table_row(['Dataset','Set','Grades 8–9','Mean grade','Low confidence','High grades / reliable','Mean reliable grade'],'th')+'</thead><tbody>')
for q in CS.itertuples():p.append(table_row([q.dataset,q.site_set,f'{q.grade_8_9}/{q.sites}',fmt(q.mean_grade),q.low_confidence,f'{q.reliable_grade_8_9}/{q.reliable_sites}',fmt(q.reliable_mean_grade)]))
p.append('</tbody></table></div></section>')
p.append('<section><h2>5. יישור 5 השיירים — כל 455 המודלים</h2><p>השורה העליונה היא חלבון הייחוס. שאר השורות כוללות מין, מזהה, קבוצה, אותיות 5 השיירים והתאמה ל-5, 30 ו-25. מסגרת סגולה: אי-הסכמה במיפוי לאותו שייר; פער אינו בהכרח מחיקה ביולוגית.</p><div class="legend"><span class="match">זהות</span><span class="sub">החלפה</span><span class="gap">פער</span><span class="review">מיפוי לבדיקה</span></div><div class="controls" dir="ltr"><input id="q" placeholder="Search species / accession"><select id="g"><option value="">All groups</option>'+''.join(f'<option>{k}</option>' for k in G[1:])+'</select><label><input id="diff" type="checkbox">5 not fully identical</label><label><input id="review" type="checkbox">5 mapping review</label><span id="count">455 / 455</span></div>')
p.append('<div class="scroll"><table dir="ltr"><thead>'+table_row(['Species','Accession','Group','Scan ID']+five+['Match /5','Match /30','Match /25','Map agree /5'],'th')+'<tr class="ref"><th class="name">Homo sapiens (REFERENCE)</th><th>Q9Y297 / 1P22:A</th><th>REF</th><th>S000002</th>'+''.join(f'<th>{k[0]}</th>' for k in five)+'<th>5</th><th>30</th><th>25</th><th>5</th></tr></thead><tbody>')
look=d.set_index(['sequence_key','reference_label'])
for q in out.iloc[1:].to_dict('records'):
    vals=[h(str(q[k])) for k in ['species','accession','group','scan_id']]
    rv=any(look.loc[(q['sequence_key'],k),'mapping_status']=='review' for k in five)
    p.append(f'<tr data-group="{h(q["group"])}" data-diff="{int(q["Simonetta_5_matches"]!=5)}" data-review="{int(rv)}"><td class="name">{vals[0]}</td>'+''.join(f'<td>{v}</td>' for v in vals[1:]))
    for k in five:
        v=look.loc[(q['sequence_key'],k)];cls={'identical':'match','substitution':'sub','gap':'gap','unknown':'unknown'}[v.comparison]; cls+= ' review' if v.mapping_status=='review' else ''
        p.append(f'<td class="aa {cls}" title="{h(str(v.mapping_status))}; MSA {v.msa_target_position}; TM {v.TM_target_position}">{h(str(v.msa_aa))}</td>')
    p.append(''.join(f'<td>{int(q[k])}</td>' for k in ['Simonetta_5_matches','All_30_matches','Other_25_matches','Simonetta_5_mapping_agree'])+'</tr>')
p.append('</tbody></table></div></section>')
coret=S.query("cohort=='CORE421' and group=='ALL'").set_index('site_set')
diff=ss.loc['Simonetta_5','identity_pct']-ss.loc['Other_25','identity_pct']
cdiff=coret.loc['Simonetta_5','identity_pct']-coret.loc['Other_25','identity_pct']
p.append(f'<section><h2>6. מסקנות ומגבלות</h2><p>הפרש הזהות של 5 לעומת 25: <b>{diff:+.2f} נקודות אחוז</b> בכלל המאגר, וב-CORE421: <b>{cdiff:+.2f} נקודות אחוז</b>. ההשוואה ל-30 חופפת, ולכן 25 השיירים הם קבוצת התייחסות לא חופפת. זו אינה קבוצת ביקורת מותאמת או בלתי תלויה, ואין לפרש את ההבדל כמבחן מובהקות. הרצפים קרובים אבולוציונית ואינם דגימות עצמאיות; לא חושבה כאן מובהקות נאיבית.</p><p>תוצאות זהות רצף מבוססות על יישור WD40 המאומת הקודם, ו-ConSurf על ההרצות הקודמות (50/107/221/59/300 רצפים), לא על כל 455 המבנים. לא חושבו מחדש מבנים, עצים, ציוני ConSurf או גאומטריה. שימור אינו מוכיח קישור מולקולה טבעית.</p><p class="note">היקף 5 השיירים: השיירים המתוארים במאמר אינם בהכרח רשימה מלאה של כל המגעים עם NRX-1933. שניים מהם תורמים לצד β-TrCP של הכיס ההידרופובי, בעוד שלושה נוספים קשורים לאינטראקציות אחרות. השימור עשוי לנבוע מזיהוי סובסטרט או משיקולים מבניים.</p></section></div>' + '<script>let rows=[...document.querySelectorAll("tr[data-group]")];function filter(){let q=document.getElementById("q").value.toLowerCase(),g=document.getElementById("g").value,d=document.getElementById("diff").checked,r=document.getElementById("review").checked,n=0;for(let x of rows){let show=x.textContent.toLowerCase().includes(q)&&(!g||x.dataset.group===g)&&(!d||x.dataset.diff==="1")&&(!r||x.dataset.review==="1");x.hidden=!show;n+=show?1:0}document.getElementById("count").textContent=n+" / 455"}for(let x of document.querySelectorAll("input,select"))x.addEventListener("input",filter)</script></html>')
(O/'BTRC_Simonetta_5_vs_30_report_HE.html').write_text(''.join(p),encoding='utf-8')
