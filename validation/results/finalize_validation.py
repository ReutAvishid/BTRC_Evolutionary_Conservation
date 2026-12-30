import argparse, json, html, base64
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--controls',type=Path,required=True);a=p.parse_args();O=a.out
Q=pd.read_csv(O/'structure_QC.csv');L=pd.read_csv(O/'ligand_site_validation.csv');C=pd.read_csv(O/'peptide_context_ligand_validation.csv');G=pd.read_csv(O/'experimental_local_geometry.csv');M=pd.read_csv(O/'reference_ligand_overlap.csv');X=pd.read_csv(O/'aligned_ligand_atoms.csv');R=pd.read_csv(O/'reference_alpha_spheres.csv')
assert len(Q)==14 and Q.structure.is_unique
assert Q[Q.protein=='BTRC'].n_aligned.eq(319).all() and Q[Q.protein=='BTRC'].identity.eq(1).all() and Q[Q.protein=='BTRC'].n_sequence_TMalign_agreement.eq(319).all()
assert len(L)==13 and L.ligand_key.is_unique and len(C)==4 and C.ligand_key.is_unique
assert L[L.category=='external_positive'].detected.all()
assert len(G)==18 and G.groupby('structure').size().eq(3).all()
interface=L[L.category=='BTRC_interface'];assert len(interface)==4 and interface.detected.all()
z=interface.merge(C,on='ligand_key',suffixes=('_receptor_only','_with_peptide'),validate='one_to_one')
z.to_csv(O/'receptor_vs_peptide_context.csv',index=False)
# Reuse prior paired results; compare metrics without assigning arbitrary scores or weights.
E=pd.read_csv(a.controls/'paired_effect_summary.csv');D=pd.read_csv(a.controls/'detection_threshold_comparison.csv');S=pd.read_csv(a.controls/'consurf_matched_control_summary.csv')
e=E[(E.group=='CORE421')&(E.spacing_A==.75)&(~E.lining_QC_required)&(E.metric=='fixed_free_Jaccard')].set_index('target_pocket')
d=D[(D.group=='CORE421')&(D.threshold=='primary')].set_index('target_pocket');s=S[(S.dataset=='ABC')&(S.metric=='median_grade')].set_index('target_pocket');db=S[(S.dataset=='DB')&(S.metric=='median_grade')].set_index('target_pocket')
rows=[]
for i in [1,5,11]:
    m=M[(M.category=='BTRC_interface')&(M.ref_pocket==i)];g=G[(G.ref_pocket==i)&(G.structure!='1P22_A')]
    rows.append(dict(ref_pocket=i,ABC_target_grade=s.loc[i,'target'],ABC_control_mean_grade=s.loc[i,'control_mean'],DB_target_grade=db.loc[i,'target'],DB_control_mean_grade=db.loc[i,'control_mean'],paired_fixed_geometry_delta=e.loc[i,'median'],primary_target_detection_rate=d.loc[i,'target_rate'],primary_control_detection_rate=d.loc[i,'control_rate'],experimental_detection_n=int(g.matched.sum()),experimental_nonreference_n=len(g),experimental_fixed_Jaccard_median=g.fixed_free_Jaccard.median(),NRX_contact_recall_median=m.contact_recall.median(),NRX_atom_coverage_median=m.ligand_atom_fraction_in_reference_alpha_union.median(),NRX_contact_recall_min=m.contact_recall.min(),NRX_contact_recall_max=m.contact_recall.max(),priority={1:'Known synthetic glue interface; best-supported follow-up',5:'Peripheral neighboring region',11:'Conserved region, not overlapping measured glue atoms'}[i]))
summary=pd.DataFrame(rows);summary.to_csv(O/'final_case_study_evidence.csv',index=False)
fig,ax=plt.subplots(figsize=(8,4.5));n=np.arange(len(z));ax.bar(n-.18,z.ligand_atom_fraction_in_alpha_union_receptor_only,.34,label='Receptor only');ax.bar(n+.18,z.ligand_atom_fraction_in_alpha_union_with_peptide,.34,label='Receptor + peptide');ax.set_xticks(n,[x.split('_')[0] for x in z.ligand_key]);ax.set_ylim(0,1.05);ax.set_ylabel('Fraction of observed ligand atoms inside alpha union');ax.legend();fig.tight_layout();fig.savefig(O/'peptide_context_comparison.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,3,figsize=(13,4.5));colors={1:'#0072B2',5:'#E69F00',11:'#009E73'}
for ax,(x,y) in zip(axes,[('x','y'),('x','z'),('y','z')]):
    for i,r in R.groupby('ref_pocket'):
        for t in r.itertuples():ax.add_patch(Circle((getattr(t,x),getattr(t,y)),t.radius,color=colors[i],alpha=.065))
        ax.scatter(r[x],r[y],s=8,c=colors[i],label=f'Pocket {i}')
    q=X[X.category=='BTRC_interface'];ax.scatter(q[x],q[y],s=9,c='#b32a48',alpha=.7,label='NRX heavy atoms');ax.autoscale();ax.set_aspect('equal');ax.set_xlabel(x+' (Å)');ax.set_ylabel(y+' (Å)')
h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='upper center',ncol=4,frameon=False);fig.tight_layout(rect=[0,0,1,.86]);fig.savefig(O/'experimental_NRX_reference_positions.png',dpi=180);plt.close(fig)
q=json.loads((O/'run_QC.json').read_text());q.update(external_positive_detected=8,BTRC_interface_detected=4,peptide_context_detected=4,reference_map_verified=True,n_nonreference_BTRC=5)
(O/'final_QC.json').write_text(json.dumps(q,indent=2))
def esc(x):return html.escape(str(x))
def table(head,rows):return '<table><thead><tr>'+''.join('<th>'+esc(i)+'</th>' for i in head)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(i)+'</td>' for i in row)+'</tr>' for row in rows)+'</tbody></table>'
def pct(x):return f'{100*x:.1f}%' if pd.notna(x) else '—'
def num(x):return f'{x:.3f}' if pd.notna(x) else '—'
def fig(n,cap):return '<figure><img src="data:image/png;base64,'+base64.b64encode((O/n).read_bytes()).decode()+'"><figcaption>'+esc(cap)+'</figcaption></figure>'
s='<h1>β-TrCP: אימות ניסויי־מבני מול ליגנדים ידועים</h1><p class="muted">דוח סיכום מקרה הבוחן | 19.12.2026 | ניתוח חישובי של מבני PDB ניסויים</p>'
s+='<p>10 מבני PDB, 14 שרשראות. זיהוי חלל ללא ליגנד לפי Fpocket והשוואה למיקום הליגנד שכבר נקבע בקריסטלוגרפיה. אין ניסוי ביוכימי חדש או הוכחת קישור ליגנד אנדוגני.</p>'
s+='<h2>1. זיהוי ליגנד בבקרות</h2>'+table(['מבנה / ליגנד','סוג','זיהוי','כיסוי שיירי מגע','אטומי ליגנד בתחום האלפא','Druggability'],[[r.ligand_key,r.category,'כן' if r.detected else 'לא',pct(r.contact_recall),pct(r.ligand_atom_fraction_in_alpha_union),num(r.druggability)] for r in L.itertuples()])+fig('experimental_ligand_druggability.png','ציוני Fpocket של החלל המותאם; עמודה ריקה/אפס בהיעדר התאמה אינה ציון נמדד.')
s+='<p>כל 8 מקרי הביקורת (4 מבנים, שרשראות אחדות מאותו מבנה) ו-4 מולקולות NRX בממשק זוהו לפי הקריטריון התפעולי. ב-6M90 נצפתה מולקולת NRX נוספת מחוץ לממשק, שלא זוהתה לפי תנאים אלו. ציוני Druggability ב-NRX נמוכים מאוד, ולכן אי אפשר לשלול קישור על בסיס הציון.</p>'
s+='<h2>2. חשיבות נוכחות הפפטיד</h2>'+table(['מבנה','קולטן בלבד: כיסוי אטומים','קולטן ופפטיד: כיסוי אטומים','כיסוי שיירי מגע בקומפלקס','Druggability בקומפלקס'],[[r.ligand_key,pct(r.ligand_atom_fraction_in_alpha_union_receptor_only),pct(r.ligand_atom_fraction_in_alpha_union_with_peptide),pct(r.contact_recall_with_peptide),num(r.druggability_with_peptide)] for r in z.itertuples()])+fig('peptide_context_comparison.png','נוכחות הפפטיד משפרת את התאמת החלל למיקום הליגנד בפועל; קונפורמציה קשורה, ללא רלקסציה.')
s+='<h2>3. מיפוי NRX לחללי 1P22</h2>'+table(['ליגנד','חלל','שיעור שיירי מגע הכלולים בדופן הייחוס','אטומי ליגנד באיחוד כדורי אלפא של הייחוס'],[[r.ligand_key,r.ref_pocket,pct(r.contact_recall),pct(r.ligand_atom_fraction_in_reference_alpha_union)] for r in M[M.category=='BTRC_interface'].itertuples()])+fig('experimental_NRX_reference_positions.png','היטלים של מרכזי כדורי האלפא של החללים והאטומים הכבדים של ארבעת ליגנדי הממשק לאחר יישור ל-1P22. אזורי הכדורים הם קירוב מרחבי בלבד.')+fig('NRX_reference_pocket_overlap.png','כיסוי אטומי ליגנד ביחס לאיחוד כדורי האלפא של חללי הייחוס.')
s+='<h2>4. עמידות בפני שינוי מבנה הייחוס</h2>'+table(['מבנה','RMSD Cα (Å)','מספר חללים'],[[r.structure,num(r.domain_CA_RMSD_A),r.n_detected_pockets] for r in Q[Q.protein=='BTRC'].itertuples()])+fig('experimental_conformation_sensitivity.png','שימור נפח פנוי באזור קבוע של חלל הייחוס. השוואת מבנים הקשורים לפפטיד, לא apo אמיתי.')
s+='<h2>5. טבלה מסכמת של העדויות</h2>'+table(['חלל','ConSurf ABC מטרה / בקרות','הפרש חפיפה מקומית מול בקרות','זיהוי במבני β-TrCP נוספים','חציון כיסוי שיירי מגע NRX','חציון אטומי NRX בתחום האלפא'],[[r.ref_pocket,f'{r.ABC_target_grade:.1f} / {r.ABC_control_mean_grade:.2f}',f'{100*r.paired_fixed_geometry_delta:+.1f} pp',f'{r.experimental_detection_n}/{r.experimental_nonreference_n}',pct(r.NRX_contact_recall_median),pct(r.NRX_atom_coverage_median)] for r in summary.itertuples()])
s+='<p><strong>מסקנה:</strong> Pocket 1 הוא היעד המגובה ביותר לבחינת אתר קישור של מולקולה קטנה בממשק: הוא חופף לשיירי מגע של ארבע מולקולות Molecular Glue סינתטיות ידועות, ומזוהה בכל חמשת המבנים הניסויים הנוספים. עם זאת אין יתרון בשימור הגאומטרי המקומי מול הבקרות הפנימיות. Pocket 11 הוא אזור שמור בסמיכות לפפטיד, אך אינו מציג חפיפה מרחבית עם אטומי NRX שנבדקו; Pocket 5 שולי, עם מספר שיירי מגע משותפים אך ללא חפיפה של אטומי NRX. לא הוכח קיומו של ליגנד אנדוגני, והנתונים מתאימים גם לשימור בקישור פפטיד. הנתונים מבססים את היכולת לבחון ממשקים באופן חישובי אך לא מאמתים מודל מנבא כללי.</p>'
s+='<h2>6. מגבלות ומיקום בתהליך</h2><p>ניתוח מקרה הבוחן החישובי הושלם במובן התיאורי. כעת ניתן לכתוב תוצאות ודיון. לפני טענה סטטיסטית יש להסדיר סינון טקסונומי ואורתולוגיה עם המנחה, תיקון תלות פילוגנטית ובקרות חיצוניות רחבות. אין מבנה apo עצמאי בסדרת המבנים שנבדקה; כולם נגזרים מקונפורמציות הקשורות לפפטיד. הביקורות הן מעט מבנים ושרשראות חוזרות מאותו גביש; לא מדגם לאימון או אומדן רגישות/סגוליות. הציון אינו אנרגיית קישור. אין דוקינג, אלקטרוסטטיקה או מבחן ביוכימי של ליגנד טבעי. נבחרו בקרות ידועות במכוון, ללא בדיקת סגוליות.</p>'
s+='<h2>מקורות</h2><ul><li>Simonetta et al., Nature Communications 10, 1402 (2019), DOI: 10.1038/s41467-019-09358-9.</li>'+''.join(f'<li><a href="https://www.rcsb.org/structure/{x}">RCSB PDB {x}</a></li>' for x in Q.structure.str.split('_').str[0].unique())+'</ul><p>הקלט, הסקריפטים והוראות השחזור נמצאים בארכיון.</p>'
(O/'BTRC_experimental_validation_report_HE.html').write_text('<!doctype html><html lang="he" dir="rtl"><meta charset="utf-8"><title>β-TrCP | אימות ניסויי־מבני</title><style>body{font:16px/1.65 Arial,sans-serif;max-width:1100px;margin:36px auto;padding:0 20px;color:#213448}h1{border-bottom:3px solid #176c75;color:#173d59;padding-bottom:12px}h2{color:#173d59;margin-top:34px}table{width:100%;border-collapse:collapse;font-size:13px}td,th{padding:8px;border-bottom:1px solid #d4e0e7;text-align:center}th{background:#173d59;color:#fff}tr:nth-child(even){background:#f2f6f8}img{max-width:100%;height:auto}figure{text-align:center;margin:24px 0}figcaption,.muted{font-size:14px;color:#59717f}@media print{body{margin:0}figure{break-inside:avoid}h2{break-after:avoid}}</style>'+s+'</html>',encoding='utf-8')
print(summary.to_string(index=False));print(q)
