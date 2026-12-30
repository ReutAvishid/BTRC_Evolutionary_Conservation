import json, pathlib,csv,collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path('fragment_rescue')
q=json.load((P/'rescue_QC.json').open());p=json.load((P/'prepare_QC.json').open());c=json.load((P/'structure_coverage_QC.json').open())
cats=['All 153','Domain QC','Stable branches','Mapping + composition QC']
vs=[153,q['strict_models'],q['strict_stable_models'],q['eligible_sensitivity_models']]
fig,ax=plt.subplots(1,2,figsize=(10.5,4),gridspec_kw={'width_ratios':[1.15,1]})
ax[0].barh(cats,vs,color=['#9eaab7','#4e91a0','#308984','#128477'])
for i,v in enumerate(vs):ax[0].text(v+2,i,str(v),va='center')
ax[0].set_xlim(0,170);ax[0].invert_yaxis();ax[0].set_xlabel('Unique structural models');ax[0].set_title('Fragment rescue screening')
bs=q['sensitivity_model_branches'];names=['BTRC branch','FBXW11 branch','Outside split'];vals=[bs.get('BTRC_SIDE',0),bs.get('FBXW11_SIDE',0),bs.get('OUTSIDE',0)]
ax[1].barh(names,vals,color=['#128477','#7354a0','#8897a5'])
for i,v in enumerate(vals):ax[1].text(v+1,i,str(v),va='center')
ax[1].invert_yaxis();ax[1].set_xlim(0,max(vals)+12);ax[1].set_xlabel('Sensitivity-set models');ax[1].set_title('Branch placement, not final orthology')
for a in ax:a.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(P/'fragment_rescue_summary.png',dpi=180,bbox_inches='tight');plt.close(fig)
sh=[r for r in q['branch_support'] if r['method']=='strict_SH']
shtext='; '.join(f"{x['branch']}: {x['SH_aLRT']}%" for x in sh) if sh else 'מבחן SH-aLRT בתהליך; לא שימש להכרעה.'
report=f"""# בדיקה ממוקדת של 153 מבנים ללא קישור לעץ הלוקוסים
## קלט ושיטה
497 שיוכי רשומות ל-153 רצפים/מודלים ייחודיים. אומתו hash SHA256 של הרצף המלא, accession, TaxID, מקטע WD40 ומיקומו ביישור המקורי. לא בוצע MSA מחדש ולא חושבו מבנים מחדש.
ספי עבודה שהוגדרו לצורך בדיקת רגישות: סטטוס Domain PASS, 7 פגיעות HMM WD40, כיסוי span יחסית לייחוס >=90%, F-box אחד לפחות וסדר דומיינים תקין, תפוסת יישור >=80%. אלה קריטריונים מחמירים, לא הגדרה אוניברסלית לשלמות דומיין או אורתולוגיה. התווית Fragment לבדה אינה תנאי פסילה. בוצע FastTree LG+Gamma על כל תוספת (418 טיפים כולל outgroup), על התוספת המחמירה (394) ועל 248 עמודות בתפוסת 95%. 349 טיפים בסיסיים נשמרו, כולל FBXW7. לא בוצעה התאמת עץ מינים מלאה מחדש. זהות של יישור WD40 מאוחדת לטיפ, ללא העברת אורתולוגיה בין מינים.
## תוצאות
- 497/497 התאמות מדויקות לנתוני הארכיון. 355 שיוכים חולקים טיפ WD40 קיים, 69 טיפים נוספים ייחודיים. 63 מתוך 153 המודלים חולקים טיפ ישן בכל השיוכים.
- 470/497 שיוכים, 126/153 מודלים עברו את QC הדומיינים. 463 מהרשומות שעברו מסומנות Fragment.
- {q['strict_stable_models']} מודלים שעברו QC נשארו באותו צד בכל הטופולוגיות המורחבות, כולל רגישות לסינון עמודות; התפלגות: {q['strict_stable_model_branches']}.
- 652 מתוך 654 נציגים מקוריים נשארו באותו צד בכל הטופולוגיות. שני החריגים הם Petromyzon marinus (BTRC_02626, BTRC_01517), כפי שנמצא בשלב הקודם.
- SH-aLRT 1000, LG+F+G4, על טופולוגיית augmented_strict קבועה: {shtext} לא UFBoot ולא ML search מלא. בדיקת הרכב chi-square ללא תיקון לריבוי השוואות; דגל אזהרה, לא ראיה לאי-אורתולוגיה.
- 119 מודלים עוברים גם את בדיקת מיפוי 30 שיירים (כל 30 מוסכמים, ללא gap/unknown) ואת בדיקת ההרכב, ויציבים בענף: 77 BTRC, 33 FBXW11, 9 מחוץ לפיצול. 111 מהם מקושרים ללוקוס מאומת בכל השיוכים, 8 חלקי/ללא אימות לוקוס.
- 34 נשארים REVIEW: 27 בעיית QC דומיינים, 6 מיפוי הכיס, 1 הרכב. לא הוגדרו כלא-אורתולוגים.
- 455 מודלים: 302 מקושרים ללוקוסים שהשתתפו בהתאמת עץ המינים הקודמת; 119 נוספים מתאימים לקבוצת רגישות ברמת רצף ודומיין בלבד; 34 דורשים בירור. המספר 421 הוא סכום של שתי קבוצות שונות ברמת הראיה, אינו קבוצת CORE421 המבנית הקודמת ואינו 421 אורתולוגים. 302 אינם כולם מוכחים כאורתולוגים. 119 אינם קבוצה מאומתת לאורתולוגיה, אסור לערבב עם הקבוצות המאומתות לצורך מסקנה ראשית.
## שחזור
מתוך שורש הארכיון: python fragment_rescue/prepare_fragment_rescue.py; להרצת FastTree: OMP_NUM_THREADS=2 FastTree -lg -gamma fragment_rescue/augmented_all.fasta > fragment_rescue/augmented_all.nwk (וכן strict ו-strict_trim95). IQ-TREE 2.3.6: cd fragment_rescue; iqtree2 -s augmented_strict.fasta -t augmented_strict.nwk --tree-fix -m LG+F+G4 --alrt 1000 -T 6 --seed 20261225 --prefix strict_SH. לאחר סיום: python fragment_rescue/audit_fragment_rescue.py; python fragment_rescue/integrate_455.py; python fragment_rescue/report.py. נדרשים Biopython ו-matplotlib. קלטים קיימים כלולים בארכיון.
"""
(P/'README_HE.md').write_text(report)
