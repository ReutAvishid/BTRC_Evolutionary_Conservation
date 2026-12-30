# שלב עץ הגנים: β-TrCP — 654 נציגי לוקוסים

## מה הושלם
* 654/654 רצפים מלאים ומקטעי WD40 תואמו לנתוני הארכיון; 327 מזהי טקסון, 523 רצפים מלאים ייחודיים, 348 רצפי WD40 מיושרים ייחודיים (345 עמדות), ועוד FBXW7 כקבוצת חוץ. כל הרשומות נותרו בטבלת המיפוי.
* עץ FastTree (LG, CAT עם gamma rescaling) הושלם. תמיכות מקומיות אינן SH-aLRT/UFBoot של IQ-TREE.
* מיפוי NCBI Taxonomy לכל 327 הטקסונים. עץ זה הוא שלד טקסונומי ולא עץ מינים פתור.
* השוואה לעץ ביניים ראשון ללא תמיכות של IQ-TREE: 72 רשומות מחסרי חוליות החליפו צד ביחס לפיצול בין עוגני האדם. זה אינו עץ ML סופי.

| צד בעץ | FastTree | IQ-TREE ביניים |
|---|---:|---:|
| BTRC (כולל ייחוס אדם) | 243 | 315 |
| FBXW11 | 167 | 167 |
| מחוץ לפיצול העוגנים | 244 | 172 |

140 מזהי טקסון משותפים לשני צדדי הפיצול ב-FastTree, ממצא התואם מועמד לאירוע הכפלת גן. אינו מוכיח את מועד ההכפלה. 72 רשומות משתנות: Arthropoda 49, Mollusca 9, Annelida 5, Echinodermata 4, Cephalochordata 3, Hemichordata 1, Nematoda 1. אין לסווג אותן כלא-אורתולוגים רק בגלל מיקומן.

## בקרת איכות ומגבלות
27 רשומות עם תפוסת יישור מתחת ל-80%; 19 רצפי עץ נכשלו בבדיקת הרכב חומצות אמינו (p<0.05), המבחן לא מתוקן לריבוי בדיקות; 34 טיפים זהים משותפים למספר טקסונים. אין פתרון להיסטוריית הלוקוסים מתוך רצף זהה. קבוצת חוץ יחידה בלבד; אין אימות שורש חלופי. הגדרת המודל LG+F+G4 נקבעה מראש כדי לחסוך בחיפוש מודלים. שימור רצף הכיס, RMSD ו-ConSurf לא שימשו לקביעת אורתולוגיה, כדי לא ליצור מעגליות. 
אין סיווג אורתולוגיה סופי: כל 653 הרשומות שאינן עוגן BTRC האנושי נותרו REVIEW. הטבלה priority_review.csv מסמנת רשומות המצריכות תשומת לב (שינוי טופולוגיה, תפוסה, הרכב, טיפ רב-טקסוני).

## קבצים
* BTRC_exploratory_tree.html — תרשים העץ המהיר, עם מזהים ומין מייצג לכל טיפ.
* gene_tree_tip_membership.csv — פירוט מלא לכל 654 הרשומות.
* exploratory_candidate_tree_audit.csv — עמדת כל נציג ביחס לשני עוגני האדם.
* exploratory_node_audit.csv — בדיקת חפיפת טקסונים ומועמדים להכפלה.
* intermediate_topology_comparison.csv — קובץ הבדלים בין שתי הטופולוגיות; תוצר ביניים בלבד.
* WD40_gene_tree_alignment.fasta — קלט מוכן.
* taxonomy_*.xml — נתוני NCBI ששימשו לשחזור השלד.
* prepare_gene_tree.py — הכנת הקלט, נדרשים הארכיונים מהשלב הקודם; היישור המוכן כבר כלול.
* audit_gene_tree.py — בקרת עץ; run_iqtree_final.sh — הרצה מלאה.
* WD40_ML.ckp.gz — snapshot של checkpoint, לא תוצאה סופית. ניתן לנסות לחדש רק עם אותו קלט ואותן אפשרויות, כולל prefix וגרסת תוכנה.

## הרצת Colab (אין צורך בגישה ל-Drive)
העלי את BTRC_gene_tree_phase_results.zip ל-/content. בתא אחד:
```python
!unzip -oq /content/BTRC_gene_tree_phase_results.zip -d /content
%cd /content
!pip -q install biopython
!wget -q https://github.com/iqtree/iqtree2/releases/download/v2.3.6/iqtree-2.3.6-Linux-intel.tar.gz
!tar -xzf iqtree-2.3.6-Linux-intel.tar.gz
!IQTREE=/content/iqtree-2.3.6-Linux-intel/bin/iqtree2 THREADS=2 bash gene_tree_v2/run_iqtree_final.sh
```
הריצה משתמשת ב-1000 UFBoot ו-1000 SH-aLRT; היא עלולה להימשך זמן. אם היא נקטעת, הרצת אותו תא אחרון תנסה להמשיך מ-checkpoint של ההרצה הזו. לאחר השלמה:
```python
!zip -j /content/BTRC_final_ML_outputs.zip gene_tree_v2/WD40_ML_final.* gene_tree_v2/final_ML* gene_tree_v2/final_run.log
from google.colab import files
files.download('/content/BTRC_final_ML_outputs.zip')
```
הכרעה בהמשך: בדיקת תמיכה בפיצול ורגישות לשורש, reconciliation מול עץ מינים, טיפול במקרים עמומים. רק לאחר מכן ניתוח הכיס של 30 שיירים לפי סיווג סופי, והשוואת 5 שיירי Simonetta לפי מיפוי מאומת.
