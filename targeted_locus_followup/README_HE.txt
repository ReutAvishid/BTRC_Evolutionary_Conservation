שלב המשך — מיפוי ממוקד 818 רשומות Domain PASS.
הרצה מהשורש של הפרויקט:
python targeted_locus_followup/fetch_sources.py
python targeted_locus_followup/fetch_protein_records.py
python targeted_locus_followup/fetch_ensembl_parent.py
python targeted_locus_followup/integrate_followup.py
python targeted_locus_followup/fetch_ncbi_gene_rescue.py
python targeted_locus_followup/integrate_followup.py
הארכיון כולל cache גולמי מלא ולכן הרצה של integrate_followup.py לבדה מספיקה לשחזור תוצרי המיפוי. קלטים קודמים דרושים: all_locus_mapping/BTRC_all_9677_locus_audit.csv, all_locus_mapping/priority_followup_818_domain_PASS_records.csv, all_locus_mapping/gene_cache/ensembl*.json, inputs/BTRC_unified_dataset.zip. קיימים בפרויקט ובארכיון הקודם. קובץ SHA256 של קלטים מופיע ב-input_manifest.txt.
שני הקבצים proposed_*_representatives.fasta אינם עץ סופי. אין נציג זמני שעומד בכל התנאים לאחר העדכון. תיוג CONFIRMED פירושו שיוך נתמך למזהה גן או אנוטציית לוקוס מקור, לא אישור ניסויי ולא אורתולוגיה מוכחת.
