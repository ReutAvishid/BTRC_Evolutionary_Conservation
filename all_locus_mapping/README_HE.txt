β-TrCP — פיילוט מורחב למיפוי גנים ולוקוסים, 25.12.2026.
כל 9,677 רשומות המאגר נכללות ב-audit. 93 רשומות העכבר מוחזרות מהפיילוט המאומת, 9,584 הרשומות הנוספות נבדקו.
הקבצים CONFIRMED ו-PROVISIONAL נפרדים. אין להשתמש במועמד זמני כאורתולוג מאומת. אין להריץ מחדש ConSurf או RMSD בשלב זה.
הקבצים המקוריים הנדרשים להרצה (כבר קיימים בפרויקט; SHA256 ב-input_manifest.txt):
inputs/BTRC_unified_dataset.zip
inputs/BTRC_domain_analysis_results(1).zip
inputs/BTRC_OMA_V2_results(1).zip
mouse_locus_mapping/uniprot_batch.json
mouse_locus_mapping/Mouse_93_gene_locus_mapping.csv

הרצה חוזרת מתיקיית הפרויקט:
python all_locus_mapping/fetch_uniprot.py inputs/BTRC_unified_dataset.zip
python all_locus_mapping/fetch_gene_details.py
python all_locus_mapping/integrate_loci.py inputs/BTRC_unified_dataset.zip

הסקריפטים משתמשים במטמון המקור המצורף ואינם מבצעים בקשות חוזרות כאשר קובצי המטמון קיימים. למחקר עתידי ניתן להריץ במטמון חדש לקבלת snapshot עדכני; אין לערבב snapshots ללא תיעוד.
קובץ priority_followup_818_domain_PASS_records.csv מכיל רק את הרשומות שעברו את סינון הדומיין הקודם ומיפוין טרם הושלם; לשם תעדוף, לא לשם פסילת שאר הרשומות.
