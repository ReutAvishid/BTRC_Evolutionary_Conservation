#!/usr/bin/env bash
set -euo pipefail
# Execute from the directory containing gene_tree_v2. Install Biopython with pip first.
IQTREE="${IQTREE:-iqtree2}"
cd gene_tree_v2
"$IQTREE" -s WD40_gene_tree_alignment.fasta -m LG+F+G4 -B 1000 --alrt 1000 -T "${THREADS:-2}" --seed 20261225 --prefix WD40_ML_final 2>&1 | tee final_run.log
test -s WD40_ML_final.contree
cd ..
python gene_tree_v2/audit_gene_tree.py gene_tree_v2/WD40_ML_final.treefile --method IQTREE --prefix final_ML
