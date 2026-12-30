#!/usr/bin/env bash
set -euo pipefail
# Run at root of extracted ZIP; pip install biopython matplotlib
IQTREE="${IQTREE:-./bin/iqtree-2.3.6-Linux-intel/bin/iqtree2}"
FASTTREE="${FASTTREE:-../gene_tree_v2/bin/FastTree}"
python gene_tree_validation/prepare_sensitivity.py
(cd gene_tree_validation; for v in QC_filtered no_outgroup high_occupancy_columns; do OMP_NUM_THREADS=2 "$FASTTREE" -lg -gamma "$v.fasta" > "$v.nwk" 2> "$v.log"; done)
(cd gene_tree_v2; "$IQTREE" -s WD40_gene_tree_alignment.fasta -t WD40_exploratory_FastTree.nwk --tree-fix -m LG+F+G4 --alrt 1000 -T 8 --seed 20261225 --prefix ../gene_tree_validation/fixed_fasttree)
(cd gene_tree_v2; "$IQTREE" -s WD40_gene_tree_alignment.fasta -m LG+F+G4 -t ../gene_tree_validation/fixed_fasttree.treefile --tree-fix --trees ../gene_tree_validation/topology_test_input.nwk --test 10000 --test-au -T 2 --seed 20261225 --prefix ../gene_tree_validation/topology_test)
(cd gene_tree_v2; "$IQTREE" -s WD40_gene_tree_alignment.fasta -t ../gene_tree_validation/ML_search_snapshot_unlabeled.nwk --tree-fix -m LG+F+G4 --alrt 1000 -T 3 --seed 20261225 --prefix ../gene_tree_validation/snapshot_SH)
python gene_tree_validation/audit_validation.py
python gene_tree_validation/reconcile_screen.py
python gene_tree_validation/create_report.py
# Complete/resume ML and UFBoot (long, not required to reproduce preliminary outputs):
# cd gene_tree_v2
# ./bin/iqtree-2.3.6-Linux-intel/bin/iqtree2 -s WD40_gene_tree_alignment.fasta -t ../gene_tree_validation/fixed_fasttree.treefile -m LG+F+G4 -B 1000 --alrt 1000 --ninit 2 --ntop 2 -T 8 --seed 20261225 --prefix ../gene_tree_validation/ML_search
