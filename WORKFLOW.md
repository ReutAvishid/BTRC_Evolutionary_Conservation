# Workflow and archived provenance

The stages below follow the research chronology at a high level. The original relative paths are retained because scripts reference earlier files. Commands are historical entry points, not an untested promise of one-command end-to-end reproduction. The final replay is the validated entry point. Unless indicated, run commands from a copy of the repository root. See stage README files and code arguments for details.

| Stage | Original directories / source scripts | Frozen results / dependencies |
|---|---|---|
| 1. Collection, merge, taxonomy, sequence/domain and structure screening | `source_archive/merge_BTRC_sources.py` (original extracted script); original input archives | `inputs/BTRC_unified_dataset.zip`, taxonomy, sequence-screen, domain, orthology, structural dataset, OMA and AlphaFold archives. Initial search/collection code is not fully available; use these frozen snapshots. |
| 2. Local structure confidence and TM-align | `tmresults/validate_BTRC_structural_alignment.py`; `deliver/integrate_BTRC_ConSurf.py`; `physchem/analyze_BTRC_physicochemical_conservation.py` | original reference, structure and initial QC archives; TM-align outputs and mapping tables |
| 3. Preliminary geometric and subpocket analyses | `georesults/`, `subresults/`, `controlresults/`, `extended/`, `script_inventory_sources/` | historical 23-site/FPocket and P1/P5/P11 analysis; not final pocket |
| 4. Known-site retrospective tests | `validation/results/validate_BTRC_experimental_ligand_sites.py`, `validate_BTRC_peptide_context.py`, `finalize_validation.py` | ten PDB mmCIF structures, archived ligand-site tables |
| 5. Locus mapping and external evidence | `all_locus_mapping/`, `targeted_locus_followup/` | archived UniProt, Ensembl and NCBI responses, locus audit and follow-up tables |
| 6. Gene tree, branch stability and species reconciliation | `gene_tree_v2/`, `gene_tree_validation/`, `gene_species_reconciliation/` | 345-column alignment, archived tree variants and SH-aLRT tests, NCBI and OpenTree data; incomplete ML/UFBoot not treated as completed |
| 7. Additional tree representation | `fragment_rescue/prepare_fragment_rescue.py`, `audit_fragment_rescue.py`, `integrate_455.py` | 497 associations screened, 69 new unique tips, 418-tip expanded tree |
| 8. Local conservation and final orthology classification | `conservation_final/`, `orthology_locus_corrected/`, `orthology_final/` | classification and historical methods checkpoints; final groups independently assigned |
| 9. Final 30-residue mapping and local geometry, matched controls and properties | `pocket30_alignment/`, `pocket30_main/`, `pocket30_properties/`, `simonetta5_analysis/` | 30-position and 120-position mappings, RMSD, Jaccard, free volume, SASA, chemistry and matched controls |
| 10. Distant candidates, digestive examples, final statistics | `distant_species/`, `digestive_overlay/`, `final_research/` | archived model/locus tables and distances; original final script produces the reported results |

## Selected upstream commands
For expanded phylogeny (requires FastTree and IQ-TREE, replace program paths as needed; the fixed-topology SH-aLRT test is not a completed unconstrained ML search):
```bash
python fragment_rescue/prepare_fragment_rescue.py
FastTree -lg -gamma fragment_rescue/augmented_all.fasta > fragment_rescue/augmented_all.nwk
FastTree -lg -gamma fragment_rescue/augmented_strict.fasta > fragment_rescue/augmented_strict.nwk
FastTree -lg -gamma fragment_rescue/augmented_strict_trim95.fasta > fragment_rescue/augmented_strict_trim95.nwk
(cd fragment_rescue && iqtree2 -s augmented_strict.fasta -t augmented_strict.nwk --tree-fix -m LG+F+G4 --alrt 1000 -T 6 --seed 20261225 --prefix strict_SH)
python fragment_rescue/audit_fragment_rescue.py
python fragment_rescue/integrate_455.py
```
For the final 30-site structural and physicochemical measurements (requires restored original structure ZIP and previous checkpoint tables):
```bash
python pocket30_main/analyze_user_pocket.py
python pocket30_main/summarize.py
python pocket30_properties/compare_matched_properties.py
python pocket30_properties/fbxw11_reference_sensitivity.py
python pocket30_properties/compute_sasa.py
python pocket30_properties/finalize.py
```
For the experimental retrospective evaluation (from repository root, requires Fpocket and TM-align in PATH):
```bash
cd validation
python results/validate_BTRC_experimental_ligand_sites.py --cif cif --out results --fpocket fpocket --tmalign TMalign
python results/validate_BTRC_peptide_context.py --cif cif --out results --fpocket fpocket
python results/finalize_validation.py --out results --controls prior_control_tables
```
For the final integration, use `python verify_and_replay.py` as documented in README. Not every early-stage script or original notebook could be recovered, so this is checkpoint-based rather than a fully automated end-to-end release.
