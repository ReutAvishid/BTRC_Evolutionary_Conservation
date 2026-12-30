# Evolutionary Conservation of the β-TrCP Binding Pocket
## An Integrative Computational Framework and Implications for Endogenous Regulation

Research reproducibility package · β-TrCP / BTRC / FBXW11 · final 30-residue definition.

### Scope and entry point
This repository archives the actual research scripts and retained intermediate and final data for the computational study. The primary goal is evolutionary conservation assessment across independently classified orthologous and paralogous groups. It does not establish an endogenous ligand or independently predict ligand-binding sites. The earlier 23-residue and P1/P5/P11 analyses are historical development analyses, not the final pocket definition. ConSurf was not rerun on the 123-model population.

**Verified reproducibility:** the original `final_research/final_BTRC_research_analysis.py` was executed in a clean directory from its frozen checkpoints. All 17 regenerated CSV outputs matched the archived tables (numerical tolerance 1e-10 relative / 1e-12 absolute); QC metadata matched exactly. See `replay_validation.json`. This is a verified replay of the final statistical integration, not a claim that every upstream search or structure calculation was rerun. Earlier external database queries were time-dependent, and not all original collection notebooks were retained. Original code is preserved without rewriting its historical assumptions. A subset of preliminary programs and notes may refer to earlier pocket definitions or unfinished sensitivity runs; do not interpret these as the final analysis. The full IQ-TREE ML search with Ultrafast Bootstrap was not completed.

### Quick start: reproduce the final tables
Run from the repository root with Python 3.12 (the replay used Python 3.12.16):
```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python verify_and_replay.py
```
The original final analysis is executed in a temporary directory. The checker verifies source SHA-256s, compares every regenerated CSV with the archived reference, and exits nonzero on a discrepancy. The archived outputs are not overwritten. No network connection is required after installing the Python dependencies. To keep newly generated outputs, run `python final_research/final_BTRC_research_analysis.py` in a separate copy of the repository; this overwrites the corresponding archived outputs in that copy.

### Main data files
| Path | Content |
|---|---|
| `final_research/master_455_models.csv` | 455 unique sequence-level structural models, classification, mapping, confidence and metrics |
| `final_research/final_123_models.csv` | Main study population (39 core BTRC, 32 extended-only BTRC, 4 family external evidence, 48 family topology/domain evidence) |
| `final_research/FBXW11_83_models.csv` | Separate paralogous comparator; extracted from master table using final comparator label and strict mapping |
| `final_research/membership_897_audit.csv` | Protein-record to model associations; not independent observations |
| `orthology_final/final_9677_record_context.csv` | Initial records and available locus/classification context |
| `final_research/BTRC_loci_study_population.csv` | 67 core and 39 additional BTRC loci |
| `final_research/distant_84_family_loci.csv` | 17 external-evidence and 67 topology/domain-only family loci |
| `final_research/group_descriptive_statistics.csv` | Group summaries |
| `final_research/paired_control_and_contact_statistics.csv` | Paired control/contact statistics and exploratory taxonomic sign tests |
| `final_research/distance_exact_tip_descriptive.csv` | Exact-sequence tip-based Spearman correlations |
| `final_research/per_residue_conservation.csv` | Position-level identity counts |
| `final_research/substitutions_123.csv` | Two substitutions in H3A8H2 |
| `final_research/reference_contact_definition.csv` | Final 30 positions, 1P22 chain A numbering |
| `final_research/reference_regions_and_controls.csv` | Target and three matched control regions |
| `final_research/historical_ConSurf_not_reclassified.csv` | Historical ConSurf scores, retained separately from final evolutionary classification |
| `fragment_rescue/augmented_all.nwk` | Final expanded tree, 418 tips including outgroup |
| `fragment_rescue/augmented_all.fasta` | Corresponding WD40 alignment |
| `validation/results/` | Retrospective known-ligand-site results and original scripts |
| `code_inventory.csv` | Source-file index and SHA-256 hashes |

### Interpretation of units and metrics
A genetic locus is not a structural model or a species. Identical full-length amino acid sequences were represented by one model, with multiple associations preserved. `sequence_key` is the sequence-level join key; `analysis_status` marks final study inclusion; `research_group` specifies the selected stratum. `identity_pct` is percentage identity, not a fraction. `user30_RMSD` is local Cα RMSD (Å) for the final 30 positions; `user30_free_Jaccard` is free-space overlap on a 0–1 scale; `user30_free_volume_ratio` and `SASA_ratio` are relative to human BTRC. `exact_distance` is branch-length distance in substitutions/site and is used only with an exact full-length sequence match; ambiguous mappings may be missing. Missing numeric entries are not zeros. `strict_structure_QC70` denotes all 30 positions meeting the confidence/mapping requirements. Descriptive volume, Jaccard and SASA tables include available values even when local pLDDT fails; local RMSD requires the quality threshold. Paired geometric comparisons require confidence across all four regions. Positive paired differences in the final paired tables mean a pocket conservation advantage, except contact-vs-noncontact metrics, which are defined explicitly in the script. Taxonomic block tests are exploratory, not full phylogenetic models.

### Supplemental files
The article references S1 (decision tree), S2 (interactive 30-residue alignment across 455 models), S3 (interactive 418-tip tree; Newick above), and S4 (interactive WD40 identity/distance). The interactive files are maintained separately by the researcher in the GitHub repository; this package does not replace them. Keep their titles and URLs consistent with the manuscript.

### Upstream reconstruction (optional)
See `WORKFLOW.md`. Download and extract the separate raw-input package **into the same root**. Then run `python prepare_raw_inputs.py`; this reconstructs the original large AlphaFold ZIP from its three byte parts and validates all raw input hashes. The final replay does not require this package. Upstream steps require the external programs listed below and may require more CPU time, network access or original archived data. Older scripts may use hard-coded relative binary paths or stage-specific command-line parameters. Historical README files are retained as provenance; they may be in Hebrew. No third-party binaries are distributed. Do not rerun intermediate scripts in the published master directory without a backup.

### Tools and provenance
Reference: human BTRC Q9Y297, PDB 1P22 chain A; human FBXW11 Q9UKB1; FBXW7 outgroup. Sources: UniProt, Ensembl, NCBI Gene/Taxonomy, OMA, Open Tree of Life, Pfam, AlphaFold DB v6, PDB, ConSurf and ConSurf-DB. Original program versions as documented in the manuscript: MAFFT 7.505, IQ-TREE 2.3.6, FastTree (expanded tree log: 2.2.1), Fpocket 4.2.5, TM-align 20220412. HMMER and MMseqs2 were used in upstream screening; exact versions of those initial runs are not asserted here. Install from official sources. See the article References for citations. Third-party data, database snapshots and programs retain their original terms; no new license for research code or third-party material has been assigned. Confirm the applicable redistribution terms and institutional publication approval before making the repository public.
