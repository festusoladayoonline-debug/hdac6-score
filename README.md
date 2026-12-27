# HDAC6-over-HDAC1 Selectivity Prediction and Repurposing

Supplementary code, data, figures and tables for: *A Validated Paired-Isoform Machine Learning Framework for HDAC6-over-HDAC1 Selectivity Prediction and Repurposing*.

All files come from the v4 notebook run (live ChEMBL pull 8 December 2026, ChEMBL release 37; targets CHEMBL1865/HDAC6 and CHEMBL325/HDAC1). See `SUPPLEMENTARY_INDEX.md` for the item-by-item map to manuscript sections.

## Contents
- `code/` — executed Colab pipeline notebook (119 cells) and `regenerate_S3_S11_S12.py`
- `data/` — raw/curated HDAC6 and HDAC1 datasets, paired selectivity dataset, repurposing-library input, run summary and data provenance (Tables S1–S3, S10)
- `tables/` — Supplementary Tables S4–S9, S11–S22, plus Table 11 notebook export
- `figures_manuscript/` — manuscript Figs. 1–14 (full-resolution originals)
- `figures_supplementary/` — Figs. S1–S4
- `figures_notebook_additional/` — additional notebook diagnostics

## Notes
- Paired compounds: 3,728 with valid measurements in both targets (`data/Table_S3...`); 3,725 retained for modelling after descriptor-completeness filtering.
- Docking (Glide XP, Schrödinger Suite 12.8; HDAC6 PDB 5EDU, HDAC1 PDB 5ICN) was performed in proprietary software and is not reproduced by the notebook; receptor-grid definitions are in `tables/Table_S22_docking_receptor_grids.csv`. Docking figures (manuscript Figs. 15–20) and scores (Table 12) are in the manuscript, not this archive.
- Bioactivity data: ChEMBL (https://www.ebi.ac.uk/chembl), release 37, retrieved 8 December 2026. Structures: RCSB PDB 5EDU and 5ICN.
- Outputs are computational, experimentally testable hypotheses, not validated inhibitors.

## Citation
Repository URL and archive DOI to be added by the authors.
