# Five-project stage (supervisor's final instructions, 2026-12-01)

Instructions: `supervisor_instructions_2026-12-01.pdf`. Followed as written. Two points the instructions leave open, and the reading used:
- PRJNA480998: "only the NAc RNA-seq data". COUNT holds all 24 NAc mRNA samples (5 groups). DEG: chronic nicotine v its control
  (tartaric acid), the main comparison of the project.
- Excel: for each project a COUNT sheet, then a DEG sheet, in the order of the instructions' table (plus a Guide sheet first).

| No | Project | Comparisons | Samples |
|---|---|---|---|
| 1 | PRJNA873087 | WT-Nicotine vs WT-Water (PFC) | 4 + 4 (counted in the nicotine stage) |
| 2 | PRJNA1177499 | Nicotine vs Saline (NAc) | 4 + 4 |
| 3 | PRJNA480998 | Nicotine vs Control (NAc) | 5 + 5 (COUNT: 24) |
| 4 | PRJNA1231526 | HIP: Nicotine vs Saline; PFC: LPS vs Saline (not a nicotine comparison) | 6 + 6; 4 + 4 |
| 5 | PRJNA342656 | 7M-Nic vs 7M-Control; 18M-Nic vs 18M-Control; 18M-Control vs 7M-Control; 18M-Nic vs 7M-Nic; age x nicotine | 3 per group (counted) |

Notes for the report (they do not change the analysis):
- PRJNA873087: sex from the data: WT-Nicotine 4 female, WT-Water 4 male.
- PRJNA1231526: GEO describes one dose of nicotine.

Steps:
1. `build_runs.py`: the 52 new runs (ENA, `sources_ENA_2026-12-01/`) in 19 shards -> `runs_new.tsv`.
2. Kaggle counting (19 notebooks): `ROLE=quant SHARD=<0-18> RUNS=New_start/05_five_projects/runs_new.tsv` (same pipeline as the
   nicotine stage; outputs in `03_nicotine/results/samples/<run>/`).
3. Kaggle final notebook: `ROLE=five` -> `assemble_five.py` (count and sample tables, sex from the data), `run_five.R` (DESeq2,
   PCA), `make_excel.py`. Outputs: `results/Five_projects_COUNT_DEG.xlsx`, `results/PCA_five_projects.pdf`.

## Revision of 2026-12-13 (supervisor)
- PRJNA873087 and PRJNA1231526 removed from the Excel file.
- PRJNA1177499 without Saline_3 and Nicotine_2 (3 v 3); PCA and DEG redone.
- Microarray series added, one sheet each, in this order:
  - GSE181547 (NAc, C57BL/6J chronic nicotine v saline, 5 v 6);
  - GSE66451 (LHb, MHb; 1 v 1, log2FC only);
  - GSE6388 (neocortex and hippocampus, nicotine v saline, 6 v 6).
  `prep_micro.py` (GEO series matrices), `micro.R` (limma, as GEO2R), `setup_micro.sh`.
- PCA file: `results/PCA_all.pdf` (RNA-seq and microarray pages).
