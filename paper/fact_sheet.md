# Fact sheet for the manuscript

Every number that goes into the paper is listed here with the file it comes from (paths from the repository root, branch `New`
unless stated). When a result changes, it is changed here first, then in the text. Status on 2026-11-21.

`[TODO]` = still to be checked or filled in.

---

## A. Scope of the current work ("New start", from 2026-11-18)

- Species: mouse only. Tissues: hippocampus (HIP) and prefrontal cortex (PFC, all subregions incl. mPFC and frontal cortex),
  each analysed separately, never pooled. Exposure: chronic/repeated nicotine (acute exposure excluded); cigarette smoke kept in the
  main analysis (decision of 2026-11-18). Source: `New_start/README.md`.
- Two sides, processed separately and then compared: (1) nicotine; (2) AD mouse models.
- Status: nicotine side processed (counts, QC, DEG). AD side listed (Table 2) but not yet re-processed in the new pipeline.
  Cross-study signatures and the nicotine × AD comparison: not yet done.

## B. Where the datasets came from

- Systematic search of GEO and other repositories, 2026-10-28/29 (rodent streams E, E2, E3, E5, F, F2, H of the protocol);
  three screening steps (title/summary; sample metadata; paper and files). Sources: `search/`, `search/screen3/PROGRESS.md`,
  `inventory/ND-AD_Inventory_v1.xlsx` (sheets Search_Log, Screen3_*).
- Rodent search counts (from `reports/ND-AD_Rodent_Report_2026-11-15_FA.pdf`, section 4): GEO rodent series 3,226; other repositories
  500; Screen 1 reviewed/excluded 3,479/2,589; Screen 2 reviewed/excluded 945/329; Screen 3 final eligible records 570
  (AD 537, nicotine 33). `[TODO]` PRISMA numbers for the mouse HIP/PFC subset used in the new start.
- Selection for the new start: nicotine records of Screen 3 (included + two awaiting author reply), restricted to mouse, HIP/PFC,
  non-acute exposure. Source: `New_start/01_datasets/` (Table 1 v7, `build_table1_v7.py`).

## C. Nicotine datasets (Table 1 v7; design `New_start/03_nicotine/Design_nicotine.xlsx`)

5 BioProjects, 128 sequencing runs (one per animal and tissue), 10 comparisons.

| Comparison | Tissue | Exposure | n treated v control | Set |
|---|---|---|---|---|
| PRJNA1533848 HIP CPP | HIP | nicotine CPP paradigm, described as chronic; dose/route/duration not reported | 5 v 5 | main |
| PRJNA1533848 HIP withdrawal | HIP | withdrawal after CPP; length not reported | 5 v 6 | main |
| PRJNA1533848 PFC CPP | PFC | as above (same animals) | 5 v 5 | main |
| PRJNA1533848 PFC withdrawal | PFC | as above | 5 v 6 | main |
| PRJDB17923 mPFC 18 d | mPFC | 0.5 mg/kg i.p. daily, 18 d; tissue 65 min after last dose | 6 v 6 (3 M + 3 F per group) | main |
| PRJNA1175674 (smokingMouse) nicotine | frontal cortex | 1.5 mg/kg s.c. twice daily, 5 d/week, several weeks | 12 v 11 | main |
| PRJNA1175674 (smokingMouse) smoking | frontal cortex | chronic cigarette smoke v air | 12 v 12 | main |
| PRJNA873087 WT | PFC | 100 µg/mL in drinking water, 3 months (8–11 months of age) | 4 v 4 | main (sex = group) |
| PRJNA873087 DKO | PFC | as WT, in PS1/PS2 cDKO mice | 3 v 4 | apart (nicotine within AD model) |
| PRJNA342656 APP/PS1 | HIP | s.c. minipump, 14 d; APP/PS1 only, 7 and 18 months | 6 v 6 | apart (nicotine within AD model) |

Notes: two 18-month labels of PRJNA342656 corrected from SRA. Tobacco-industry affiliation/funding recorded for PRJNA1533848
(`search/screen3/PROGRESS.md`, group 1). `[TODO]` cite the original paper of each dataset (Table 1 v7, column Paper).

## D. Read processing (Kaggle, 4 CPU cores per notebook)

Code: `New_start/03_nicotine/kaggle/` (`run.sh`, `quantify.py`, `build_star_index.sh`, `build_salmon_index.sh`, `setup_tools.sh`).

- Reference: mouse GRCm39 primary assembly, Ensembl release 112 annotation; 57,186 genes, 145,918 transcripts
  (`results/genes.tsv.gz`, `results/tx2gene.tsv.gz`).
- Download: FASTQ from ENA with MD5 check (`kaggle/runs.tsv`).
- Trimming/QC: fastp 1.4.0, default settings (automatic adapter detection; `--detect_adapter_for_pe` for paired-end; read discarded
  if > 40 % bases < Q15, > 5 N, or < 15 bp; poly-G trimming for NovaSeq/NextSeq). Source: `results/qc/fastp_trimming_summary.md`.
- Quantification, two ways:
  - salmon 1.10.0, index of transcripts with the genome as decoy, k = 31; `salmon quant -l A --validateMappings`.
  - STAR 2.7.11b (index with `--sjdbOverhang 100 --genomeSAsparseD 3`) + featureCounts (Subread, bioconda `[TODO: version]`);
    strandedness for featureCounts taken from the salmon library type (ISR/SR → `-s 2`, ISF/SF → `-s 1`, else 0).
- Library type detected: stranded (PRJDB17923, smokingMouse, PRJNA873087); unstranded IU (PRJNA1533848, PRJNA342656).
- Mapping (all 128 samples): salmon 75–94 %; STAR uniquely mapped 85–94 %; featureCounts assigned 70–82 %;
  salmon v featureCounts gene-level correlation ≥ 0.94 in every sample. Source: `results/qc/QC_review.md`, `New_start/README.md` §3-4.

Trimming per project (`results/qc/fastp_trimming_summary.md`):

| Project | Samples | Layout | Reads (median, M) | Reads kept (min/median) | Reads with adapter (median/max) |
|---|---|---|---|---|---|
| PRJDB17923 | 12 | SE 101 bp | 23.7 | 99.85 / 99.88 % | 2.6 / 5.7 % |
| PRJNA1175674 | 47 | PE 151 bp | 76.5 | 96.8 / 99.1 % | 39.5 / 45.7 % |
| PRJNA1533848 | 42 | PE 150 bp | 44.4 | 100.0 / 100.0 % | 5.3 / 6.9 % |
| PRJNA342656 | 12 | PE 100–102 bp | 62.1 | 94.8 / 97.0 % | 1.0 / 2.1 % |
| PRJNA873087 | 15 | PE 150 bp | 47.7 | 99.99 / 99.99 % | 4.4 / 5.1 % |

PRJNA873087: all base qualities = 30 (provider-filtered "clean data"); per-position quality cannot be judged.

## E. Sample quality control and decisions (`results/qc/QC_report.md`, `QC_review.md`)

- Checks: sex from Xist and Y-chromosome genes; outlier rule = median sample-to-sample correlation < median − 4 MAD within the
  comparison; PCA.
- Sex from data: PRJDB17923 matches the sample names; smokingMouse all female; PRJNA1533848 and PRJNA342656 male (NW4 unclear);
  PRJNA873087 WT: all nicotine female, all controls male (sex fully confounded with group).
- 17 samples flagged as outliers, three kinds (smokingMouse, PRJNA342656 age/batch split, mild flags elsewhere).
- Decisions (2026-11-19, researcher): (a) smokingMouse: 5 samples flagged both by us and by the authors' own QC left out of the main
  analysis (4053, 4060, 4063, FE1P3, FE3P2), all samples in a sensitivity analysis, pregnancy and flowcell as covariates;
  (b) PRJNA342656: all 12, age as covariate, each age also alone, and once without 7M-2; (c) all other samples kept.
  → These are decisions made after seeing QC data; to be stated as such in Methods.

## F. Differential expression (`New_start/03_nicotine/de/`)

- 15 analyses (`de/de_analyses.tsv`); each run on 2 count tables (STAR+featureCounts; salmon) × 2 methods (DESeq2; limma-voom).
- Genes: edgeR `filterByExpr` on group. Design `~ covariates + group`. DESeq2 Wald test; limma-voom with TMM, `eBayes`.
- DEG = Benjamini–Hochberg FDR < 0.05, no log2FC threshold (decision 2026-11-19); FDR < 0.10 as exploratory list.
- Primary result: STAR+featureCounts with DESeq2; the other three combinations for robustness.
- Software: R 4.3.3, DESeq2 1.42.0, edgeR 4.0.16, limma 3.58.1 (`de/results/DEG_report.md`).

DEG (FDR < 0.05), STAR+DESeq2 (and range over the 4 combinations). Source: `de/results/DEG_report.md`, `de_summary.tsv`.

| Analysis | n | STAR+DESeq2 | 4 combinations |
|---|---|---|---|
| HIP CPP | 5 v 5 | 0 | 0 |
| HIP withdrawal | 5 v 6 | 0 | 0–2 |
| PFC CPP | 5 v 5 | 2 (mt-Nd3, Tmem47) | 0–2 |
| PFC withdrawal | 5 v 6 | 0 | 0–5 |
| mPFC 18 d (PRJDB17923) | 6 v 6 | 3 (Fos, Arl4d, Tiparp) | 0–3 |
| smokingMouse nicotine | 12 v 8 | 0 | 0 (also with all samples) |
| smokingMouse smoking | 10 v 12 | 0 | 0–1 |
| PRJNA873087 WT | 4 v 4 | 132 | 39–132 (sex and time-of-day confounded) |
| PRJNA873087 DKO (apart) | 3 v 4 | 58 | 4–58 (clock genes) |
| PRJNA342656 APP/PS1 (apart) | 6 v 6 | 36 | 2–36 (Plin4 in all four) |

- Method agreement: log2FC correlation 0.95–0.99 (DESeq2 v limma-voom, same counts); 0.88–0.96 (STAR v salmon).
- FDR 0.10 instead of 0.05: no change in the nine wild-type nicotine analyses (`de/results/DEG_review.md`).
- p-value histograms: fewer genes with p < 0.05 than expected by chance in HIP, smokingMouse and PRJDB17923; a small excess at
  p < 0.001 in PRJNA1533848 PFC (31 and 51 genes v 17 expected).

## G. AD-model datasets (Table 2: `New_start/02_AD_models/Table2_AD_Mouse_HIP_PFC.xlsx`)

- 199 comparisons in 203 rows (8 rows = 4 cortex + hippocampus comparisons listed under both tissues); 182 records;
  3,261 distinct samples listed.
- By tissue and data: HIP mRNA 166 rows, PFC mRNA 23, HIP miRNA 12, PFC miRNA 2.
- By class: amyloid 134, tau 44, combined 20, tau seeding 3, ICV-STZ 1, Aβ injection 1.
- Removed (sheet Removed): Chinese-repository records (researcher's decision 2026-11-15), NanoString panels, unusable comparisons,
  cortex of unstated region.
- `[TODO]` processing in the new pipeline; results.

## H. Earlier, broader rodent analysis (branch `protocol-nd-ad-v1`; report `reports/ND-AD_Rodent_Report_2026-11-15_FA.pdf`)

Mouse and rat, all brain regions, salmon + limma-voom, 306 comparisons (~5,432 samples), 71 signatures (41 AD, 30 nicotine).
- AD signatures strong and reproducible (e.g. mouse HIP amyloid, 65 studies, 9,627 genes at FDR < 0.05).
- Nicotine signatures weak: 26 of 30 come from a single study; 20 of 30 have no significant gene.
- Shared genes (F1): no pair reached 10 genes (max 5); pathways (F2): none; WGCNA: 37 modules, 0 shared; miRNA: 0 shared.
- One genome-wide concordance (rat whole brain, chronic nicotine × ICV-STZ, r = +0.35, permutation p = 0.005) did not replicate in
  independent data (r = −0.08, p = 0.76).
- Possible use in the paper: supplementary / extension. `[TODO]` decide with the researcher (see `manuscript/outline.md`).
