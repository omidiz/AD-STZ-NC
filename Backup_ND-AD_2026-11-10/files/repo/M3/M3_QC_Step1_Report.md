# M3 Step 1: Technical QC of the ready-made count matrices (2026-10-22)

**Scope:** files, sample identities, integrity, sex, and tissue identity. **No differential expression (DE) was run** and no group-level results were examined.
**Script:** `M3/m3_qc.py`. Group/batch definitions are in `M3/design/*.json`; machine-readable output is in `M3/qc/*_qc.json`.

## 1. Files (provenance)

| Dataset | File | Source | md5 |
|---|---|---|---|
| GSE281803 | GSE281803_9FineRawcounts.txt.gz | GEO suppl | f0192609b8c9bf679f5b546afb52f46e |
| GSE137782 (WT) | GSE137782_wt-veh-vs-stz-protein-coding-gene-counts.csv.gz | GEO suppl | 054424e7137c2e297fba5ee40a32b720 |
| GSE137782 (MAVS-KO, Layer B) | GSE137782_4veh-vs-3stz-mavsko-protein-coding-gene-counts.csv.gz | GEO suppl | 114d596e550697c60fc8446b32ab8507 |
| PMID:39545064 | Table4.XLSX (Table S4) | Europe PMC PMC11560463 supplementary files | 506aafac1aa6e54f96b58abf6d9836e8 |

The series matrices for both GEO series were also downloaded, together with the four "+transposable elements" variant files and the WT-vs-muMT file of GSE137782.

## 2. Sample identity and the primary contrast

| Dataset | Primary contrast | Columns used | Columns dropped | Resolved issues |
|---|---|---|---|---|
| GSE281803 | Sham (3) vs STZ+IN saline (3) | 6 | 3 STZ+DFO | SRA has 9 runs = 9 GSM = 9 matrix columns, so the earlier "24 vs 9" discrepancy is closed (24 refers to the study's animals, not libraries). Two sequencing batches (M3B1/M3B2), balanced 2+1 per group. |
| GSE137782 WT | Veh (2) vs STZ (3) | 5 | — | Veh2 = WT-C-2 sequenced on two flowcells and merged (author-confirmed, C-02). GEO labels WT-C-1 as "untreated", but the author confirmed it was vehicle-injected. |
| GSE137782 MAVS-KO (B) | Veh (4) vs STZ (3) | 7 | — | **Correction:** the 14 MAVS-KO GSMs are 7 animals × 2 lanes. The independent N is **4 v 3**, not 8 v 6. Background strain is 129 (WT arm is C57BL/6J), so MAVS-KO is never pooled with WT. |
| PMID:39545064 | Sham (4) vs Model (4) | 8 | 4 CPGB | Use Ensembl IDs: 1,152 symbols are duplicated and 36 are blank, but the IDs are unique. |

## 3. Integrity

| Dataset | Rows | Missing | Negative | Non-integer | Duplicate IDs | All-zero rows |
|---|---|---|---|---|---|---|
| GSE281803 | 30,084 | 0 | 0 | 0 | 0 | 10,386 |
| GSE137782 WT | 45,232 | 0 | 0 | 0 | **88 symbols (207 rows; 0.3% of counts)** | 14,948 |
| GSE137782 MAVS-KO | 55,341 | 0 | 0 | 0 | 0 | 15,492 |
| PMID:39545064 | 20,057 | 0 | 0 | 0 | 0 (Ensembl) | 543 |

All four files are integer raw counts and are suitable for count-based DE. The duplicated symbols in GSE137782 WT are different loci that share a name; the rule for handling them goes into the SAP (summing them is proposed).

## 4. Per-sample QC

Expression values are CPM (counts per million). Marker sets:
- **HIP** (hippocampus): Prox1, C1ql2, Zbtb20, Neurod6
- **CB** (cerebellum): Gabra6, Cbln1, Car8
- **ChP** (choroid plexus): Ttr, Kl
- **Ychr** (Y chromosome): Ddx3y, Kdm5d, Uty, Eif2s3y

| Dataset | Library size (M) | Genes ≥10 counts | % mito | Sex (Y genes / Xist) | HIP | CB | Median r | Mild statistical outlier |
|---|---|---|---|---|---|---|---|---|
| GSE281803 | 10.0–13.9 | 13.9–14.3k | 10–14 | all male | 348–456 | 7–27 | 0.970–0.983 | Sham rat_100 (r = 0.970) |
| GSE137782 WT | 80–90 | 20.7–21.0k | 2.5–2.9 | all male | 1,368–1,653 | 7–12 | 0.990–0.993 | none |
| GSE137782 MAVS-KO | 18–24 | 22.1–23.1k | 2.4–3.1 | all male | 1,385–1,785 | 7–14 | 0.991–0.992 | none |
| PMID:39545064 | 9.6–11.3 | 14.0–14.3k | 2.9–3.5 | all male | 691–1,080 | 5–17 | 0.981–0.986 | Model4 (r = 0.981) |

- **Tissue:** every sample is hippocampal. Hippocampal markers are high, and cerebellar, hypothalamic and striatal markers stay at background levels.
- **Mild statistical outliers:** both flags are marginal (r ≥ 0.97) and are not reasons for exclusion. They are recorded for the SAP sensitivity analysis.

## 5. ⚠️ Main finding: choroid plexus contamination

Contamination with choroid plexus (ChP) is a known dissection artefact in hippocampal tissue. The whole ChP gene program moves together across samples (CPM):

| Gene | GSE137782 Veh1 / Veh2 | GSE137782 STZ1 / 2 / 3 | GSE281803 Sham 100 / 90 / 112 | GSE281803 STZ 91 / 101 / 127 |
|---|---|---|---|---|
| Ttr | 1,716 / 2,791 | 18 / 8 / 76 | 47 / 19,161 / 17,182 | 6,509 / 16 / 3,691 |
| Folr1 | 16 / 23 | 0.3 / 0.2 / 1.3 | 2 / 106 / 106 | 45 / 2 / 24 |
| Clic6 | 65 / 89 | 5 / 2 / 7 | 3 / 361 / 383 | 153 / 1 / 92 |
| Kcnj13 | 19 / 36 | 1.2 / 1.1 / 2.2 | 0.3 / 89 / 105 | 37 / 0.1 / 26 |

What this means for each dataset:
- **GSE137782 WT:** the contamination is **completely confounded with group**. Both vehicle samples carry ChP tissue and none of the STZ samples do. In a naive DE, about 50–200 ChP genes would come out as "decreased in STZ", and that would be an artefact. With 2 vs 3 animals, a covariate cannot be added.
- **GSE281803:** 4 of 6 samples are contaminated, spread across both groups (Sham 2/3, STZ 2/3). This adds noise but is not confounded with group.
- **PMID:39545064 and MAVS-KO:** essentially clean. Only one MAVS-KO Veh sample shows a small rise (Ttr 429 CPM).

**Proposal for the SAP (decision before DE, new item D-10):**
1. Define a ChP marker set before any DE, using a published ChP/ependymal reference list plus the genes above, with the version recorded.
2. In all datasets, compute a ChP score as the mean log-CPM of that set.
3. For GSE281803, include the ChP score as a covariate. As a sensitivity analysis, remove the ChP gene set instead.
4. For GSE137782 WT, remove the ChP gene set from F1/F2 and from the gene universe, and mark this cell as "contamination-confounded". Report a sensitivity analysis of F1 without this dataset, with MAVS-KO (B, clean) as descriptive support.
5. Apply the same check to every FASTQ dataset (GSE47474, PRJNA1533848) after quantification.

## 6. Decisions needed before DE (to add to the SAP)

| ID | Topic | Proposal |
|---|---|---|
| D-10 (new) | Choroid plexus contamination | Section 5 above |
| — | Duplicate symbols in GSE137782 | Sum counts per symbol (0.3% of counts). Use Ensembl IDs where available. |
| — | Batch in GSE281803 | Include `batch` (M3B1/M3B2) in the model if degrees of freedom allow. Otherwise report it as a limitation. |
| — | Mild outliers (GSE281803 rat_100; PMID:39545064 Model4) | Keep both. Add a leave-one-out sensitivity analysis. |
| D-07 | Minimum gene coverage | All four matrices have ≥13,900 genes at ≥10 counts, so any reasonable threshold is met. The final number still needs a date in the record. |
