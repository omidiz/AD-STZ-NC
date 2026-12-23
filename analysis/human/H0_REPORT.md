# Stage 1 (P0) report: feasibility of the human arm (version 2)

Run date: 2026-12-23 (UTC). Only metadata were read. No expression data were downloaded and no statistical test was run.
Protocol: `protocol_ND-AD` v1.6, section 5.3 (two-level gate) and section 14 (phase P0).
This version replaces the first P0 report (commit 33c2da2). It follows a full audit of the first run. Section 2 lists every error
found and fixed. Several numbers and two conclusions of the first report changed: the GWAS conclusion for nicotine dependence,
and the list of independent cohorts.

## 1. What was done

| Script | Task | Outputs |
|---|---|---|
| `H0_feasibility.py` | Reads 1606 human GEO series and classifies every sample by tissue, smoking status and diagnosis. The series come from search streams A, B, C1, C2, D and H1, plus four sample-level searches (smoking or AD, in brain or blood). | `H0_series.tsv.gz`, `H0_samples.tsv.gz` (one row per sample), `H0_cells.tsv.gz`, `H0_fields.tsv.gz`, `H0_gate_*.tsv`, `H0_streams.tsv`, `H0_summary.txt` |
| `H0e_arrayexpress.py` | Searches ArrayExpress (BioStudies) for expression studies that are not GEO copies, and reads their sample tables (SDRF). | `H0e_studies.tsv`, `H0e_gate_smoking.tsv`, `H0e_gate_AD.tsv` |
| `H0f_sra_biosample.py` | Searches SRA BioSample for human samples with smoking or AD attributes that are not in GEO, grouped by BioProject. | `H0f_projects.tsv`, `H0f_summary.txt` |
| `H0b_gwas_availability.py` | Queries the GWAS Catalog (API v2) by ontology trait (with child traits) for AD, nicotine dependence, smoking behaviour and other substance use disorders. | `H0b_gwas_studies.tsv` (4108 studies), `H0b_gwas_summary.txt` |
| `H0c_feasibility_matrix.py` | Rebuilds the cohorts from the sample table, gives each a data kind and a compartment, applies the hand curation, forms independence groups and applies the 5.3 gate. It also lists every GEO series with its decision. | `H0c_cohorts.tsv`, `H0c_matrix.tsv`, `H0c_disposition.tsv`, caches `H0c_platforms.tsv` and `H0c_series_info.tsv` |
| `H0c_curation.tsv` | Hand decisions: 93 entries for 72 series. Each entry is an exclusion, a corrected count, a diagnosis map, a compartment, a group label, a study focus or a note, and each gives its reason. | (input) |

Every search stream was retrieved in full: `retrieved` equals `count` in `H0_streams.tsv` for all ten streams. All 1606 series were read with no errors.

## 2. Errors found in the first run and fixed

**Smoking classification**

- About 12,000 samples coded `0`/`1` or with short codes (`S`, `NS`, `CS`, `Ex`, `FS`, `ES`, `Q`, `Ever`, `E`, `Active`) had fallen into "numeric" or "other". They are now read. A legend in the field name is used when there is one, e.g. "(0, 1 and 2, which represent never, former and current)".
- A smoking-history field could override the current-status field. Example: GSE30272 "smoke at death: No" with "history: Yes" is now a former smoker.
- "Ever smoker" had been counted as current. It is now its own category (`ever`), shown apart as the broad definition.
- Marijuana, maternal smoking, passive smoking and e-cigarette fields had been counted as smoking. They are now `exposure_other`.
- A sample with no smoking field is now searched in its title, source and description, e.g. "never smoker" or "ex-smoker". 1450 samples were labelled this way, and each is marked `text`.
- COPDGene (GSE158699, GSE171730): "current smoker: 0" means former smoker, not non-smoker. All participants have a smoking history. These two series now count as current v former only, and they form one group.

**Diagnosis classification**

- Vascular dementia had been counted as AD (GSE122063). Other dementias and other brain diseases are now `other_disease`.
- Abbreviated control labels (`CN`, `HC`, `NC`, `CTR`, `A`/`N`) had been missed, so GSE44768, GSE44771, GSE245823, GSE278723 and GSE218203 were lost. They are now read. The single-letter codes `A`/`N` are accepted only in a field named disease, disease status or diagnosis. In the first fix they were also read from "assessment group" in GSE124326, a bipolar disorder study, which was wrong.
- GSE48350: the controls carry no diagnosis field. A hand map now sets the samples with pathology fields as AD and the rest as controls.
- Series with only Braak, CERAD or plaque fields are now `pathology_only` and are listed for hand review (section 7).

**Tissue and cohort assembly**

- The hemisphere field (left/right) had been used as the tissue (GSE181982). Region fields now take priority (GSE5281 is fixed too).
- **Cohorts had been formed per raw tissue string.** Many series write the diagnosis into the source name, e.g. GSE15222 "Alzheimer's disease frozen cortical tissue" v "neuropathologically normal frozen temporal cortex". AD cases and controls then fell into different "tissues", and the series was lost. Cohorts are now rebuilt from the sample table, by series, platform and compartment. This recovered GSE15222 (176 AD v 187 controls), GSE129308, GSE226901 and GSE20681/GSE20686 (39 v 95), among others.
- **Donors counted twice.** A tissue string that holds both groups by itself stays its own row. This keeps the regions of one donor set apart (e.g. GSE84422, GSE181982). The GSE181982 SuperSeries holds both mRNA and small-RNA libraries of the same donors, so its counts were corrected by hand to 15 v 5 donors.
- iPSC-derived cells in culture (GSE245823), a mouse cell line (E-MTAB-11106), buccal cells on a CpG array (GSE61242) and a MitoChip resequencing array (GSE49160) are now excluded.
- Protein arrays (ProtoArray, SOMAscan) had been counted as plasma or serum expression. They are now "not usable: protein".

**GWAS search (H0b)**

- The first search used exact-match trait names and missed most studies (215 found). It now uses ontology traits with child traits (4108 found).
- **The first report said that no nicotine-dependence GWAS has open summary statistics. That was wrong** (section 9).
- GCST90012877 had been given as Wightman 2021. It is Schwartzentruber 2021. Wightman 2021 is GCST013197.

**Not yet verified, and still open:** claims in the first report on donor overlap that rest on series text and not on shared sample IDs. They are kept as notes in `H0c_curation.tsv` with "(check)".

## 3. Overall numbers

- GEO: 1606 series and 149,142 human samples; 394 series have a smoking field.
- What became of every GEO series (`H0c_disposition.tsv`; no series is dropped without a recorded reason):

  | Decision | Series |
  |---|---|
  | in a gate table (≥2 per group in brain or blood) | 354 |
  | labels present, but too few in one group | 357 |
  | no smoking field and no AD/control labels | 201 |
  | no brain or blood samples | 688 |
  | excluded by hand | 6 |
  | flagged for hand review (overlaps with the rows above) | 38 |

- Independence groups among the gate cohorts (GEO, ArrayExpress and SRA together):

  | Data kind | Smoking | AD |
  |---|---|---|
  | bulk expression (primary) | 86 | 103 |
  | small RNA | 22 | 20 |
  | single-cell / single-nucleus | 4 | 17 |
  | targeted panel | 1 | 3 |
  | not usable (methylation, DNA, protein, etc.) | 45 | 31 |

## 4. Gate 5.3 by compartment (bulk expression; counted in independence groups)

Rules used: an independence group joins cohorts that share ≥50% of GEO sample IDs, that are regions or cell types of one series,
or that carry the same hand group label (e.g. RA-MAP, HBTRC, AddNeuroMed, COPDGene, the AUD seven-region set).
Strict smoking = current v never/non-smokers. Broad = current or ever v never/non-smokers.
Level 2 = ≥2 groups per condition and at least one group per condition with ≥20 in the smaller arm.
Level 1 = one group per condition with ≥20 in the smaller arm.

| Compartment | Smoking: largest independent groups (current v non) | AD: largest independent groups (AD v control) | Gate (strict) |
|---|---|---|---|
| **Whole blood** | GSE324136 (156 v 472); GSE120906/8 (77 v 76, altitude study); GSE15289 (74 v 211); GSE177034 (66 v 130); GSE138974 (48 v 51, smoking study); GSE23515 (47 v 48); GSE20681/6 (39 v 95, CAD); PRJNA949611 (39 v 99, SRA only). 30 groups, 16 with ≥20. | GSE140829 (204 v 249); AddNeuroMed GSE63060/61/63 (139 v 134); GSE248417/23 (98 v 98); GSE85426 (90 v 90); E-MTAB-16535 (76 v 73); GSE249477 (41 v 21). 15 groups, 7 with ≥20. | **Level 2 (to confirm)** |
| **PBMC / leukocytes** | GSE274848 (66 v 99, HIV, repeated samples); RA-MAP (63 v 82); GSE55962 (66 v 40, COPD); GSE42057 (35 v 100); GSE21862 (30 v 114); GSE13255 (36 v 28). 16 groups, 6 with ≥20. | GSE226602 (56 v 44); GSE122438 (40 v 29); GSE153104 (27 v 28); E-MTAB-6094 (22 v 13). 9 groups, 3 with ≥20. | **Level 2 (to confirm)** |
| **Prefrontal / frontal cortex** | GSE253155 (50 v 46, AUD study); GSE30272 (adults 42 v 119); GSE174409 (20 v 17, OUD study); GSE102556 (19 v 14, MDD study); GSE181982 (15 v 5 donors, AUD). 6 groups, 2 with ≥20. | GSE33000 + GSE44770 (HBTRC, 310 v 157); GSE313307 (113 v 89); GSE297551 (30 v 30); GSE140841 (37 v 27); GSE118553 (40 v 23); GSE254205 (54 v 23); GSE84422 (MSBB). 22 groups, 8 with ≥20. | **Level 2 (to confirm).** The only brain region that passes. |
| Nucleus accumbens | GSE171936 (50 v 171); GSE253155 (54 v 44); GSE102556 (19 v 14); GSE181982; GSE20568 (10 v 10) | GSE84422 only (38 v 13) | Below Level 1 (AD side) |
| Temporal cortex | GSE68559 only (4 v 3) | GSE132903 (97 v 98); GSE125583 (219 v 70); GSE261775 (44 v 50); GSE95587 (84 v 33); GSE109887; GSE118553 | Below Level 1 (smoking side) |
| Hippocampus | GSE44456 (18 v 12, alcohol); GSE102556 subiculum (18 v 12); GSE181982 (15 v 5) | GSE278723 (74 v 64); GSE48350 (19 v 43); GSE84422 (45 v 15) | Below Level 1 |
| Entorhinal cortex | none | GSE118553; GSE140841; GSE48350 | Below Level 1 |
| Parietal, occipital, cingulate, insula | GSE102556 (19 v 14) | GSE44771 (HBTRC visual cortex); GSE48350; GSE148822; GSE84422 | Below Level 1 |
| Striatum, amygdala, cerebellum, midbrain | small only (GSE181982 15 v 5; GSE225158 7 v 3) | GSE44768 (HBTRC cerebellum 129 v 101); GSE84422; small | Below Level 1 |
| Plasma / serum (mRNA) | small only (12 v 6) | GSE350859 (25 v 50); E-MTAB-11103 (28 v 20, miRNA) | Below Level 1 |
| Brain, region not stated | E-MTAB-2325 (8 v 10, ALS study) | GSE15222 (176 v 187, mixed cortex); GSE218203 (43 v 102) | Not a region; not gated |

"To confirm" means the counts are from metadata rules. They must be confirmed by hand (stage 2) before the gate is final.

## 5. Key findings

1. **No open AD cohort records smoking at sample level.** Across all 103 AD bulk-expression groups, in brain and in blood, not one
   sample has both an AD/control label and a smoking label. A direct AD × smoking test inside one cohort is therefore not possible
   with open data. It needs controlled-access cohorts (section 8).
2. **Smoking in brain comes mostly from studies of other disorders:** alcohol (GSE253155, GSE44456, GSE181982), opioids
   (GSE174409) and depression (GSE102556). Only GSE171936 (NAc) and GSE30272 (DLPFC) are not designed around another disorder.
3. **Smoking within controls only.** Few cohorts have ≥20 current and ≥20 non-smokers among their own controls:
   - brain: GSE253155 (NAc 24 v 23; DLPFC 24 v 22);
   - blood: GSE55962 (42 v 40), GSE13255 (34 v 24), GSE324136 (27 v 30), GSE19738 (27 v 21), GSE20189 (27 v 21) and GSE252168 (145 v 35).
4. **Region match with the rodent model is weak.** The hippocampus and the temporal and entorhinal cortex have strong AD cohorts
   but almost no smoking cohorts in humans. The cross-species comparison (H4) in these regions is exploratory only.

## 6. Beyond GEO

- **ArrayExpress:**
  - 18,199 search hits gave 3830 expression studies that are not GEO copies, and 1066 sample tables were read.
  - New cohorts: E-MTAB-16535 (PBMC RNA-seq, 76 AD v 73 controls), E-MTAB-6094 (PBMC, 22 v 13), E-MTAB-13809 (PBMC, 18 v 8), E-MTAB-11103 (plasma miRNA, 28 v 20), E-MTAB-14179 (PFC and cerebellum, small) and E-MTAB-5621 (monocytes, 12 current v 40 non-smokers).
  - No new large smoking cohort was found.
- **SRA BioSample (without GEO):**
  - 19,959 smoking and 7700 AD BioSamples were read.
  - One new expression cohort: PRJNA949611 (whole blood RNA-seq, 39 current v 99 non-smokers).
  - The AD BioSamples are mostly DNA sequencing (e.g. ADSP) with no expression and no control label.

## 7. Flagged for hand review (stage 2)

`H0c_disposition.tsv`, column `hand_review` (38 series). The important ones:

- **Braak-staged cohorts** without a clinical diagnosis: GSE131617 (426 samples), GSE263468 (244), GSE29378 (63, hippocampus), GSE106241 (60, temporal cortex), GSE264648 (49) and GSE273787 (44). They can enter as a pathology contrast (e.g. Braak V–VI v 0–II), not as AD v control.
- **Smoking codes without a legend:**
  - GSE114043 (blood, 257; pack-year categories 0/1/2);
  - GSE253782 (blood, 77; 0/1/2);
  - GSE50011 (PBMC, HIV; 1/2/3);
  - GSE63087 (blood small RNA; 1/2/3).
  The paper must be read before these are used.
- **Group labels to read from the paper:** GSE136243 (plasma ex-RNA; AD, "C" and "N").
- **Counts to confirm:** GSE226901 (laser-captured microregions; about 10 v 8 donors); GSE274848 (repeated samples per subject).
- **Possible donor overlap without shared sample IDs:** GSE253155, GSE171936 and GSE30272 (LIBD / NIMH brain collection); HBTRC GSE44768, GSE44770 and GSE44771 (treated as one group); the AUD seven-region set GSE181982 and GSE180722 (treated as one group).

## 8. Controlled-access cohorts (not read; to verify at the source)

| Resource | Expression | Smoking variable | Access |
|---|---|---|---|
| ROSMAP (Rush) | DLPFC RNA-seq, other regions, single-nucleus | `smoking_bl` (baseline smoking, RADC codebook) | AD Knowledge Portal (Synapse) and RADC data request |
| GTEx | many brain regions, whole blood | MHSMKSTS (yes / no / unknown), MHSMKTP; current v former incomplete | dbGaP phs000424 |
| ADNI | blood (Affymetrix U219) | not confirmed; check the LONI data dictionary | ADNI / LONI application |
| CommonMind, LIBD (BrainSeq), MSBB, Mayo RNA-seq | brain RNA-seq | to check in each data dictionary | Synapse / dbGaP / LIBD |

Sources: https://www.radc.rush.edu/docs/var/standardDatasetVariables.htm,
https://www.synapse.org/Synapse:syn2580853/discussion/threadId=9821, https://pmc.ncbi.nlm.nih.gov/articles/PMC11023923,
https://pmc.ncbi.nlm.nih.gov/articles/PMC7541709.
ROSMAP and GTEx are the only known resources where AD (or ageing) and smoking are recorded on the same donors.

## 9. GWAS availability (corrected)

Open full summary statistics in the GWAS Catalog (largest; full list in `H0b_gwas_summary.txt`):

- **AD:**
  - Uffelmann 2026 GCST91006198 (AD or parental history, N≈2.45M);
  - Belloy 2024 GCST90444373 (N≈1.15M);
  - EADB 2026 GCST90704647 (N≈1.12M);
  - Wightman 2021 GCST013197 (N≈763k);
  - Bellenguez 2022 GCST90027158;
  - Schwartzentruber 2021 GCST90012877;
  - Jansen 2019 GCST007320.
- **Nicotine dependence (open, unlike the first report said):**
  - tobacco use disorder (PheCode 318) in UK Biobank: Zhou 2018 GCST90435893 (N≈399k) and Karczewski 2025 GCST90693050 / GCST90691956 (N≈410k);
  - ICD-10 F17 nicotine dependence: Backman 2021 GCST90079797 and related. This is exome-based, so of limited use for LDSC and MAGMA.
- **Nicotine dependence, not open in the Catalog:** Toikumo 2024 TUD GCST90708780 (N≈899k), Rajagopal 2023 GCST90308686 (N≈533k), Quach 2020 FTND GCST011754. These may be on consortium sites or on request.
- **Smoking behaviour:**
  - GSCAN 2019 (Liu 2019): initiation GCST007474 (N≈1.23M), cigarettes per day GCST007459, cessation GCST007460 and age of initiation GCST007458;
  - Karlsson Linnér 2019 GCST007327;
  - GSCAN 2022 (Saunders 2022, N up to 3.4M) is not open in the Catalog.
- **Other SUD (for S1):**
  - open: Lai 2025 SUD GCST90704953 (N≈1.5M), Sakaue 2021 substance dependence and UK Biobank alcohol PheCodes;
  - not open: Levey 2023 CUD, Deak 2022 OUD and Zhou 2020 PAU.

Conclusion: the genetics layer (LDSC, MR, MAGMA, TWAS) is feasible for AD, smoking behaviour and tobacco use disorder with open
files. The larger TUD meta-analysis (Toikumo 2024) would add power if it can be obtained.

## 10. Summary for decision

- **Primary compartments:**
  - **blood** (whole blood and PBMC) at Level 2, with many large cohorts in both conditions; it fits the biomarker aim;
  - **DLPFC** is the only brain region at Level 2, still to be confirmed (one of its two large smoking cohorts is from an AUD study).
- **NAc** serves as the smoking source signature (role D), projected onto AD cohorts. It is not a same-tissue conjunction test.
- **AD × smoking on the same donors** is possible only with controlled-access data (ROSMAP; GTEx for ageing without AD). This is a decision for the supervisor.
- **Genetics layer:** ready with open files.

## 11. Next step (stage 2, only after approval)

Full PRISMA screening of the gate cohorts:

- hand check of region, diagnosis and smoking coding (starting with section 7);
- donor-overlap check by donor ID;
- inclusion and exclusion criteria.

Then freeze the plan with a dated commit and write protocol v1.7.
