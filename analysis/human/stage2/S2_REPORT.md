# Human arm, stage 2 (P2): search, screening and inventory — report

Protocol: `protocol_ND-AD` v1.6 (sections 5.3, 5.4, 6, 7 and 14). Criteria: `S2_criteria.md` v1.1. Date: 2026-12-30.
Metadata only: no expression values were opened at any step of stage 2.

**Status: draft, screens complete.** Screens 1 to 3 are done for every record, including the hand screening of the 488 records that
passed Screen 1 as "uncertain" (section 10) and the Screen 3 of the 34 records added on 2026-12-30 (Kaggle round 5). What is left
before stage 2 closes is listed in section 11.

The hand screening and its Screen 3 changed the gate in one place: whole-blood miRNA is now Level 2 (GSE63087). They also added
GSE80696, an AD pathology cohort in the nucleus accumbens (NIA-Reagan scores for 26 donors).

## 1. Summary

- **Records:**
  - 36228 unique dataset records were screened, from 22 search routes.
  - 92 records are included (INCL) and 101 are uncertain (UNC).
  - The included records form 27 independent smoking groups and 50 independent AD groups.
  - 482 controlled-access records (dbGaP, EGA, Synapse, GSA-Human, CNGBdb) are listed. They are not used (protocol 12: open data only).
- **Gate (protocol 5.3), bulk mRNA, counted in independence groups:**
  - **Whole blood: Level 2.** 12 independent smoking groups (current v never or non-current) and 5 AD groups. Level 2 holds for
    current v never alone too.
  - **DLPFC (BA9/46): Level 2.** Smoking: GSE30272 (BrainCloud) and GSE253155 (LIBD). AD: HBTRC, GSE140841 and MSBB. With current v
    never alone it is Level 1, because GSE253155 is current v non-current. A possible donor overlap between BrainCloud and LIBD must be
    ruled out in P3 (BANK).
  - **PBMC: Level 1.** One INCL smoking group (GSE55962) and 3 AD groups.
  - **CD4 and CD8 T cells: Level 1.** AD has only one cohort (GSE153104, memory T cells).
  - **Below Level 1:** every other brain region, including the nucleus accumbens. There the smoking side is strong (LIBD, 50 v 171), but
    AD has only MSBB with 13 controls. A second AD candidate was found by the hand screening: GSE80696 (Rush, 26 donors with NIA-Reagan
    scores 1 / 2 / 3 in 3 / 14 / 9, AD-PATH, INCL; a loneliness study, STUDYFOCUS). AD-PATH does not count for the AD-C gate.
- **No AD cohort has smoking per donor** in open data: not in GEO / ArrayExpress fields, not in open papers, not in supplementary tables.
  So the joint smoking and AD analysis is cross-cohort in the same tissue (F1 and F2 overlap of two signatures). Controlled-access
  cohorts with smoking per donor (ROSMAP) are outside the protocol (section 12).
- **Brain smoking data are scarce:**
  - three INCL records (GSE30272, GSE171936, GSE253155), in two independence groups;
  - every other brain smoking series is small or comes from an alcohol, opioid or depression study (STUDYFOCUS).

## 2. What stage 2 did

| Step | What | Where | Outputs |
|---|---|---|---|
| S2a | Search completion: Europe PMC accession mining (smoking and AD queries), OmicsDI, CNCB-NGDC, CNGBdb, Expression Atlas, GEO and BioProject prefilters, SuperSeries links | Kaggle, round 1 | `S2a_search_log.tsv`, `S2a_records.tsv` |
| H0 / H0e / H0f | GEO series and sample searches (Appendix A), ArrayExpress / BioStudies sample tables, SRA BioSample | Kaggle, rounds 1, 2 and 4 | `../H0_*`, `../H0e_*`, `../H0f_*` |
| Screen 1 | Title, summary and record metadata, by rule plus 658 hand decisions (264 GEO and other records, 394 S2a and SRA records) | Kaggle (rule) + session (hand) | `S2_screen1.tsv`, `S2_screen1_hand.tsv` |
| Screen 2 | Sample-level audit (`S2b_sample_audit.py`: 114477 samples, cohort rows, donor overlap), then hand review of every cohort with at least 10 donors per arm and of every brain smoking record | Kaggle + session | `S2b_*`, `S2_screen2_hand.tsv` |
| Screen 3 | Papers, full text and supplementary tables (`S3_paper_audit.py`: 313 records, 291 with a paper), then hand decisions | Kaggle, round 3 + session | `S3_*`, `S2_screen3_hand.tsv` |
| Build | Cell map, independence groups, cells and provisional roles, gate, PRISMA, workbook (`S2_build.py`) | session (about 1 s) | `S2_cell_map.tsv`, `S2_groups.tsv`, `S2_cells.tsv`, `S2_gate.tsv`, `S2_prisma.tsv`, `S2_prisma.svg`, `ND-AD_human_stage2_workbook.xlsx` |

All screens were done by one reviewer. The reason for each decision is recorded (protocol 7; reported as a limitation).

## 3. PRISMA 2020 flow

Diagram: `S2_prisma.svg`. Counts: `S2_prisma.tsv` (sheet PRISMA of the workbook).

| Stage | Records |
|---|---|
| Found, summed over 22 routes (a record can come from several) | 44503 |
| Duplicates removed | 8275 |
| **Screened at Screen 1** | **36228** |
| Excluded at Screen 1 | 35212 (HX01 15192, HX02 13878, HX09 2442, HX05 2397, HX07 478, HX11 359, HX06 351, HX03 98, HX08 16, HX04 1) |
| Linked to another record (LINK; mostly copies and BioProjects of GEO series) | 181 |
| Controlled access, sought but not retrieved (PEND) | 482 (dbGaP 233, EGA 176, Synapse 67, GSA-Human 3, CNGBdb 2, dbGaP through a BioProject 1) |
| **Passed to Screen 2** | **353** (INCL 302, UNC 51) |
| Evidence map only (MAP: eligible, fewer than 10 donors in an arm; all hand-checked) | 120 |
| Screen 2 hand review: LINK / EXCL / duplicate | 25 / 14 (HX09 8, HX03 4, HX02 1, HX04 1) / 1 |
| **Assessed at Screen 3** | **193** (Screen 2 INCL 81, UNC 111; added by hand 1) |
| Excluded at Screen 3 | 0 |
| **Included (INCL)** | **92** records (3 of them S1 controls) |
| Uncertain (UNC, to resolve in P3) | 101 records |

## 4. Inventory (records, then independence groups)

Bulk mRNA unless stated. INCL / UNC.

| Contrast | Brain | Blood | miRNA (M1) |
|---|---|---|---|
| SMK-CN (current v never) | 1 (1) / 11 (2) | 10 (10) / 6 (5) | blood 2 / 2; brain 0 / 1 |
| SMK-CNC (current v non-current) | 2 (1) / 5 (5) | 8 (8) / 17 (17) | blood 1 / 4 |
| SMK-CF (current v former) | — | 3 (2) / 1 (1) | — |
| SMK-EN (ever v never) | — | 2 (2) / 12 (12) | blood 0 / 4 |
| SMK-INT (cessation trial) | — | 1 (1) / 0 | blood 1 / 0 |
| AD-C (AD v controls) | 25 (23) / 6 (6) | 8 (8) / 3 (3) | blood 8 / 2; brain 2 / 2 |
| AD-MCI | — | 1 (1) / 0 | blood 2 / 0 |
| AD-PATH (pathology stage) | 6 (6) / 1 (1) | — | — |

Single-cell AD brain records (7 UNC, 2 AD-PATH) are a cell-type reference (protocol 6.2). Sorted or micro-dissected brain fractions
(5 AD-C UNC, with the brain microvessels of GSE45596) are kept apart from bulk tissue. The 7 other-substance-use records of the hand
screening (cell S1: alcohol, cocaine, opioids; 3 INCL, 4 UNC) are specificity controls and are not counted here.

## 5. Gate (protocol 5.3)

Counted in independence groups, bulk mRNA. "Smoking" = SMK-CN or SMK-CNC (blood: "smokers v non-smokers", protocol 6.2).
"Clean ≥ 20" = INCL, not CONFOUNDED, and at least 20 donors in the smaller arm. For STUDYFOCUS records, the within-control arms count.
Full table: `S2_gate.tsv`.

| Tissue | Smoking groups: INCL / clean ≥ 20 / with UNC | AD-C groups: INCL / clean ≥ 20 | Level | SMK-CN only |
|---|---|---|---|---|
| Whole blood | 12 / 6 / 24 | 5 / 4 | **Level 2** | Level 2 |
| DLPFC (BA9/46) | 2 / 1 / 5 | 3 / 2 | **Level 2** | Level 1 |
| PBMC | 1 / 1 / 8 | 3 / 2 | **Level 1** | below Level 1 |
| CD4 T cells | 3 / 2 / 4 | 1 / 1 | **Level 1** | Level 1 |
| CD8 T cells | 3 / 2 / 4 | 1 / 1 | **Level 1** | Level 1 |
| Nucleus accumbens | 1 / 1 / 6 | 1 / 0 | below Level 1 | below Level 1 |
| Frontal cortex, other or unstated subregion | 0 / 0 / 2 | 7 / 3 | below Level 1 | below Level 1 |
| Hippocampus | 0 / 0 / 4 | 5 / 0 | below Level 1 | below Level 1 |
| Temporal cortex | 0 / 0 / 1 | 11 / 5 | below Level 1 | below Level 1 |
| Cerebellum | 0 / 0 / 2 | 3 / 2 | below Level 1 | below Level 1 |

**miRNA (M1):**

- whole blood: **Level 2** (smoking: GSE223043 and GSE63087, the Beijing truck-driver study with 47 current v 69 never smokers;
  AD: GSE248422 and GSE46579). With current v never alone it is Level 1;
- plasma and serum: below Level 1 until the UNC records are resolved;
- the largest candidate is GSE117064: serum, 288 v 1324, YESNO; its paper is not open, so current v ever smoking is not known.

**Notes.**

- `S2_gate.tsv` also gives the level if every UNC record were confirmed. This is an upper bound only. In several brain regions it rests
  on cohorts of 4 v 3 or 15 v 5.
- Protocol 5.2 expected the nucleus accumbens and the DLPFC as the primary brain compartments, and whole blood for blood.
  - The metadata support the **DLPFC and whole blood**.
  - The **nucleus accumbens fails on the AD side**. Its smoking side (LIBD) stays usable as a secondary cell, with the AD comparison
    from other regions labelled exploratory.
- The gate was assessed from metadata only, before DE, and no tissue was chosen by results (protocol 5.3).

## 6. Provisional roles (protocol 5.4)

`S2_cells.tsv` (sheet Analysis_cells) has one row per contrast × tissue × data kind × independence group.

**How the roles are given**

- The default rule of protocol 5.4 is applied to the INCL groups of each cell. Groups are ordered by effective size (the smaller arm;
  for STUDYFOCUS records, the within-control arm). Roles are then given in the order D, T, D, T, R, then D for the rest.
- UNC groups have role U. CONFOUNDED groups have role S (sensitivity or S1 only).
- The SAP (P3) fixes the final roles, with reasons, before any DE.

**Main cells**

| Cell | D | T | R |
|---|---|---|---|
| SMK-CN whole blood | PMI cohorts (E-MTAB-5278/5279, TOBACCO), GSE47415, GSE20686\*, GSE87650\* | E-MTAB-12751, GSE20189\* | GSE68549 |
| SMK-CNC whole blood | GSE15289, PRJNA949611\* | GSE23323, GSE27272 | GSE305086 |
| AD-C whole blood | GSE140829, GSE85426 | AddNeuroMed (GSE63061), GSE249477 | GSE352256 |
| SMK-CN DLPFC | GSE30272 | — | — |
| SMK-CNC DLPFC | GSE253155\* | — | — |
| AD-C DLPFC | HBTRC (GSE33000), MSBB (GSE84422) | GSE140841 | — |
| SMK-CNC PBMC | GSE55962 | — | — |
| SMK-CN whole-blood miRNA | GSE63087\* | — | — |
| SMK-CNC whole-blood miRNA | GSE223043 | — | — |
| AD-C whole-blood miRNA | GSE248422, GSE46579 | — | — |
| AD-C PBMC | GSE226602, E-MTAB-6094 | GSE153104 | — |

\* STUDYFOCUS: used only through the within-control or adjusted contrast.

**What this means for the hypotheses**

- T cohorts exist for both conditions only in whole blood. So the biomarker test (H6) is testable in whole blood only. In the DLPFC,
  H6 is "not testable" (protocol 14), not negative.
- Small T cohorts (for example GSE27272, 19 v 46) may not be worth holding out. The SAP should decide with a power argument.

## 7. Independence groups

158 groups for 192 records (`S2_groups.tsv`). Two accessions are not two cohorts (protocol 5.4).

**Hand groups with a reason**

- HBTRC (4 records, 3 regions);
- Banner Sun Health;
- AddNeuroMed;
- LIBD NAc / DLPFC (about 16 shared donors);
- NSW TRC alcohol series (GSE161986, GSE44456, GSE62699);
- the 8-region alcohol study GSE181982 (11 records);
- COPDGene; CEDAR; the PMI cohorts; NIEHS-CRU; the Wistar lung-nodule study;
- CHASRS (Cole; one cohort measured in 5 years);
- the Japan Tobacco switching study (GSE329249 miRNA and GSE328687 mRNA, the same donors);
- MACS Los Angeles (GSE50011 and GSE104640, HIV monocytes, the same cohort and lab);
- the SuperSeries GSE97474, GSE248423 and GSE243750.

**Possible overlaps to check in P3** (flag BANK)

- BrainCloud (GSE30272) v LIBD (GSE171936, GSE253155): the same brain collection, inherited by LIBD.
- GSE117064 v GSE113740: the same Japanese serum biobank pattern.

## 8. Main findings and limitations

1. **Joint smoking and AD data do not exist in open data.** The integration is cross-cohort within a tissue.
   - The only known route to a within-cohort test is ROSMAP (Rush): DLPFC RNA-seq with baseline smoking (`smoking_bl`), through the AD
     Knowledge Portal and a RADC data request (`../H0_REPORT.md`). Protocol section 12 rules it out: since April 2025 NIH blocks its
     controlled-access repositories for institutions in Iran, so controlled-access data are not used. This is reported as a limitation.
   - The 482 PEND records (sheet Controlled_access) are listed by accession for the same report. Most Synapse entries have no title.
   - The hand screening found three more controlled-access cohorts, also not used: PRJCA068672 (GSA-Human; CD14 monocytes, AD 37 v
     cognitively normal 40, amyloid PET), PRJNA972172 (dbGaP phs003300; plasma EV small RNA, AD 33, MCI 38, normal 72) and PRJCA016717
     (GSA-Human; RNA of smokers v non-smokers, tissue to confirm).
2. **Brain smoking cohorts are few and mostly come from other studies.**
   - The two INCL groups are BrainCloud and LIBD. The others come from alcohol, opioid or depression studies with small within-control
     contrasts.
   - Cause of death, agonal state and the main disease of each study need care (protocol 8.4).
3. **Smoking definitions.**
   - Many blood records code smoking as yes / no or 0 / 1 without a definition (flag YESNO; cell SMK-CNC until the paper is read).
   - 19 records still lack a definition (CHECK-DEF), mostly blood records whose paper is not open.
4. **Tobacco industry (D-25).** Five records are flagged TOBACCO: E-MTAB-5278, E-MTAB-5279 and E-MTAB-12751 (PMI), and GSE329249 /
   GSE328687 (Japan Tobacco; cell SMK-INT). A sixth match (GSE63087) was false: a cited author named Gallaher. They are recorded
   and reported, with no separate sensitivity analysis.
5. **Data access.**
   - 35 records have closed papers (NOT-OPEN).
   - 17 have no primary paper (NO-PAPER); their definitions rest on the record only.
6. **One reviewer** for all screens; no second reviewer is available (protocol 7).

## 9. Corrections made while building this report (2026-12-30)

- **Smoking coded yes / no or 0 / 1** ("ever" v "non", no "current") gave no cohort row in S2b. So 19 records that passed Screen 1 (INCL)
  dropped out of Screen 2 unseen.
  - Examples: GSE117064 (serum miRNA, 288 v 1324), GSE124326 (whole blood, 113 v 335), GSE104640, GSE132607.
  - S2b now gives these an SMK-CNC row with flag YESNO (criteria section 4), rebuilt offline: +24 cohort rows.
  - The 16 records with at least 10 per arm have Screen 2 hand rows (UNC) and wait for their Screen 3 harvest (flag S3-PENDING; Kaggle
    round 5). The 3 smaller ones are in the evidence map.
- **Generic donor labels** ("patient11", "ad10", "c140") had joined unrelated series as donor-ID overlaps, for example the Hisayama
  series GSE36980 and GSE48350. They are ignored now: −3 false pairs. The CEDAR IDs are kept.
- **`S2b_files.tsv`** kept 31 old error rows next to their retried rows; they are removed.
- **The Screen 2 disposition is computed per record** (`S2_screen2_disposition.tsv`). This showed that 488 Screen 1 UNC records have no
  hand decision. They were then hand-screened (section 10).
- **SRA projects ignored hand decisions** in `S2_screen1.py`, and passed any project with a cohort row, even one with DNA data only.
  Both are fixed: hand decisions now apply to SRA projects, and the SRA rule has the same data-kind check as GEO. Three DNA projects
  (PRJNA217892, PRJNA422489, PRJEB45628) had been INCL; they are EXCL HX09 now.
- **S2b split one AD cohort by region.** When a series has no donor ID, S2b splits its rows by brain region (so that one row holds
  one sample per donor). In GSE15222 (Webster 2009) the AD samples have no region while the controls do (temporal 138, frontal 40,
  other 9), so the split left 176 AD v 6 controls and the record fell into the evidence map. It is now a Screen 2 UNC record
  (176 v 188, flag REGION-MIX). A check of every record found no other case: the other split rows are the same donors in several
  regions or cell types, as intended.
- **Data-type check (start of P3).** Five records were not expression data: E-MTAB-10600, E-MTAB-11279 and E-MTAB-13006 are DNA
  methylation arrays, E-MTAB-6666 is CEDAR genotyping (CEDAR expression is E-MTAB-6667: six cell types, no whole blood), and GSE114043
  is a serum protein array. All are EXCL HX09 now. CEDAR had held a T role in SMK-CNC whole blood; whole blood stays Level 2.
  GSE241957 is a targeted NanoString panel (flag TARGETED: supporting role only, protocol 6.1).
- **Data-type check, P3 batch 2 (2026-12-30).** GSE297551 is DART-seq (an m6A editing assay on enzyme-treated RNA; 19 v 19
  donors), not expression profiling: EXCL HX09. GSE97474 holds miRNA counts (miRBase), so its whole-blood SMK-CN cell is a miRNA
  cell (M1), not mRNA. The expression part of the SuperSeries GSE87650 is GSE86434 (the other two sub-series are methylation).
- **Role rule.** `S2_build.py` gave the second of two cohorts the role T. Protocol 5.4 says that with 1 or 2 cohorts all are D; fixed
  (affects small cells only, e.g. AD-C whole-blood miRNA, SMK-CN monocytes).
- **`S2_screen1_hand.tsv` had two rows for 52 records**: an early UNC row and a later decision. The later row was the one applied; the
  early rows are removed.

## 10. Hand screening of the records that passed Screen 1 as uncertain (2026-12-30)

One reviewer. Each decision and its reason is in `S2_screen1_hand.tsv` (reason starts "Hand screening 2026-12-30") and, for records
sent on, in `S2_screen2_hand.tsv`. The record, its sample fields (S2b) and, where needed, NCBI / ENA / BioSamples / NGDC pages were read.

| Records | EXCL | LINK | PEND | Sent to Screen 2 |
|---|---|---|---|---|
| 94 GEO records flagged at Screen 1 | 63 | 2 | 0 | 29: UNC 10, S1 6, MAP 13 |
| 390 S2a records (ArrayExpress 273, BioProject 107, CNGBdb 10) and 4 SRA records | 205 | 178 | 6 | 5: UNC 1, S1 1, MAP 3 |

- **EXCL codes, S2a and SRA:** HX09 67 (41 PRIDE proteomics records, DNA, metagenomes), HX01 51, HX03 34, HX05 20, HX02 16, HX08 16
  (BioProjects cited in papers but not public at NCBI), HX07 1.
- **LINK:** 141 ArrayExpress copies (E-GEOD) of GEO series excluded at Screen 1, and 37 BioProjects of GEO series that are already
  screened (for example PRJNA413568 = GSE104704).
- **New decision MAP** (criteria section 4): eligible, but fewer than 10 donors in an arm or a CONFOUNDED contrast. The record stays in
  the evidence map and does not go to Screen 3.
- **New cell S1** at Screen 2: other substance use v controls (protocol S1), used as specificity controls: GSE189139 (DLPFC, alcohol),
  GSE182321 (BA9, UTHealth), GSE67281 (cocaine, ventral midbrain), GSE336954 (amygdala, alcohol), GSE277313 (caudate, alcohol),
  GSE240457 (ventral midbrain, opioids) and PRJNA492904 (midbrain, opioid users 30 v controls 20).
- **Candidates sent to Screen 3** and their Screen 3 decisions (2026-12-30, after Kaggle round 5; 13 records with paper errors were
  retried in the session):

| Record | Screen 3 | Cell | Tissue | Donors | Note |
|---|---|---|---|---|---|
| GSE104704 | INCL | AD-C | lateral temporal lobe | 12 v 10 | Braak V-VI and CERAD C v CERAD 0 |
| GSE80696 | INCL | AD-PATH | nucleus accumbens | 26 | NIA-Reagan; STUDYFOCUS (loneliness); Rush donors (BANK with ROSMAP) |
| GSE90828 | INCL | AD-MCI | plasma miRNA | 23 v 30 | amnestic MCI (Petersen) |
| GSE45596 | UNC | AD-C | brain microvessels | about 20 v 20 samples | paper not open |
| GSE63087 | INCL | SMK-CN | whole-blood miRNA | 47 v 69 | codes 1 / 2 / 3 = never / former / current from the paper's counts; two visits |
| GSE50011 | INCL | SMK-CN | monocytes | 18 v 21 | codes resolved from the paper; all HIV-positive (MACS) |
| GSE104640 | UNC | SMK-EN | monocytes | 150 v 52 samples | 'smoke 1' = former + current; MACS, one group with GSE50011 |
| GSE13850 | UNC | SMK-CNC | B cells | 20 smokers | the 20 non-smokers are unlabelled, probably from GSE7429 |
| GSE114043 | UNC | SMK-EN | serum | pack-year groups | legend does not match the paper (CODES) |
| GSE329249, GSE328687 | INCL | SMK-INT | whole blood (miRNA, mRNA) | 15 v 15 | 5-day cessation trial (continue v stop); TOBACCO (Japan Tobacco) |
| PRJNA949611 | INCL | SMK-CNC | whole blood | 39 v 99 | 'smoke v do not smoke' (papers found); chronic-disease cohort |
| S1 controls | INCL 3, UNC 4 | S1 | brain | | INCL: PRJNA492904 (opioids 30 v 20), GSE67281 (cocaine 11 v 11), GSE336954 (alcohol, single-nucleus) |

- **The 16 YESNO records:** GSE68526 is INCL as SMK-EN (smoking history = at least 100 cigarettes, 76 v 45). The CHASRS series, GSE79092
  and GSE87656 move to SMK-EN ('smoking history'; CHECK-DEF). GSE94138 and GSE75511 have fewer than 10 smoker donors and move to MAP.
  The other YESNO records stay UNC because their papers are not open (CHECK-DEF).

## 11. Still open before stage 2 closes

1. **Done on 2026-12-30:** the hand screening, Kaggle round 5 and the Screen 3 decisions of the added records.
2. **Done on 2026-12-30: the hand check of the 109 evidence-map records.** 102 stay in the evidence map (MAP), 6 are excluded (iPSC or
   cell models, an in-vitro treatment, a methylation array, HITS-CLIP) and 1 goes on: GSE15222 (see section 9).
3. **Controlled access:** settled by protocol section 12 (open data only): ROSMAP and the PEND records are listed, not used. Only the
   two CNGBdb records (CNP0005077, CNP0006908) need a browser check, in case their data are open.
4. **In P3:**
   - resolve the 101 UNC records (19 lack a smoking definition: CHECK-DEF; GSE15222 needs the regions of its AD samples);
   - check the BANK overlaps with donor tuples and, after download, with expression-based duplicate checks;
   - fix the roles in the SAP.

## 12. Files

| File | Content |
|---|---|
| `S2_screen1.tsv`, `S2_screen2_hand.tsv`, `S2_screen3_hand.tsv` | decisions of Screens 1, 2 and 3 |
| `S2_screen2_disposition.tsv` | the Screen 2 outcome of every record that passed Screen 1 |
| `S2_cell_map.tsv` | hand-reviewed map of each decision row to tissue, data kind and donors (drafted from S2b rows, then corrected by hand; basis column) |
| `S2_groups.tsv`, `S2_cells.tsv`, `S2_gate.tsv` | independence groups; cells and provisional roles; gate |
| `S2_prisma.tsv`, `S2_prisma.svg` | PRISMA 2020 counts and diagram |
| `ND-AD_human_stage2_workbook.xlsx` | all of the above in one workbook, plus the controlled-access list, tobacco matches and the search log |
| `S2_build.py` | builds everything above from the TSV inputs (`python3 -I analysis/human/stage2/S2_build.py`) |
