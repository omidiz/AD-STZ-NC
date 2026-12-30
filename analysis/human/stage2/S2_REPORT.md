# Human arm, stage 2 (P2): search, screening and inventory — report

Protocol: `protocol_ND-AD` v1.6 (sections 5.3, 5.4, 6, 7 and 14). Criteria: `S2_criteria.md` v1.1. Date: 2026-12-30.
Metadata only: no expression values were opened at any step of stage 2.

**Status: draft.** Screens 1 to 3 are done for every record with a usable cohort row. The inventory is not final yet, for two
reasons (section 9):

- 488 records that passed Screen 1 as "uncertain" still need hand screening;
- 16 records added today need their Screen 3 paper harvest (Kaggle round 5).

The gate result below is not expected to change much. But the hand screening can add cohorts, mainly AD brain series with unparsed
labels and alcohol / opioid brain series with smoking data.

## 1. Summary

- **Records:**
  - 36228 unique dataset records were screened, from 22 search routes.
  - 81 records are included (INCL) and 101 are uncertain (UNC).
  - The included records form 22 independent smoking groups and 47 independent AD groups.
  - 476 controlled-access records (dbGaP, EGA, Synapse) are listed for access requests.
- **Gate (protocol 5.3), bulk mRNA, counted in independence groups:**
  - **Whole blood: Level 2.** 12 independent smoking groups (current v never or non-current) and 5 AD groups. Level 2 holds for
    current v never alone too.
  - **DLPFC (BA9/46): Level 2.** Smoking: GSE30272 (BrainCloud) and GSE253155 (LIBD). AD: HBTRC, GSE140841 and MSBB. With current v
    never alone it is Level 1, because GSE253155 is current v non-current. A possible donor overlap between BrainCloud and LIBD must be
    ruled out in P3 (BANK).
  - **PBMC: Level 1.** One INCL smoking group (GSE55962) and 3 AD groups.
  - **CD4 and CD8 T cells: Level 1.** AD has only one cohort (GSE153104, memory T cells).
  - **Below Level 1:** every other brain region, including the nucleus accumbens. There the smoking side is strong (LIBD, 50 v 171), but
    AD has only MSBB with 13 controls.
- **No AD cohort has smoking per donor** in open data: not in GEO / ArrayExpress fields, not in open papers, not in supplementary tables.
  So the joint smoking and AD analysis is cross-cohort in the same tissue (F1 and F2 overlap of two signatures). The alternative is
  controlled-access cohorts with smoking per donor.
- **Brain smoking data are scarce:**
  - three INCL records (GSE30272, GSE171936, GSE253155), in two independence groups;
  - every other brain smoking series is small or comes from an alcohol, opioid or depression study (STUDYFOCUS).

## 2. What stage 2 did

| Step | What | Where | Outputs |
|---|---|---|---|
| S2a | Search completion: Europe PMC accession mining (smoking and AD queries), OmicsDI, CNCB-NGDC, CNGBdb, Expression Atlas, GEO and BioProject prefilters, SuperSeries links | Kaggle, round 1 | `S2a_search_log.tsv`, `S2a_records.tsv` |
| H0 / H0e / H0f | GEO series and sample searches (Appendix A), ArrayExpress / BioStudies sample tables, SRA BioSample | Kaggle, rounds 1, 2 and 4 | `../H0_*`, `../H0e_*`, `../H0f_*` |
| Screen 1 | Title, summary and record metadata, by rule plus 251 hand decisions | Kaggle (rule) + session (hand) | `S2_screen1.tsv`, `S2_screen1_hand.tsv` |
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
| Excluded at Screen 1 | 34944 (HX01 15141, HX02 13842, HX05 2376, HX09 2373, HX07 476, HX11 346, HX06 332, HX03 57, HX04 1) |
| Linked to another record | 1 |
| Controlled access, sought but not retrieved (PEND) | 476 (dbGaP 233, EGA 176, Synapse 67) |
| **Passed to Screen 2** | **807** (INCL 306, UNC 501) |
| Awaiting hand screening | 488 (S2a records outside GEO 390; GEO records flagged at Screen 1 94; SRA 4) |
| Evidence map only (cohorts of 2 to 9 donors per arm, not hand-reviewed) | 109 |
| Screen 2 hand review: LINK / EXCL / duplicate | 25 / 2 / 1 |
| **Assessed at Screen 3** | **182** (Screen 2 INCL 82, UNC 99; added by hand 1) |
| Excluded at Screen 3 | 0 |
| **Included (INCL)** | **81** records |
| Uncertain (UNC, to resolve in P3) | 101 records |

## 4. Inventory (records, then independence groups)

Bulk mRNA unless stated. INCL / UNC.

| Contrast | Brain | Blood | miRNA (M1) |
|---|---|---|---|
| SMK-CN (current v never) | 1 (1) / 11 (2) | 9 (9) / 7 (6) | blood 1 / 2; brain 0 / 1 |
| SMK-CNC (current v non-current) | 2 (1) / 5 (5) | 8 (7) / 24 (24) | blood 1 / 4 |
| SMK-CF (current v former) | — | 3 (2) / 1 (1) | — |
| SMK-EN (ever v never) | — | 1 (1) / 8 (8) | blood 0 / 4 |
| AD-C (AD v controls) | 24 (22) / 5 (5) | 8 (8) / 4 (4) | blood 8 / 2; brain 2 / 2 |
| AD-MCI | — | 1 (1) / 0 | blood 1 / 0 |
| AD-PATH (pathology stage) | 5 (5) / 1 (1) | — | — |

Single-cell AD brain records (7 UNC, 2 AD-PATH) are a cell-type reference (protocol 6.2). Sorted or micro-dissected brain fractions are
kept apart from bulk tissue.

## 5. Gate (protocol 5.3)

Counted in independence groups, bulk mRNA. "Smoking" = SMK-CN or SMK-CNC (blood: "smokers v non-smokers", protocol 6.2).
"Clean ≥ 20" = INCL, not CONFOUNDED, and at least 20 donors in the smaller arm. For STUDYFOCUS records, the within-control arms count.
Full table: `S2_gate.tsv`.

| Tissue | Smoking groups: INCL / clean ≥ 20 / with UNC | AD-C groups: INCL / clean ≥ 20 | Level | SMK-CN only |
|---|---|---|---|---|
| Whole blood | 12 / 7 / 32 | 5 / 4 | **Level 2** | Level 2 |
| DLPFC (BA9/46) | 2 / 1 / 5 | 3 / 2 | **Level 2** | Level 1 |
| PBMC | 1 / 1 / 9 | 3 / 2 | **Level 1** | below Level 1 |
| CD4 T cells | 3 / 2 / 4 | 1 / 1 | **Level 1** | Level 1 |
| CD8 T cells | 3 / 2 / 4 | 1 / 1 | **Level 1** | Level 1 |
| Nucleus accumbens | 1 / 1 / 6 | 1 / 0 | below Level 1 | below Level 1 |
| Frontal cortex, other or unstated subregion | 0 / 0 / 2 | 7 / 3 | below Level 1 | below Level 1 |
| Hippocampus | 0 / 0 / 4 | 5 / 0 | below Level 1 | below Level 1 |
| Temporal cortex | 0 / 0 / 1 | 10 / 5 | below Level 1 | below Level 1 |
| Cerebellum | 0 / 0 / 2 | 3 / 2 | below Level 1 | below Level 1 |

**miRNA (M1):**

- whole blood: Level 1 (GSE223043 v GSE248422 and GSE46579);
- plasma and serum: below Level 1 until the UNC records are resolved;
- the largest candidate is GSE117064: serum, 288 v 1324, YESNO, Screen 3 pending.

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
| SMK-CNC whole blood | GSE15289, GSE23323 | CEDAR (E-MTAB-6666), GSE27272 | GSE305086 |
| AD-C whole blood | GSE140829, GSE85426 | AddNeuroMed (GSE63061), GSE249477 | GSE352256 |
| SMK-CN DLPFC | GSE30272 | — | — |
| SMK-CNC DLPFC | GSE253155\* | — | — |
| AD-C DLPFC | HBTRC (GSE33000), MSBB (GSE84422) | GSE140841 | — |
| SMK-CNC PBMC | GSE55962 | — | — |
| AD-C PBMC | GSE226602, E-MTAB-6094 | GSE153104 | — |

\* STUDYFOCUS: used only through the within-control or adjusted contrast.

**What this means for the hypotheses**

- T cohorts exist for both conditions only in whole blood. So the biomarker test (H6) is testable in whole blood only. In the DLPFC,
  H6 is "not testable" (protocol 14), not negative.
- Small T cohorts (for example GSE27272, 19 v 46) may not be worth holding out. The SAP should decide with a power argument.

## 7. Independence groups

155 groups for 188 records (`S2_groups.tsv`). Two accessions are not two cohorts (protocol 5.4).

**Hand groups with a reason**

- HBTRC (4 records, 3 regions);
- Banner Sun Health;
- AddNeuroMed;
- LIBD NAc / DLPFC (about 16 shared donors);
- NSW TRC alcohol series (GSE161986, GSE44456, GSE62699);
- the 8-region alcohol study GSE181982 (11 records);
- COPDGene; CEDAR; the PMI cohorts; NIEHS-CRU; the Wistar lung-nodule study;
- CHASRS (Cole; one cohort measured in 5 years);
- the SuperSeries GSE97474, GSE248423 and GSE243750.

**Possible overlaps to check in P3** (flag BANK)

- BrainCloud (GSE30272) v LIBD (GSE171936, GSE253155): the same brain collection, inherited by LIBD.
- GSE117064 v GSE113740: the same Japanese serum biobank pattern.

## 8. Main findings and limitations

1. **Joint smoking and AD data do not exist in open data.** The integration is cross-cohort within a tissue.
   - The only known route to a within-cohort test is ROSMAP (Rush): DLPFC RNA-seq with baseline smoking (`smoking_bl`), through the AD
     Knowledge Portal and a RADC data request (`../H0_REPORT.md`, section on controlled access). This is a decision for the supervisor.
   - The 476 PEND records (sheet Controlled_access) are listed by accession. Most Synapse entries have no title in the search output.
2. **Brain smoking cohorts are few and mostly come from other studies.**
   - The two INCL groups are BrainCloud and LIBD. The others come from alcohol, opioid or depression studies with small within-control
     contrasts.
   - Cause of death, agonal state and the main disease of each study need care (protocol 8.4).
3. **Smoking definitions.**
   - Many blood records code smoking as yes / no or 0 / 1 without a definition (flag YESNO; cell SMK-CNC until the paper is read).
   - Five records still lack a definition (CHECK-DEF).
4. **Tobacco industry (D-25).** Three records are flagged TOBACCO (E-MTAB-5278, E-MTAB-5279 and E-MTAB-12751, PMI). They are recorded
   and reported, with no separate sensitivity analysis.
5. **Data access.**
   - 24 records have closed papers (NOT-OPEN).
   - 15 have no primary paper (NO-PAPER); their definitions rest on the record only.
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
  hand decision. They are counted as "awaiting hand screening", not as excluded.

## 10. Still open before stage 2 closes

1. **Hand screening of the 488 records waiting for it.** Priority order:
   - the 94 GEO records flagged at Screen 1: AD series with unparsed labels 23; no smoking or AD labels 14; smoking-stream blood 10;
     other substance use 8; COPD or air pollution 4; codes without a legend 4; and others;
   - then the 390 S2a records (ArrayExpress 273, BioProject 107, CNGBdb 10);
   - then the 4 SRA records.
2. **Kaggle round 5** (`ROUND` = 5): the Screen 3 harvest of the records without Screen 3 rows (`S3_MODE=append`). This covers the 16
   YESNO records and any records the hand screening sends on, then their Screen 3 hand decisions.
3. **The 109 evidence-map records** (2 to 9 donors per arm): a short hand check before the SAP lock. They are eligible (protocol 6.1)
   but low priority.
4. **Access requests:** a decision on ROSMAP, and a title check of the PEND list for other cohorts with smoking per donor.
5. **In P3:**
   - resolve the 101 UNC records;
   - check the BANK overlaps with donor tuples and, after download, with expression-based duplicate checks;
   - fix the roles in the SAP.

## 11. Files

| File | Content |
|---|---|
| `S2_screen1.tsv`, `S2_screen2_hand.tsv`, `S2_screen3_hand.tsv` | decisions of Screens 1, 2 and 3 |
| `S2_screen2_disposition.tsv` | the Screen 2 outcome of every record that passed Screen 1 |
| `S2_cell_map.tsv` | hand-reviewed map of each decision row to tissue, data kind and donors (drafted from S2b rows, then corrected by hand; basis column) |
| `S2_groups.tsv`, `S2_cells.tsv`, `S2_gate.tsv` | independence groups; cells and provisional roles; gate |
| `S2_prisma.tsv`, `S2_prisma.svg` | PRISMA 2020 counts and diagram |
| `ND-AD_human_stage2_workbook.xlsx` | all of the above in one workbook, plus the controlled-access list, tobacco matches and the search log |
| `S2_build.py` | builds everything above from the TSV inputs (`python3 -I analysis/human/stage2/S2_build.py`) |
