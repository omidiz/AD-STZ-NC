# Stage 2 (protocol phase P2): search completion and screening of the human arm

Version 1.1, 2026-12-29 (section 8 added before the Screen 3 harvest; version 1, 2026-12-23). Protocol `protocol_ND-AD` v1.6, sections 4, 5, 6, 7 and 14. This file fixes the rules **before** the stage-2
screens are run. A later change is logged in the Decision_Log with its date and reason.

**No expression values are opened in stage 2.** The screens read only:

- search hits and titles;
- sample metadata (GEO SOFT, SDRF, BioSample);
- file lists and the header rows of matrix files;
- linked papers.

## 1. Order of work

| Step | What | Where | Script / file |
|---|---|---|---|
| S2a | **Search completion**. Sources the protocol names (section 7) that P0 did not cover: Europe PMC accession mining (human); Expression Atlas; OmicsDI; NGDC/GSA and CNGBdb (native records); GEO SuperSeries and SubSeries of every candidate; human records handed over by the rodent screens. New GEO and ArrayExpress accessions are fed back into H0 / H0e. | Kaggle | `S2a_search_completion.py` |
| H0 re-run | H0, H0e and H0c are run again with the new accessions (`S2_extra_accessions.tsv`). | Kaggle | `run_stage2.sh` |
| Screen 1 | **Title, summary and automatic sample classification.** Every record gets INCL / UNC / EXCL with a code (section 3). Rules are applied automatically from `H0c_disposition.tsv` and `H0c_cohorts.tsv`; hand decisions are in `S2_screen1_hand.tsv` and override the rules. | Kaggle (rules) + session (hand) | `S2_screen1.py` |
| Screen 2 | **Sample metadata in full** for every INCL / UNC record: the full characteristics table per sample; arms by the protocol definitions (section 4); donors v samples; age, sex and the confounder fields (section 6) per arm; file types and matrix header; donor overlap across series. | Kaggle | `S2b_sample_audit.py` |
| Screen 3 | **Paper and files** for every record still INCL / UNC: the source of the smoking status (self-report, next of kin, records, cotinine); diagnosis criteria; exclusions made by the authors; funding, conflicts of interest and tobacco-industry links (D-25). | session | `S2_screen3_*.tsv` (decisions) |
| Output | Human workbook, PRISMA 2020 flow, analysis cells with roles D / R / T, updated gate (5.3) and the stage-2 report. | Kaggle (build) + session (report) | `S2_build.py`, `S2_REPORT.md` |

A second reviewer is not available (protocol 7). Every decision is recorded with its reason. Borderline records are UNC and are
listed for a second reviewer.

## 2. Decisions

| Code | Meaning |
|---|---|
| INCL | Passes the screen; goes to the next screen (after Screen 3: to the data stage) |
| UNC | Unclear; goes to the next screen; listed for a second reviewer |
| PEND | Waiting for information that is not in the record (author reply, paper not open, controlled-access data dictionary) |
| EXCL + code | Excluded, with an exclusion code (section 3) |
| LINK | Not a separate record: a SuperSeries parent, a re-deposit or a series whose samples are all in another record (code HX10). The data are kept through the linked record. |

## 3. Exclusion codes (human arm)

| Code | Meaning | Protocol |
|---|---|---|
| HX01 | Not human donor material (other species; xenograft) | 6.1 |
| HX02 | Off topic: no AD/MCI/dementia diagnosis or AD pathology, no smoking or nicotine phenotype, and no other substance use disorder for S1 | 6.2 |
| HX03 | In vitro only: cell lines, iPSC-derived cells, organoids, primary cultures, or an exposure given ex vivo (e.g. cigarette smoke extract, irradiation of drawn blood) | 6.3 |
| HX04 | Prenatal, parental or passive exposure only; or fetal or child donors only for the smoking contrast | 4.1, 6.3 |
| HX05 | Tissue out of scope: neither brain nor blood (e.g. lung, airway epithelium, buccal cells, kidney, skin) | 5.1, 6.2 |
| HX06 | No comparison group in the same study (e.g. all donors are smokers, all are AD, or COPDGene current v former only for the current v never cell) | 6.1 |
| HX07 | Fewer than 2 independent donors per group (donors, not samples, are counted) | 4.3, 6.1 |
| HX08 | No sample-level data with a known scale (no raw files, no counts and no processed matrix with documented methods; a DEG list only) | 6.1 |
| HX09 | Molecule or assay out of scope: DNA methylation, genotyping or DNA sequencing, ChIP / ATAC, protein arrays, circRNA-only or lncRNA-only arrays | 6.1, 6.3 |
| HX10 | Duplicate: SuperSeries parent, re-deposit or full sample overlap with another record (the decision is LINK) | 6.3 |
| HX11 | The phenotype labels exist neither at sample level nor in an open source (after Screen 3; a request to the authors is PEND first) | 6.1 |
| HX12 | The contrast cannot be separated: the group is fully confounded with batch, another disease or another intervention (e.g. all smokers have disease X and all non-smokers are healthy) | 6.1 |
| HX13 | Review, method paper or no primary data | 7 |

These are **not** reasons for exclusion (protocol 6.1 and 7):

- age, low quality, RNA quality or the number of genes;
- single-cell, single-nucleus or sorted-cell data (tagged as secondary);
- a smoking cohort designed for another disease. That is a confounder: it is handled by a within-control analysis or by adjustment, and the record is flagged STUDYFOCUS;
- the platform or the year.

Targeted panels are kept in a supporting role (tag PANEL), not excluded.

## 4. Phenotypes and analysis cells

An analysis cell is compartment × phenotype (protocol 5.1). Compartments are those of `H0c_feasibility_matrix.py`:

- brain regions are separate cells;
- whole blood, PBMC/leukocyte subsets and plasma/serum are separate cells.

**Smoking** (protocol 4.1; labels H-1 to H-3). The strata are never pooled:

| Cell | Definition | ND_tier |
|---|---|---|
| SMK-CN | current v never smokers (primary) | H-2 |
| SMK-CF | current v former smokers | H-2 (stratum) |
| SMK-CNC | current v "non-smokers" when never and former are not told apart ("non-current") | H-2 (stratum) |
| SMK-EN | ever v never smokers (current and former not told apart) | H-2 (stratum; not pooled with SMK-CN) |
| SMK-INT | intensity only (pack-years, cigarettes per day) or ambiguous status | H-3 |
| ND-DX | tobacco use disorder diagnosis or FTND / HSI score | H-1 |

A yes/no field is not read as never-smoker without a source definition (protocol 4.1). Such a record is SMK-CNC until Screen 3
finds the definition.

**AD** (protocol 4.2):

| Cell | Definition |
|---|---|
| AD-C | definite or probable AD v controls without dementia (primary) |
| AD-MCI | MCI v controls (separate stratum) |
| AD-PATH | pathology-staged cohorts without a clinical diagnosis, e.g. Braak V–VI v 0–II (secondary) |

Samples with other dementias, AD with other disease, possible AD or familial AD are not in AD-C. They are separate strata or are not
used.

**Other substance use (S1):** AUD, OUD or cocaine use v controls in the same tissue. These come mostly from the smoking-cohort series
(e.g. GSE253155, GSE174409, GSE44456, GSE181982).

**miRNA (M1):** small-RNA data enter cells of their own with the same definitions (role M).

## 5. Units, independence and overlap

- **The unit is the donor** (protocol 4.3). Regions of one donor are separate cells, not extra units. Repeated samples of one donor: the baseline sample only.
- **Independence groups:** union of
  - shared GEO sample IDs (≥50% of the smaller record);
  - SuperSeries / SubSeries links;
  - donor-ID matches;
  - matches of donor demographic tuples (age, sex, PMI, race, and RIN or pH where given) between series from the same bank or group;
  - hand group labels with a reason.
- Donor IDs made of a generic word and up to 3 digits ("patient11", "ad10", "c140") are not used for the donor-ID signal: they recur
  in unrelated series (added 2026-12-30).
- **Two GSE accessions are not two cohorts** (protocol 5.4). The gate is counted in independence groups.
- **No expression-based duplicate check in stage 2.** It needs expression values and is left to P3.

## 6. Fields recorded per cohort at Screen 2 (for protocol 8.4)

Each item below is recorded for each arm.

**Donors and samples**

- donors and samples per arm;
- repeated samples;
- age: median and range per arm, and the overlap of the arms;
- sex.

**Brain samples**

- PMI, RIN, pH;
- cause of death or agonal state.

**Covariates**

- alcohol use;
- psychiatric diagnosis;
- the main disease of the study (STUDYFOCUS);
- smoking in AD cohorts and AD in smoking cohorts;
- cell-type fields.

**Files**

- raw files (CEL, IDAT, FASTQ in SRA);
- counts;
- normalized matrix;
- TPM/FPKM only;
- the matrix header row and its number of data rows (values are not read).

**Flags**

| Flag | Meaning |
|---|---|
| STUDYFOCUS | the study was designed for another disease |
| AGE-GAP | the age ranges of the arms do not overlap enough |
| REPEAT | repeated samples per donor |
| BANK | possible donor overlap with another series |
| TEXT | the smoking status was read from sample text |
| CODES | the codes have no legend |
| PANEL | targeted panel |
| SC | single-cell data |
| LANE | group = lane (D-27) |
| TOBACCO | tobacco-industry link (D-25) |
| YESNO | smoking is a yes / no or 0 / 1 field: "smoker" may be current or ever (cell SMK-CNC until Screen 3; added 2026-12-30) |
| (decision) MAP | Screen 2 only: eligible, but fewer than 10 donors in an arm or a CONFOUNDED contrast: kept in the evidence map, not passed to Screen 3 (added 2026-12-30) |
| (cell) S1 | other substance use v controls (protocol S1), recorded at Screen 2 when the labels are not in the record (added 2026-12-30) |
| TARGETED | targeted gene panel (e.g. NanoString): supporting role only, not a D cohort (protocol 6.1, item 5; added 2026-12-30) |
| REGION-MIX | the two arms come from different or unstated brain regions (for example AD 'cortical tissue' v controls mostly temporal cortex): region is a possible confounder (added 2026-12-30) |
| S3-PENDING | added after the round-3 harvest: no Screen 3 paper audit yet (added 2026-12-30) |

## 7. Roles (protocol 5.4)

Roles are assigned after Screen 3 and before any DE, per cell, by the default rule:

- 1–2 cohorts: all D;
- 3 cohorts: 2 D + 1 T;
- 4 or more cohorts: ≥2 D + ≥2 T;
- 5 or more cohorts: one R where possible.

Records with STUDYFOCUS enter D only through a within-control or adjusted contrast.

## 8. Screen 3 checks (added 2026-12-29, before the Screen 3 harvest was run)

The harvest is `S3_paper_audit.py` (Kaggle, round 3). The decisions are made by hand in the session, one row per record and cell, in
`S2_screen3_hand.tsv`. The columns are those of `S2_screen2_hand.tsv`, plus `smoking_source`, `smoking_definition`, `diagnosis_criteria`
and `tobacco`.

**Checks per record**

| Check | Source | Effect on the decision |
|---|---|---|
| The paper is the right one | link from GEO / BioStudies; otherwise accession mining (link 'mined') | a mined paper is accepted only if its methods describe the same samples |
| Retraction | Europe PMC publication types | a retracted paper: the record is UNC (flag RETRACTED) and listed for a second reviewer; the data are not used as D |
| Smoking definition and source | methods sentences, donor tables, supplementary tables | sets the cell (SMK-CN, SMK-CF, SMK-CNC, SMK-EN, SMK-INT); removes CHECK-DEF and CODES when the definition is found |
| Smoking in AD cohorts | donor tables and supplementary tables with a smoking column by diagnosis | a record with per-donor smoking status in both AD and control donors is flagged SMK-IN-AD (joint analysis possible) |
| Diagnosis criteria | methods sentences | AD-C needs clinical (NINCDS-ADRDA, NIA-AA, DSM) or neuropathological (CERAD, Braak, NIA-Reagan, ABC) criteria; none stated: flag CHECK-DEF, not an exclusion |
| Exclusions made by the authors | methods sentences | recorded; an exclusion that removes one arm's confounder only (e.g. psychiatric disease in cases only) is a flag, not a reason to exclude |
| Cohort and donor overlap | overlap sentences (cohort names, accessions, "previously described") | adds independence-group labels (section 5) |
| Tobacco-industry link (D-25) | affiliations, grants, funding, conflict-of-interest and acknowledgement statements; record contact institutes | flag TOBACCO; the record stays in the analysis, with a sensitivity analysis without the TOBACCO records |
| Labels not open | no sample-level labels and none in the paper or supplement | PEND (request to the authors); HX11 only after no reply |

A paper that is not open access is read from its abstract and the record description only. Any check it leaves open is recorded as
'not open', not as a negative finding.
