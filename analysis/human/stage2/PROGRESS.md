# Stage 2 progress (human arm)

## 2026-12-23: set-up (Claude session)

- **Rules fixed before screening:** `S2_criteria.md`. It defines:
  - the decisions INCL / UNC / PEND / EXCL / LINK;
  - the exclusion codes HX01–HX13;
  - the analysis cells: SMK-CN, SMK-CF, SMK-CNC, SMK-EN, SMK-INT, ND-DX, AD-C, AD-MCI, AD-PATH, S1, M1;
  - donor units and independence;
  - the fields recorded at Screen 2;
  - the roles D / R / T.
- **Scripts for Kaggle** (`KAGGLE_STEPS.md`, `run_stage2.sh`):
  - `S2a_search_completion.py` (search completion). It was tested here on a small scale; full queries run on Kaggle;
  - `S2_screen1.py` (Screen 1 rules);
  - `S2b_sample_audit.py` (Screen 2 sample audit). It was tested on GSE30272, GSE171936, GSE147040, GSE253155, GSE63060, E-MTAB-6094 and GSE220113. The demographic tuples show that GSE147040 (NAc methylation) and GSE171936 (NAc RNA-seq) share 124 of 126 donors.
- **Hand decisions, Screen 1** (`S2_screen1_hand.tsv`, 250 records). They cover:
  - the 201 series with no smoking and no AD label in P0 (title screen);
  - the 38 series flagged in P0;
  - the P0 curation exclusions.
- **Errors found in H0 during the title screen, and fixed (they lost data):**
  1. **Smoking written in the value of another field.** Examples: `cohort: Severe asthma, smoking` (GSE69683, U-BIOPRED, 498 blood samples); `diagnosis: Smoker` / `Never Smoker` (GSE56766–GSE56768); `subject type: Smoker Controls` (GSE54837); `variable-condition: smoking` / `nonsmoking` (GSE220113, B cells, 18 v 17); `treatment: Cigarette` / `E-cigarette` (GSE223736). These values are now read, with source `value`, flag TEXT, to be checked at Screen 3.
  2. **AD written only in the sample title.** Example: GSE243292, "Brain, Alzheimer's Disease, sample 8". When the diagnosis fields give no category, the title and source are now read.
  3. **Blood cell type in a separate field.** Example: GSE220113, tissue "peripheral blood", cell type "B cells". The cell type now sets the compartment (PBMC / leukocyte subsets), not whole blood.
- **Rodent hand-over:** the rodent screens had passed some human records to the human streams (e.g. CNP0005077, CNP0006908, GSE288162). These are now collected by S2a.

## 2026-12-24: parallel runs on Kaggle (5 notebooks)

- **Five notebooks.** The owner can run 5 Kaggle notebooks at the same time. The work is laid out as 5 "slot" notebooks (`kaggle/hs2_slot0..4.ipynb`), each running three steps in order:
  1. one S2a search part;
  2. one H0 shard of 4 (slot 4 runs H0e instead);
  3. one S2b shard of 5.
- **Merging and waiting.** The last notebook of each step merges that step's parts. It pushes a CLAIM file first, so only one notebook merges; a stale claim is taken over after 3 hours. Later steps wait for the DONE file of the step before.
- **Tested locally** with a test repository, 5 clones running at once and stub scripts:
  - every merge ran exactly once and the parts were removed;
  - a re-run skips finished steps.
- **Real scripts tested locally:** an H0 shard and merge, the five S2a parts and merge, and an S2b shard and merge.
- **Inside a notebook:**
  - 8 network requests run at a time, each host at its own rate. NCBI is kept at 2.8/s per IP; with `NCBI_API_KEY`, E-utilities run at 9.5/s divided by 5 notebooks, because the key's limit is shared;
  - the classification runs on 4 processes.
- **GitHub token secret:** `GITHUB_AD`.

## 2026-12-24: first Kaggle run (5 slots)

- **S2a merged.**
  - 34791 records, 1272 of them already known.
  - New: 448 GEO series for H0, 1010 ArrayExpress accessions for H0e, 397 records for hand screening.
- **H0 merged.**
  - 2054 series read, 0 errors, 176618 human samples.
  - Gate rows: smoking 258 → 272, AD 251 → 277.
- **H0e failed** at the last step, with a KeyError on 'queries' for the S2a accessions. Fixed and tested on 4 accessions.
- H0c, Screen 1 and S2b did not run yet. A re-run of the five notebooks skips S2a and H0, runs H0e (slot 4), then H0c, Screen 1 and S2b.

## 2026-12-29: second Kaggle run, all steps done; first look at Screen 2

**What ran**
- H0e, H0c, Screen 1 and S2b all ran and were pushed: commits a4890c5 to 7ef47cd.
- H0c: 2054 GEO series given a disposition; 373 in the gate tables; 36 flagged for hand review.
- Screen 1: 36228 records.

| Decision | Records |
|---|---|
| EXCL | 34949 |
| UNC | 499 |
| PEND (controlled access) | 476 |
| INCL | 303 |
| LINK | 1 |

- Exclusion codes, largest first: HX01 15141, HX02 13841, HX05 2399, HX09 2372, HX07 463, HX11 340, HX06 335.
- S2b: 681 records, 114875 samples.
  - Read errors: 15. All are ArrayExpress copies of old GEO series (E-GEOD-...) where EBI refused the connection; to be retried.

**Two counting errors in S2b, fixed in the session**
- Rows mixed blood cell types. Example: GSE97476 had CD4, CD8, CD14 and PBMC samples in one row. Without donor IDs, every sample was counted as a donor.
  - Rows are now split by blood cell type.
  - Without donor IDs, rows are also split by brain region (for example caudate and putamen of the same donors).
- The overlap check used age and sex (with race) without PMI. That pairs unrelated cohorts of similar age by chance, for example GSE104640 and GSE97476.
  - Tuples now count only with PMI.
  - Two new signals were added: shared GSM IDs (SuperSeries and SubSeries) and ArrayExpress copies (E-GEOD-n and GSEn).
  - Overlap pairs went from 91 to 63; all 63 have a clear basis.
- `S2B_MODE=rebuild` recomputes `S2b_cohorts.tsv` and `S2b_overlap.tsv` from `S2b_samples.tsv.gz` without network. It was run in the session (about 1 s).

**Counts after the fix.** Records, then independent groups after the overlap; donors per arm from metadata, before the hand review.

| Cell | ≥ 2 per arm | ≥ 10 per arm | ≥ 20 per arm |
|---|---|---|---|
| Smoking, brain | 22 (13) | 8 (8) | 3 (3) |
| Smoking, blood | 92 (84) | 69 (63) | 47 (42) |
| AD, brain | 133 (110) | 63 (48) | 31 (25) |
| AD, blood | 51 (43) | 30 (24) | 22 (16) |

**Smoking, brain**
- ≥ 20 per arm:
  - GSE30272 DLPFC (42 current v 116 never; adults);
  - GSE171936 NAc (50 v 171 non-smokers);
  - GSE253155 NAc and DLPFC (54 v 44, 50 v 46; an alcohol use disorder study, within controls 24 v 23).
- 10 to 19 per arm:
  - GSE181982 SuperSeries, 7 regions, 30 v 10;
  - GSE102556 (major depressive disorder), 6 regions, about 19 v 14;
  - GSE44456 hippocampus, 18 v 12 (may overlap GSE161986/7/9 by age, sex and PMI);
  - GSE174409 DLPFC, 20 v 17, but only 1 v 0 within controls;
  - GSE20568 NAc, 10 v 10.
- AD-PATH rows have no arm B by design: they are Braak-staged series for analysis against pathology stage.

## 2026-12-29: Screen 2 hand review, smoking brain records; fixes found; round 2 set up

- **Hand decisions** for the 22 records with smoking cells in brain: `S2_screen2_hand.tsv`.

  | Decision | Records |
  |---|---|
  | INCL | GSE30272 (SMK-CN), GSE171936 (SMK-CNC), GSE253155 (SMK-CNC, two regions) |
  | LINK | GSE181982 SuperSeries, GSE233279 |
  | UNC | all others; small, or STUDYFOCUS without a usable within-control contrast |

- **Donor overlap found by hand**, matching age at death to 0.01 y and sex: GSE171936 and GSE253155 share about 14 to 16 donors.
- **H0 tissue rules missed brain and blood samples.** Checked on the round-1 raw records of two H0 shards:
  - VTA ('ventral tegmental area': GSE182649 and the VTA samples of GSE181982 / GSE181520), insula, 'hippo', olfactory bulb and 'cerebelum' were classed 'other'.
  - Tempus tubes ('rna-tempus': GSE97476, GSE97474 and others, about 6300 samples), B cells, platelets, granulocytes, 'sera' and blood from cancer patients were classed 'other'. The old rule let NOT_BRAIN words such as 'cancer' or 'lung' in the source veto blood.
  - Fixes:
    - more brain terms;
    - blood written in the tissue field is blood unless the sample is in vitro, cord blood or another body fluid;
    - in vitro material (cultures, iPSC-derived cells) is 'other' even when it names a brain cell type.
  - In the two shards checked: +930 blood and +117 brain samples. 388 cultured or iPSC brain-cell samples left 'brain', which is correct (HX03).
- **Smoking rule fixed.** In a field that also lists former smokers ('Yes / Ex / No', e.g. GSE44456), 'No' is now never.
- **Round 2** (`ROUND` = 2) re-classifies H0 from the round-1 raw records kept in git history (no new downloads) and re-runs H0e, H0c, Screen 1 and S2b.
  - Up to 10 notebooks share a task queue. H0e is split into 8 shards (it took 45 minutes to 2.5 hours in one notebook) and its parts now keep the raw sample tables; S2b is split into 10 shards.
  - Tested with stub scripts, with 10 and with 3 clones at once: each step ran once and all results were merged.

## 2026-12-29: round 2 done (10 notebooks, about 40 minutes)

- **H0 re-classified:** 2054 series, 0 errors.

  | Rows with ≥ 2 per arm | Round 1 | Round 2 |
  |---|---|---|
  | Smoking, brain | 75 | 79 |
  | Smoking, blood | 197 | 206 |
  | AD, brain | 209 | 211 |
  | AD, blood | 68 | 69 |

  The gate grew from 373 to 382 series.
- **Screen 1:** INCL 303 → 311. Now INCL:
  - GSE182649 (VTA, 15 v 5);
  - GSE44456 (now SMK-CN, 18 v 12);
  - GSE97476 (Tempus whole blood and PBMC subsets);
  - GSE18723 (B cells, 39 v 40);
  - GSE160769 (plasma exosomes);
  - GSE93885 (AD olfactory bulb);
  - GSE181279 (AD mononuclear cells, single-cell).
- **S2b:** 690 records, 118501 samples, 688 cohort rows, 65 overlap pairs. Read errors 10 (EBI refused the connection for E-GEOD copies).
- **Counts.** Records, with independent groups in brackets:

  | Cell | ≥ 10 per arm | ≥ 20 per arm |
  |---|---|---|
  | Smoking, brain | 8 (8) | 3 (3) |
  | Smoking, blood | 75 (68) | 50 (44) |
  | AD, brain | 63 (48) | 31 (25) |
  | AD, blood | 31 (25) | 23 (17) |

- **Found after round 2.** LIBD-style region codes ('nac' in GSE174409, 'erc' and 'crb' in GSE125895, a methylation series) were still classed 'other'.
  - The rule is fixed for the next round.
  - GSE174409 NAc is already covered by the hand decision in `S2_screen2_hand.tsv`. No re-run is needed for it alone.

## 2026-12-29: Screen 2 hand review, smoking blood and AD records

Decisions are in `S2_screen2_hand.tsv` (one row per record and cell; regions and cell types of one donor set are separate cells).

- **Totals:**

  | Cell | INCL | UNC | LINK | EXCL |
  |---|---|---|---|---|
  | Smoking (brain and blood) | 29 | 55 | 9 | 1 |
  | AD (AD-C, AD-MCI, AD-PATH) | 54 | 28 | 16 | 5 |

- **Smoking blood (75 records).** The main INCL cohorts are:
  - COPDGene (GSE158699, SMK-CF);
  - CEDAR (E-MTAB-6666 and 6667, one donor set);
  - the E-MTAB-5278 / 5279 pair (one donor set, flag TOBACCO);
  - ever v never series (GSE20189, GSE55962, GSE18723, GSE20686, GSE252168).

  GSE171730 is a subset of GSE158699 (1216 of 1221 samples): LINK. GSE107846 (maternal smoking in pregnancy) is HX04.
- **S2b donor-key rule fixed.** 'pair' and 'family' were taken as donor IDs, and the 30% rule missed repeated designs.
  - New rule: strong keys (donor, subject, individual, patient, case id, brain num) need 3 values and 5% of the samples; other keys need 30%.
  - `S2B_MODE=rebuild` re-derives the donor IDs from the stored characteristics. It was run in the session, because it needs no downloads.
  - Result: 29 records changed. Examples: GSE84422 2004 → 118 donors; E-MTAB-6667 2967 → 361; GSE131617 426 → 71.
- **AD brain.**
  - Main bulk INCL records:
    - GSE33000 and the HBTRC series GSE44768 / 44770 / 44771 (same 230 donors in 3 regions; probable overlap with GSE33000);
    - GSE132903, GSE313307, GSE5281, GSE125583 and GSE95587 (Banner; 3 shared donor IDs), GSE278723, GSE118553, GSE48350;
    - GSE84422, GSE29378, GSE36980, GSE122063, GSE140841 and others.
  - Single-cell, sorted-cell and repeated designs are UNC (flags SC, REPEAT).
  - ArrayExpress copies and SuperSeries are LINK.
- **AD blood.**
  - INCL: AddNeuroMed (GSE63060 and GSE63061), GSE140829 (GSE140831 is a superset with other dementias: LINK), GSE85426, GSE226602, GSE153104, GSE249477 and E-MTAB-6094.
  - miRNA INCL (M1): GSE120584 (1021 AD v 288 controls), GSE338073 and GSE305625.
- **False AD calls found and fixed in H0** (they take effect in the next round):
  - 'AD' meaning alcohol dependence (GSE62699; the GSE161986 family, 'diagnosis: alcohol' with 'AD' in the titles);
  - atopic dermatitis ('Rural_AD', E-MTAB-16535);
  - sample titles that are UUIDs containing '-ad8c-' (E-MTAB-5200 / 5423, a pan-cancer compendium).

  E-MTAB-16535, E-MTAB-5200, E-MTAB-5423 and GSE268073 (a methylation array) were added to the `H0c_curation.tsv` exclusions.
- **Smoking data inside AD cohorts.** The S2b samples have smoking values only in:
  - E-MTAB-3732 (controls only);
  - the GSE161986 family (alcohol, not AD).

  In the parsed GEO and ArrayExpress sample fields, no AD cohort has smoking status for both AD and control donors. So the joint smoking and AD analysis will be cross-cohort, unless Screen 3 (papers and supplementary tables) or controlled-access cohorts (ROSMAP, Mayo, MSBB) give smoking per donor.

## 2026-12-29: Screen 3 set up (round 3)

- **Rules first.** `S2_criteria.md` is now version 1.1. Section 8 fixes the Screen 3 checks before the harvest is run.
- **Harvest script.** `S3_paper_audit.py` covers 313 records: every record with a cohort row in S2b, and every INCL / UNC record of the hand review. Per record it collects:
  - the linked papers (GEO, BioStudies). If there are none, the earliest Europe PMC papers that cite the accession, ranked first when they share an author with the GEO contributors, and checked for a data-deposit sentence;
  - publication types and retractions;
  - grants, affiliations, funding, conflict-of-interest and acknowledgement statements;
  - sentences from the full text on smoking, diagnosis, exclusions, overlap and substance use;
  - donor tables;
  - a tobacco-industry check (D-25);
  - smoking columns in the supplementary tables. A table counts only if it has donor-type columns (age, sex, diagnosis, ID), so results tables are skipped.
- **Sources.**
  - Full text and supplementary files: the PMC Open Access data on AWS (pmc-oa-opendata). One file at a time, with its size known in advance.
  - Fallbacks: Europe PMC full text for author manuscripts and preprints.
  - Europe PMC's supplementary zip service was too slow in the session test, so it is not used.
- **Session test.**
  - Tested on 10 records: GSE30272, GSE33000, GSE85426, GSE171936, GSE63061, GSE252168, GSE140829 and E-MTAB-5278, plus a 2-shard merge.
  - E-MTAB-5278 is matched for Philip Morris in the affiliations, grant, acknowledgement and GEO contact ('PMI R&D Neuchatel').
  - 'ClinicalTrials' was first matched as 'Altria'; fixed (word boundary).
  - GSE85426 and GSE140829 have no linked paper; the mined papers are reuse papers, so these records need a hand check.
- **Round 3.** `ROUND` is set to 3: the Kaggle notebooks run 10 S3 shards and the merge.

## 2026-12-30: round 3 done (Screen 3 harvest) and Screen 3 hand decisions

- **Kaggle round 3:** 10 shards and the merge in about 8 minutes.
  - EBI connection resets hit 4 BioStudies records and 23 records at the Europe PMC paper step; all were retried in the session (short).
  - Result: 313 records, 291 with a paper (47 found only by accession mining), 312 open full texts read, 0 errors left.
  - The summary now also counts paper-level errors.
- **Decisions** are in `S2_screen3_hand.tsv`: 167 rows, built by `S3_hand_build.py` from the Screen 2 rows plus the hand overrides written in that script.
  - Columns added: smoking source, smoking definition, diagnosis criteria, papers, tobacco.
  - Totals: smoking INCL 28 / UNC 57; AD INCL 54 / UNC 28. No record was excluded at Screen 3.
- **Tobacco industry (D-25):** only E-MTAB-5278, E-MTAB-5279 and E-MTAB-12751 (PMI R&D, Philip Morris Products S.A.). They were already flagged TOBACCO. No other record matched in affiliations, grants, funding, conflict-of-interest or acknowledgement statements.
- **Retraction:** one paper (PMID 34845413, a reuse paper of GSE140831, which is LINK). No primary paper is retracted.
- **Smoking definitions found; cells changed:**
  - SMK-CNC → SMK-CN: GSE18723 (39 v 39, after dropping 1 former smoker), GSE47415 and GSE220113 (never = < 100 cigarettes in lifetime).
  - SMK-CN → SMK-CNC: GSE105449 (its 'non-smokers' include people who quit more than 5 years ago).
  - E-MTAB-12751: SMK-CN 66 v 50. Screen 2 had counted 34 former smokers as current: 'former cigarette smoker' did not match the former rule. The rule is fixed in H0; no other S2b record was affected.
  - GSE161986: codes resolved from supplementary Table S3 (0 No, 1 Yes, 2 Ex-smoker, 9 Unknown): SMK-CN 20 v 6, within controls 8 v 3.
  - COPDGene: definition found (current = 'smoke cigarettes now, as of one month ago'). GSE324136 is the same cohort and compartment as GSE158699: one independence group, now UNC.
  - The source of the status was found for:
    - GSE253155 (LIBD): cotinine or nicotine toxicology plus next-of-kin;
    - GSE15289 (NOWAC): smoking in the past week;
    - GSE274848: breath CO;
    - GSE27272: cotinine;
    - GSE71220: self-report and / or eCO.
- **New smoking brain candidate:** GSE62699 (NAc, alcohol study).
  - Per-donor smoking is given only in supplementary Table S10: Yes 42 / No 18 / Ex 7 / Unknown 15; within controls 20 v 7.
  - To be linked to the GEO samples by age, sex, PMI, pH and RIN. Probable donor overlap with GSE161986.
- **AD criteria found** for most records (NINCDS-ADRDA, NIA-AA, IWG-2, CERAD / Braak). Flags added:
  - E-MTAB-11103 moved to AD-MCI: its 'AD' group is MCI due to AD plus preclinical AD.
  - GSE63060 / GSE63061 (AddNeuroMed): POSSIBLE-AD, because the AD group includes possible AD.
  - GSE113524: CTRL-PATH (controls up to Braak IV).
  - GSE261050: CHECK-DEF (how its AD group was cut is not stated).
- **Papers:**
  - No primary paper: 15 records (flag NO-PAPER; the definitions rest on the record only, e.g. GSE85426, GSE140829, GSE23323).
  - Paper not open: 24 records (flag NOT-OPEN).
- **Smoking in AD cohorts:** no AD record has a smoking column in any open supplementary table, and none reports smoking per donor in the text (GSE249477 gives it at group level only). This confirms the Screen 2 finding: the joint smoking and AD analysis is cross-cohort unless controlled-access cohorts give smoking per donor.
- **Cells after Screen 3** (records with ≥ 10 donors per arm):

  | Cell | INCL | UNC |
  |---|---|---|
  | SMK-CN, brain | 1 (GSE30272 DLPFC) | 2 |
  | SMK-CNC, brain | 3 (GSE171936 NAc; GSE253155 NAc and DLPFC) | 3 |
  | SMK-CN, blood | 11 | 9 |
  | SMK-CNC, blood | 9 | 17 |
  | SMK-CF, blood | 3 | 3 |
  | SMK-EN, blood | 1 | 14 |
  | AD-C, brain | 28 | 17 |
  | AD-C, blood | 16 | 8 |
  | AD-MCI, blood | 2 | 0 |
  | AD-PATH, brain | 7 | 2 |

## 2026-12-30: round 4 set up

- **Purpose:** re-run the automatic tables with the rules fixed during Screens 2 and 3:
  - LIBD region codes;
  - false AD calls;
  - 'former cigarette smoker'.

  The PRISMA counts and the S2b cohort table depend on these tables.
- **New task `h0erebuild`:** re-classifies the ArrayExpress sample tables saved in round 2 (commit 2b31d29^), so round 4 downloads nothing for H0 or H0e.
- **S2b retries:** a failed read is now retried after 30, 60 and 120 s.
- **Session test of the H0e rebuild** (2077 studies), with the outputs restored afterwards:
  - E-MTAB-12751: 257 former samples (were current);
  - E-MTAB-5200 / 5423: AD 103 → 0;
  - one unrelated blood-development study changed its control count.
  - E-MTAB-16535 still has AD calls at sample level (the 'atopic dermatitis' words are only in the study title). It is excluded through `H0c_curation.tsv`.
- **After the round:** compare the new S2b cohort table with the hand decisions of Screens 2 and 3, and carry over any count changes.

## 2026-12-30: round 4 done (re-classification with the fixed rules)

- **Kaggle:** H0 and H0e were re-classified from the saved raw records, then H0c and Screen 1, then 10 S2b shards and the merge (09:04 to 10:17 UTC).
- **EBI refused 31 ArrayExpress reads from Kaggle.** The read retries did not help there. In the session all 31 were read in 28 s, so EBI probably limits the Kaggle addresses. They were merged with the 10 round-4 parts: S2b read errors 0.
- **Screen 1:** INCL 306, UNC 501, PEND 476, EXCL 34944, LINK 1.
  - E-MTAB-5200 and E-MTAB-5423 (pan-cancer, false AD calls): HX07.
  - GSE268073: HX09 (methylation, curation exclusion).
  - E-MTAB-16535: HX02. A bug was fixed: Screen 1 did not apply the curation exclusions to ArrayExpress records.
  - GSE62699: hand decision UNC. Without the false AD call it had fallen to HX06, but it is a smoking candidate (Screen 3).
- **S2b:** 686 records, 114477 samples, 673 cohort rows, 69 overlap pairs.
  - Compared with round 2, the rows of hand-reviewed records changed only where expected: E-MTAB-12751 (former smokers now apart: SMK-CN 66 v 50, SMK-CF 66 v 34), the GSE174409 NAc row (LIBD code fix), and the false AD rows of GSE161986 and GSE62699, which are gone.
  - No new cohort with ≥ 10 donors per arm lacks a hand decision. `S2_screen3_hand.tsv` stays valid.
- **Smoking curation:** the GSE161986 / GSE161997 codes are recorded in `H0c_curation.tsv` (counts_smoking 20;6), so later rounds count them.

## 2026-12-30: stage-2 report (draft) and build

- **Report:** `S2_REPORT.md` (draft).
- **Build:** `S2_build.py` (session, about 1 s) gives:
  - `S2_cell_map.tsv` (hand-reviewed), `S2_groups.tsv`, `S2_cells.tsv` (provisional roles), `S2_gate.tsv`;
  - `S2_prisma.tsv` and `S2_prisma.svg`, `S2_screen2_disposition.tsv`;
  - `ND-AD_human_stage2_workbook.xlsx`.
- **Gate (bulk, independence groups):** whole blood Level 2; DLPFC Level 2 (Level 1 with current v never only); PBMC, CD4 and CD8 Level 1;
  nucleus accumbens and the other brain regions below Level 1. NAc fails on the AD side: only MSBB, with 13 controls.
- **Fixes:**
  - YESNO: smoking coded yes / no or 0 / 1 had no S2b cell, so 19 Screen 1 INCL records dropped out unseen. S2b rebuilt: +24 rows.
    16 records have Screen 2 rows (UNC, S3-PENDING).
  - Generic donor labels removed from the overlap check (−3 false pairs).
  - 31 duplicate error rows removed from `S2b_files.tsv`.
- **Found by the per-record disposition:** 488 Screen 1 UNC records were never hand-screened (390 S2a, 94 GEO, 4 SRA). They are the
  main open item of stage 2.
- **Round 5 prepared, not started:** `S3_MODE=append` in `S3_paper_audit.py`, `round5_queue` in `run_stage2.sh`. `ROUND` stays 4 until
  the hand screening is done, so that one round 5 covers all new records.

## 2026-12-30: hand screening of the 488 records that passed Screen 1 as uncertain

- **94 GEO records:** EXCL 63, LINK 2; sent to Screen 2: UNC 10, S1 6, MAP 13.
- **390 S2a records and 4 SRA records:** EXCL 205, LINK 178 (141 ArrayExpress copies of excluded GEO series, 37 BioProjects of screened
  GEO series), PEND 6 (GSA-Human 3, CNGBdb 2, dbGaP 1); sent to Screen 2: UNC 1, S1 1, MAP 3.
- **New conventions:** Screen 2 decision MAP (evidence map only) and cell S1 (other substance use), in `S2_criteria.md`.
- **Fixes:** hand decisions now apply to SRA projects, and the SRA rule checks the data kind (3 DNA projects were INCL); 52 duplicate
  rows removed from `S2_screen1_hand.tsv`; `S3_paper_audit.py` reads NCBI BioProjects (title, description, linked PubMed IDs).
- **Gate unchanged.** New candidates include GSE80696 (NAc, NIA-Reagan scores, 26 donors), GSE104704 (temporal lobe, 12 v 10) and
  PRJNA949611 (whole blood, smoking yes / no 39 v 99). New controlled-access candidates: PRJCA068672, PRJNA972172, PRJCA016717.
- **`ROUND` set to 5:** the Screen 3 harvest of 37 records (34 with flag S3-PENDING).

## 2026-12-30: round 5 done and Screen 3 of the added records

- Round 5 (one notebook, about 3 minutes) harvested papers for 37 records; 13 records with HTTP 500 errors were retried in the session.
- Screen 3 decisions in `S3_hand_build.py` (cell map synced): INCL GSE104704, GSE80696, GSE90828, GSE63087 (SMK-CN miRNA 47 v 69, codes
  resolved from the paper), GSE50011 (SMK-CN 18 v 21, HIV), GSE68526 (SMK-EN), GSE329249 / GSE328687 (SMK-INT, Japan Tobacco),
  PRJNA949611 (SMK-CNC 39 v 99) and 3 S1 controls; CHASRS, GSE79092 and GSE87656 moved to SMK-EN; GSE94138 and GSE75511 to MAP.
- Totals: 93 INCL and 105 UNC records; 27 smoking and 50 AD independence groups. Gate: whole-blood miRNA rises to Level 2; the rest is
  unchanged.
- GSE63087's TOBACCO match was false (a cited author named Gallaher).

## 2026-12-30: hand check of the 109 evidence-map records

- 102 stay MAP, 6 EXCL (HX03 4, HX09 2), 1 UNC: GSE15222 (Webster 2009, 176 AD v 188 controls, cortex). S2b's region split had left it
  at 176 v 6 because its AD samples have no region; a check of all records found no other case. New flag REGION-MIX.
- Every record that passed Screen 1 now has a hand decision at Screen 2. Totals: 93 INCL, 106 UNC; gate unchanged.

## 2026-12-30: start of stage 3 (P3) and corrections to the stage-2 inventory

- Stage 3 plan and data manifest in `../stage3/` (`P3_PLAN.md`, `P3_manifest.py`).
- Data-type check: 5 records were not expression data (3 methylation arrays, CEDAR genotyping E-MTAB-6666, a protein array GSE114043):
  EXCL HX09. GSE241957 flagged TARGETED. Totals now 92 INCL, 102 UNC; gate unchanged.
- Role rule fixed to protocol 5.4 (1-2 cohorts: all D).
- Controlled access: protocol 12 (open data only) settles the access questions; ROSMAP and the PEND records are listed, not used.

## Next

1. Stage 3 (P3): see `../stage3/P3_PLAN.md`.
