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

## Next

1. The user runs the three Kaggle notebooks (`search`, `reclassify`, `audit`).
2. In the session: hand review of Screen 2 (`S2b_cohorts.tsv`, `S2b_overlap.tsv`, `S2b_files.tsv`), Screen 1 hand screening of the new S2a records (`S2_screen1.tsv`, decision UNC), then Screen 3 (papers).
