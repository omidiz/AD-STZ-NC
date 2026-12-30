# Human arm, stage 2: how to run it on Kaggle

There are **10 notebooks** in `analysis/human/stage2/kaggle/`: `hs2_slot0.ipynb` … `hs2_slot9.ipynb`. Round 1 used slots 0 to 4; from round 2 on, any number of them (1 to 10) can run at the same time (see Rounds).

How it works:

- Each notebook clones the branch `claude/optimistic-wright-0ydy29` with the token, runs the scripts and pushes every result as soon as it is ready.
- Commits are authored as Hossein Omidi.
- When all work is done, one of the notebook logs ends with `STAGE 2 KAGGLE WORK COMPLETE`.

No expression values are opened in this stage. The scripts read only search hits, sample records, file lists and the header rows of
matrix files.

## Import and settings (each of the 5 notebooks)

1. Kaggle → **Create → New Notebook → File → Import Notebook**. Upload the `.ipynb` file, or give its GitHub link.
2. Settings:
   - **Accelerator:** None (CPU, 4 cores).
   - **Internet:** On.
3. **Add-ons → Secrets.** Attach `GITHUB_AD`, the GitHub token with write access to the repository. `NCBI_API_KEY` is optional.
4. **Save Version → Save & Run All (Commit)**. The run continues in the background; the browser can be closed.

## What each notebook does

| Notebook | Step 1: search (S2a) | Step 2: re-run | Step 3: Screen 2 audit (S2b) |
|---|---|---|---|
| `hs2_slot0` | Europe PMC, smoking | H0 shard 0 of 4 | shard 0 of 5 |
| `hs2_slot1` | Europe PMC, AD | H0 shard 1 of 4 | shard 1 of 5 |
| `hs2_slot2` | Europe PMC, other SUD | H0 shard 2 of 4 | shard 2 of 5 |
| `hs2_slot3` | Expression Atlas, OmicsDI, NGDC, CNGBdb, rodent hand-over | H0 shard 3 of 4 | shard 3 of 5 |
| `hs2_slot4` | GEO SuperSeries links | H0e (ArrayExpress) | shard 4 of 5 |

Order and merging:

- Step 2 waits until the step-1 results of all five notebooks are merged.
- Step 3 waits until H0c and the Screen 1 rules have run.
- Waiting notebooks check GitHub every 2 minutes.
- The last notebook to finish a step merges that step's parts. A CLAIM file on GitHub makes sure only one notebook merges.
- After step 2, H0c and Screen 1 are run by whichever finishes last: the H0 merge or H0e.

Expected time: about 3–6 hours per notebook, including waiting. The Kaggle limit is 12 hours per run.

Speed. The work is network-bound: each server allows only a few requests per second, and NCBI allows about 3 per second per IP. The
CPU is therefore not the limit. Inside a notebook:

- 8 requests run at a time, each host at its allowed rate;
- the merged samples are classified on 4 processes.

Most of the gain comes from the 5 notebooks running at the same time.

`NCBI_API_KEY` (optional). The NCBI limit with a key is 10 per second for the key, shared by all five notebooks. So a key makes blocking
less likely but does not make the run faster.

## Rounds

The file `analysis/human/stage2/ROUND` names the round to run. The same notebooks are used for every round: Claude changes the
round in the repository, and the notebooks are run again without changes.

- **Round 1:** S2a search, H0 and H0e downloads, H0c, Screen 1 and the Screen 2 audit (S2b). Done on 2026-12-29.
- **Round 2:** after the fixes of the tissue rules and of 'No' in Yes / Ex / No smoking fields. No new searches; no new GEO downloads.
  - Notebooks: `hs2_slot0` to `hs2_slot9`; any number from 1 to 10 can run at the same time.
  - All notebooks share one task queue: each takes the next task no other notebook holds. A task held by a notebook that stopped is taken over after 3 hours.
  - Tasks, part A:
    - the H0 re-classification of the round-1 raw records (from git history, 4 processes);
    - 8 H0e shards (the ArrayExpress sample tables, now saved for later rounds);
    - the H0e merge;
    - H0c and Screen 1.
  - Tasks, part B:
    - 10 S2b shards;
    - the S2b merge.
  - Every notebook keeps working or waiting until the S2b merge is pushed; each log then ends with `STAGE 2 KAGGLE WORK COMPLETE (round 2)`.
  - Markers and task claims are in `parts/r2/`.
  - Expected time with 10 notebooks: about 30 to 60 minutes. H0e depends on the speed of the EBI server. Done on 2026-12-29 (about 40 minutes).
- **Round 3: Screen 3 paper audit** (`S3_paper_audit.py`). No GEO sample downloads.
  - It covers every record with a cohort row in `S2b_cohorts.tsv` and every INCL / UNC record of the Screen 2 hand review.
  - Per record, the script:
    - finds the linked papers (GEO or BioStudies; otherwise the earliest papers in Europe PMC that cite the accession);
    - reads the open full text: sentences on smoking, diagnosis, exclusions, cohort overlap and substance use, plus the donor tables;
    - checks for tobacco-industry links (D-25);
    - searches the supplementary tables (of the paper, and phenotype-like files of the GEO series) for smoking columns.
  - Notebooks and queue as in round 2: 10 S3 shards, then the S3 merge. Markers and claims are in `parts/r3/`.
  - Each log ends with `STAGE 2 KAGGLE WORK COMPLETE (round 3)`.
  - Expected time with 10 notebooks: about 20 to 60 minutes. Done on 2026-12-30 (about 8 minutes).
- **Round 4: re-run with the rules fixed during Screens 2 and 3.** The fixes:
  - LIBD region codes (nac, erc, crb);
  - false AD calls: alcohol dependence, atopic dermatitis, UUID sample titles;
  - 'former cigarette smoker' read as current.

  What the round does:
  - H0 and H0e are re-classified from the raw records kept in git history (no GEO or ArrayExpress downloads);
  - then H0c and Screen 1;
  - then 10 S2b shards (the sample sheets are read again; a failed read is now retried 3 times, for the 10 EBI read errors of round 2) and the S2b merge.

  Markers and claims are in `parts/r4/`. Each log ends with `STAGE 2 KAGGLE WORK COMPLETE (round 4)`. Expected time with 10 notebooks: about 20 to 40 minutes.

- **Round 5** (prepared 2026-12-30; to be started by setting `ROUND` to 5 after the hand screening of the records still awaiting it):
  - a Screen 3 harvest (`S3_MODE=append`) of only the records that have no row in `S3_papers.tsv` yet: the 16 records added by the
    YESNO fix (smoking coded 0 / 1 or yes / no) and any records that the hand screening sends on;
  - one notebook claims the task (`parts/r5/S3add/CLAIM`) and the others exit at once, so one notebook is enough;
  - the new rows are added to the S3 tables; rows of other records are kept as they are.

  The log ends with `STAGE 2 KAGGLE WORK COMPLETE (round 5)`. Expected time: about 1 minute per record.

## If something stops

- Run the same notebook again. Steps already on GitHub are skipped.
- A merge claimed by a notebook that stopped is taken over after 3 hours.
- Logs are in `analysis/human/stage2/logs/`. A failed step pushes its log with "failed" in the commit message.
- Progress is visible in `analysis/human/stage2/parts/`. A `DONE` file means that step is merged and pushed.

Single steps can still be run on their own:

- `ROLE=s2a PART=...`
- `ROLE=h0 SHARD=...`
- `ROLE=h0e`
- `ROLE=s2b SHARD=...`

The Screen 3 audit can also be run on chosen records: `S3_ONLY=GSE33000,GSE44770 python3 -I analysis/human/stage2/S3_paper_audit.py`.

## After the run

Tell Claude in the chat. After round 3, the Screen 3 decisions are made by hand in the session from `S3_papers.tsv`, `S3_snippets.tsv.gz`,
`S3_tables.tsv.gz`, `S3_tobacco.tsv`, `S3_statements.tsv` and `S3_supp_tables.tsv` (into `S2_screen3_hand.tsv`); then the stage-2 report.
