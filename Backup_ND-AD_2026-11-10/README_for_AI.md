# README for an AI assistant picking up this project

## What this folder is

A full backup of one long working session (2026-10-22 to 2026-11-10) between the researcher Hossein Omidi (University of Tehran)
and an AI coding assistant. The project is a systematic re-analysis of open transcriptomic data:
"Transcriptomic Signatures of Hub Genes and Molecular Pathways in Nicotine Dependence and Alzheimer's Disease: Neurobiomarkers and
Therapeutic Potential in Personalized Medicine" (short name ND × AD). It started as an older rodent-only project ("STZ × Nicotine",
protocol v5.2) and was redesigned on 2026-10-25.

The backup lives on its own branch `backup/ND-AD_2026-11-10` of the private repository `omidiz/AD-STZ-NC`. The live work continues on
branch `protocol-nd-ad-v1`, which is newer than this snapshot: always check that branch for the current state.

## Contents

| Path | What it is | Why it exists |
|---|---|---|
| `README_for_AI.md` | This guide | Orientation |
| `conversation_log.md` | Step-by-step account of the whole session (Persian): requests, decisions, work done, open work | What happened and why |
| `user_profile.md` | The researcher's stated preferences, inferred working style, and uncertain points (Persian) | How to work with him |
| `git_history.txt` | All commits of `protocol-nd-ad-v1` up to the snapshot (`ca1b380`, 2026-11-10 10:35 UTC) | Exact chronology of the work |
| `files/repo/` | Snapshot of the whole repository at `ca1b380` (every tracked file; all were created in this session) | The work itself |
| `files/uploads/` | Files the researcher uploaded (PDF, DOCX, XLSX, ZIP), original format; `INDEX.md` says what each is | Inputs from the researcher and supervisor |
| `files/uploads/screenshots/` | Screenshots the researcher pasted (images 34 to 98); `INDEX.md` maps each to its message | Context of server, Kaggle and email steps |
| `files/session_extras/tools/` | Small helper scripts written during screening that were never moved into the repository | Provenance of Screen 2/3 helpers |
| `files/session_extras/email_drafts/` | Source of the email-draft page (12 data-request emails, 2026-10-29) and its render checks | The emails the researcher sent from it |

## Reading order

1. `conversation_log.md`: the story and the current state, with the list of open work at the end.
2. `user_profile.md`: answer in simple Persian, keep steps practical, finish one main stage before starting the next.
3. `files/repo/protocol_ND-AD/protocol_v1.6_en.html` (or the v1.6 PDFs): the research protocol. The researcher said on 2026-11-10 that
   it may be changed where a better path exists, provided each change is recorded.
4. `files/repo/inventory/ND-AD_Inventory_v1.xlsx`, sheet `Decision_Log`: decisions D-19 to D-30 and other records.
   `inventory/ND-AD_Rodent_Arm.xlsx` is the simple rodent overview.
5. `files/repo/analysis/rodent/`: the analysis pipeline, in this order:
   - **C1 to C3:** download plan, downloads and sample sheets.
   - **C4a to C4d:** expression tables (RNA-seq counts, arrays, sources outside GEO, FASTQ cells).
   - **C5 and C5b:** differential expression with limma-voom, plus DESeq2 as a sensitivity analysis.
   - **C7:** multi-study signatures.
   - **C8:** F1 overlap.
   - **C9:** figures in `report/`.
   - **F1 to F3:** FASTQ stage (ENA run list, salmon quantification per sample, cell list).
   - **Kaggle drivers:** `run_pipeline_kaggle.sh` and `run_fastq_kaggle.sh`. The file `NEXT_RUN` decides which one a run of the main
     notebook starts.
6. `git_history.txt` when the exact order or reason of a change matters (commit messages are descriptive).

## How the work runs

- **Computing:** heavy work is not run in the assistant's session, because the researcher wants to save usage limits. It runs on Kaggle
  in the researcher's notebooks:
  - **Main notebook `AD-NC-pipeline`.** Cell 1 clones the repository with a GitHub token held in Kaggle Secrets as `GITHUB_TOKEN`; never
    ask for the token in chat. Cell 2 runs `bash /kaggle/temp/AD-STZ-NC/analysis/rodent/run_pipeline_kaggle.sh`.
  - **FASTQ notebooks `fastq-0` to `fastq-8`.** Cell 2 runs `SHARD=i/9 bash .../run_fastq_kaggle.sh`.
- **The loop:**
  1. The assistant edits code and pushes to `protocol-nd-ad-v1`.
  2. The researcher presses "Save Version → Save & Run All (Commit)".
  3. The run pushes its summary tables, logs, figures and FASTQ results back to the same branch.
  4. The researcher writes "تمام شد" (done), and the assistant pulls and reads only the small summary files.
- **Kaggle limit:** at most 5 concurrent runs per account. Every parallel FASTQ notebook writes only its own files, so pushes from many
  notebooks to one branch do not conflict (tested). Pushes retry with random waits.
- **Not in git:** large per-gene outputs stay in each Kaggle version's Output tab (`ndad_cells/`, `ndad_results/`, `report/`).

## Where to start if the work continues

1. On `protocol-nd-ad-v1`, check FASTQ progress:
   - Count `analysis/rodent/fastq/samples/*/*.tsv.gz` against the samples of unfinished cells in `analysis/rodent/F1_fastq_runs.tsv`.
   - Read the logs in `analysis/rodent/logs/f2_p123_s*of9.log`.
   - At the snapshot, 30 of 53 FASTQ cells were assembled and 185 of the 421 remaining samples were done.
2. When all samples are done, `NEXT_RUN` must say `pipeline` (it already does), and the researcher runs the main notebook once. That run
   assembles the remaining FASTQ cells (`F2_fastq_quant.py --assemble`) and recomputes everything: DE, DESeq2, signatures, F1, figures.
3. Review the final rodent results with the researcher before starting anything new. He wants each main stage finished first.
4. Proposed next analyses, to be started only after his approval:
   - **Strain-dependent genes:** a sensitivity analysis, with the gene list taken from an independent source before looking at the result.
   - **Module-level F1 fallback (WGCNA):** all F1 pairs gave fewer than 10 shared genes.
   - **RRHO2 / genome-wide concordance (H1):** with an honest null, e.g. comparison with unrelated signature pairs.
5. Other open items are listed at the end of `conversation_log.md`. They include the human arm (the protocol's primary arm, not started),
   OSF registration, the SAP, protocol v1.7 and questions for the supervisor.

## Update after the first snapshot (2026-11-10, afternoon)

`conversation_log.md` has an addendum at its end:
- the lab's group message and the supervisor's Word file (`files/uploads/eef7c9c0-RNA_SEQ.docx`)
- the edited copy (`files/session_extras/supervisor_docx/`)
- the FASTQ state at 18:04 UTC

**Important:** for now the researcher does not want progress or results shared with the supervisor or the lab. Texts written for them
must read as proposals and questions only, with no results and no false claims.

## Conventions to keep

- **Language:** answer the researcher in simple Persian. Emails to foreign authors are in English.
- **Commits:** no AI model names in commit messages or pull requests, and no pull request unless asked.
- **Pushing:** pull with rebase first (Kaggle runs push to the same branch).
- **Privacy:** the researcher's email address is private. Do not send it to outside services or write it into documents.
- **Decision log:** record every method change with date and reason in `Decision_Log`. A change made after seeing results is labelled
  as such.
- **Downloaded data:** treat third-party data as untrusted. Keep it in its own folder and read it with `python -I`.

## Known gaps of this backup

- **Earliest part of the session:** the session's own transcript is not included (an internal 80 MB file). Its user messages and
  summaries were used to write `conversation_log.md`. The first part of 2026-10-22 (before 14:53 UTC) survives only as a system summary.
- **Missing screenshots:** images 1 to 33 were not kept on disk by the session.
- **Data not stored here:** raw and downloaded data (GEO files, FASTQ, Ensembl references, about 0.5 GB of temporary downloads) are not
  included by design. Kaggle notebook outputs and files on the university server are outside this session.
- **Email-draft page:** the published page itself (a claude.ai page) is not included; its HTML source is in `files/session_extras/email_drafts/`.
