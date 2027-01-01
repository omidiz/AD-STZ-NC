# Human arm, stage 3 (P3): Kaggle steps

## P3 round 1: pilot (one record per technology)

1. Kaggle → New Notebook → File → Import Notebook → `analysis/human/stage3/kaggle/hs3_pilot.ipynb`.
2. Settings: Accelerator **None**, Internet **On**; Add-ons → Secrets: attach **GITHUB_AD**.
3. **Save Version → Save & Run All (Commit)**. One notebook only. Expected time: 30–60 minutes.
4. What it does (`run_stage3.sh`, ROLE=pilot):
   - builds the R / Bioconductor environment with micromamba (versions written to `stage3/env/`);
   - downloads the files of the 7 records in `P3_pilot.tsv` from GEO and records their SHA-256 hashes;
   - pre-processes each record (RMA, neqc, Agilent normexp + quantile, author counts, ABI log2 + quantile) or, for the two
     two-colour records, only writes the file format to the log;
   - runs the sample checks (sex from XIST and Y genes against the metadata, tissue markers, choroid-plexus and IEG panels,
     PCA, correlation outliers). No group labels and no differential expression.
5. Output: `stage3/pilot/` on the branch (logs, sample, feature and QC tables, hashes); the expression matrices in the notebook
   output (`/kaggle/working/p3`) and as assets of the draft release `p3-data`.
6. When the log ends with `STAGE 3 pilot COMPLETE`, tell the session; it reads `stage3/pilot/SUMMARY.txt` and the run logs.

## P3 round 2: Tier A batch 1 (40 records, 4 notebooks at the same time)

1. Import the 4 notebooks `analysis/human/stage3/kaggle/hs3_tierA1_slot0.ipynb` … `hs3_tierA1_slot3.ipynb`.
2. Same settings as the pilot (Accelerator None, Internet On, secret GITHUB_AD); Save & Run All (Commit) for all 4.
3. Each slot builds the environment (about 5 minutes), then runs its 10 records of `P3_tierA1.tsv`, two at a time. The raw
   downloads of a record are deleted after it is processed (hashes are kept). Expected time: 2–5 hours per slot.
4. Output: `stage3/tierA1/` (per-record logs, sample, feature and QC tables, hashes; one `matrices.hashes.slotK.tsv` per slot);
   matrices as assets of the draft release `p3-data`.
5. When all 4 logs end with `STAGE 3 tierA1.slotK COMPLETE`, tell the session.

## P3 round 3: Tier A batch 2 (9 records, 3 notebooks at the same time)

1. Import `analysis/human/stage3/kaggle/hs3_tierA2_slot0.ipynb`, `hs3_tierA2_slot1.ipynb`, `hs3_tierA2_slot2.ipynb`.
2. Same settings (Accelerator None, Internet On, secret GITHUB_AD); Save & Run All (Commit) for all 3.
3. Records (`P3_tierA2.tsv`): MSBB DLPFC arrays (GSE84422, U133A and U133B, only the 113 arrays of the two frontal regions),
   GSE86434 (expression part of GSE87650), kallisto files (GSE140841, GSE307931), ArrayExpress (E-MTAB-5278, E-MTAB-5279 CEL;
   E-MTAB-12751 processed matrix, whole-blood samples only), GSE328687 (Excel). Each record is pushed when it is done.
4. When all 3 logs end with `STAGE 3 tierA2.slotK COMPLETE`, tell the session.

## P3 round 4: batch 3, FASTQ -> salmon (19 notebooks) + E-MTAB-5278 (1 notebook), all 20 at the same time

1. Import the 19 notebooks `analysis/human/stage3/kaggle/hs3_fastq_slot00.ipynb` … `hs3_fastq_slot18.ipynb`. Keep
   `hs3_tierA2_slot2.ipynb` (it re-runs E-MTAB-5278, the only record in `tierA2/REDO`).
2. Same settings (Accelerator None, Internet On, secret GITHUB_AD); Save & Run All (Commit) for all 20.
3. What a FASTQ slot does (`run_fastq.sh`): a small environment (salmon 1.10, sra-tools, pigz; about 2 minutes); the salmon
   index of Ensembl 112 cDNA + ncRNA (about 15 minutes, built while the first sample downloads); then its 23–24 samples of
   `P3_fastq_samples.tsv` (about 83 GB, 0.7–0.8 G read pairs per slot; the split is by size, so the slots end together).
   salmon uses all 4 CPUs while the next sample downloads in the background; FASTQ files are deleted after use. Expected
   time: several hours per slot (the 12-hour limit is enough; a stopped slot resumes from its uploaded tar when run again).
4. Output: `stage3/fastq/` (one log and one stats table per slot: reads, mapping rate, library type, source); the salmon files as
   one tar per slot in the draft release `p3-data`.
5. When all 19 logs end with `FASTQ slotKof19 COMPLETE`, tell the session; then import and run `hs3_salmon_gather.ipynb`
   (one notebook, under 1 hour): gene counts with tximport and the sample checks of the 4 FASTQ records.

### P3 round 4b: FASTQ round 2

1. Stop the 19 FASTQ notebooks that are still running (round 1). Their uploaded samples are kept.
2. Run the same 19 notebooks again (Save & Run All); they read `fastq/ROUND` (2) and split the 293 unfinished samples.
3. Each slot uploads after every sample and stops cleanly at 11.3 hours (`STOPPED AT THE TIME LIMIT`: run it again to resume).

## P3 round 5: Tier B batch 1 (1 notebook, while the FASTQ round 2 runs)

1. Import `analysis/human/stage3/kaggle/hs3_tierB1.ipynb` and run it when a notebook is free (after `hs3_tierA2_slot2`).
2. Same settings (Accelerator None, Internet On, secret GITHUB_AD); Save & Run All (Commit).
3. It runs the 148 rows of `P3_tierB1.tsv`, six at a time, large records first; each row is pushed when it is done.
   Expected time: 4–6 hours. Output: `stage3/tierB1/`; matrices in the draft release `p3-data`.

### P3 round 4c: FASTQ round 3, then the salmon gather

1. Run the same 19 FASTQ notebooks again (stop any that still run); they read `fastq/ROUND` (3): 166 samples, about 2 hours.
2. When all 19 logs end with `COMPLETE`, import and run `hs3_salmon_gather.ipynb` (one notebook, under 1 hour).
