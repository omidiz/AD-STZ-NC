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
