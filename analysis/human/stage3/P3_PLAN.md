# Human arm, stage 3 (P3): data and SAP — plan

Protocol: `protocol_ND-AD` v1.6, section 14 (P3 = download, FASTQ processing, QC, D/R/T allocation; write and lock the SAP), with
sections 5.2–5.4, 6, 8, 9, 11 and 12. Input: the stage-2 inventory (`../stage2/S2_REPORT.md`). Started 2026-12-30.

## Rules that hold for all of P3

- **No differential expression before the SAP is locked.** P3 opens expression values only for pre-processing and the sample checks of
  protocol 8.2 and 8.3 (sex, tissue identity, PCA and correlations, composition panels). Group labels are used only where the protocol
  needs them before DE: the collinearity check of the choroid-plexus score with group (8.3) and the arm sizes.
- **No gene selection by group difference**, no sample removal without an independent technical reason (8.2), and no tissue chosen by
  results (5.3).
- **Open data only** (protocol 12). Controlled-access records stay listed, not used.
- **Heavy work runs on Kaggle** (repository rule): downloads, FASTQ processing, normalisation and QC. The session writes the scripts,
  the step list and the decisions.
- Every change after a step is logged with its date (protocol 11): minor changes in `P3_change_log.md`, major ones as an amendment.

## Primary compartments (protocol 5.2; from the gate, metadata only)

| Compartment | Gate | Role in the analysis |
|---|---|---|
| Whole blood (bulk mRNA) | Level 2 (also with current v never only) | primary (blood) |
| DLPFC, BA9/46 (bulk mRNA) | Level 2 (Level 1 with current v never only) | primary (brain 1) |
| Nucleus accumbens | below Level 1 (AD side: MSBB with 13 controls; GSE80696 is AD pathology only) | secondary, exploratory |
| Hippocampus, temporal cortex, other regions; PBMC and blood cell types | below Level 1 or Level 1 | secondary |
| miRNA (M1) | whole blood Level 2 | secondary / exploratory (protocol 9.12) |

The protocol expected the nucleus accumbens as a primary brain region. It fails the gate on the AD side, so only one brain region is
primary. This is recorded in the SAP as a dated decision (flexible element, protocol 11), not changed after seeing any result.

## Steps

| Step | What | Where | Output |
|---|---|---|---|
| P3.1 | Data manifest: tier, cells, platform and source per record (protocol 8.1) | session | `P3_manifest.py`, `P3_manifest.tsv`, `P3_manifest_hand.tsv` |
| P3.2 | Pilot: one record per technology (Affymetrix CEL, Illumina non-normalized, Agilent raw, author counts), to test the pipeline | Kaggle | normalised matrices, sample tables, logs |
| P3.3 | Tier A acquisition and pre-processing (whole blood and DLPFC): arrays and author counts | Kaggle | per-study gene-level matrices and sample tables |
| P3.4 | Tier A FASTQ records: salmon (Ensembl 112) + tximport | Kaggle | per-study count matrices |
| P3.5 | Sample checks and composition panels (8.2, 8.3) for Tier A | Kaggle | per-study QC report; no DE |
| P3.6 | Resolve the UNC records of Tier A (definitions, donors, overlaps: BrainCloud v LIBD; GSE117064 v GSE113740) | session | Screen 3 updates |
| P3.7 | Tier B (secondary cells, miRNA, S1) and Tier C (single-cell reference), as P3.3–P3.5 | Kaggle | as above |
| P3.8 | Covariates per study (from metadata, by confounding reasoning; 9.1), final D/R/T roles (5.4), parameters | session | SAP draft |
| P3.9 | Search update before SAP lock (protocol 7) | Kaggle + session | search log update |
| P3.10 | SAP lock: software versions, seeds, input hashes, commit (protocol 12) | session | locked SAP |

## Storage

- The repository keeps scripts, manifests, sample tables, QC summaries, logs and the SHA-256 hash and size of every data file.
- Large files (raw downloads and normalised expression matrices) do not go into git. Normalised matrices are kept in the notebook
  output and uploaded as assets of a draft GitHub release of this repository (`p3-data`; a draft makes no tag), one asset per study,
  with the hash recorded in the repository. Raw downloads stay in
  the Kaggle working folder only and can be fetched again from GEO / ArrayExpress / ENA.

## Pre-processing (protocol 8.1)

- RNA-seq: author gene counts when deposited; otherwise FASTQ -> salmon with Ensembl 112 -> tximport. TPM / FPKM are never used as
  counts (records with TPM / FPKM only are flagged FPKM-ONLY).
- Affymetrix: CEL -> RMA (oligo or affy by array type). Illumina beadarray: non-normalized intensities with detection p-values ->
  neqc. Agilent single colour: normexp background correction and quantile normalisation. Two-colour arrays (GSE30272, Rosetta
  GSE33000 / GSE44770): channel reading or ratio model in limma; a reference pool is not a biological sample.
- Processed matrices (flag PROCESSED) only when no raw data exist, with the authors' methods recorded.
- Identifiers: versioned Ensembl / NCBI Gene; probes sharing a symbol are not summed automatically. Gene filtering independent of
  group labels.

## Tier A in numbers (from `P3_manifest.tsv`, 2026-12-30)

56 records: RNA-seq 21, Illumina beadarray 12, Affymetrix 11, Agilent 7, two-colour 3, ABI 1, NanoString 1. Source flags: FASTQ 4,
CHECK 6, PROCESSED 3, FPKM-ONLY 1, TARGETED 1.

## Status

- 2026-12-30: plan, manifest and the pilot scripts (`run_stage3.sh`, `p3_env.sh`, `P3_fetch.py`, `P3_preprocess.R`,
  `P3_pilot.tsv`, notebook `kaggle/hs3_pilot.ipynb`). The R script was tested in the session on synthetic data only (Illumina and
  counts paths); the array paths are tested by the pilot.
- 2026-12-30, pilot run 1 (Kaggle): GSE15289 and GSE253155 processed; matrices uploaded to the draft release. Problems found and
  fixed: (1) GSE253155: the count file header has one field fewer than the rows, so sample names were shifted by one column; the
  sex check caught it (54 of 152 mismatches); (2) the conda build of preprocessCore fails on Kaggle (pthread error 22) and is
  rebuilt without threads; (3) GSE23323 is two-colour (ImaGene, one file per channel; sample v a common pool of smokers, the same
  pool on all 44 arrays); (4) GSE79092 has no detection p-values (flag NO-DETECTION: log2 + quantile); (5) GSE30272 (sample Cy3 v
  pooled reference Cy5) and GSE33000 (Resolver log10 ratios v a common DLPFC pool; no raw channel files; 227 samples reused in
  GSE44770) got their own methods. New check: every study is correlated with the authors' series-matrix values, per sample
  (sample matching and ratio orientation).
- 2026-12-30, pilot runs 2 and 3: run 2 stopped in the environment step (preprocessCore was rebuilt with threads again: the
  unnamed configure.args went to BiocVersion; fixed). Run 3: GSE20189 (RMA; r = 1 with the authors' values), GSE253155 (194 of 194
  samples matched; 3 sex mismatches), GSE15289 and GSE33000 (10 sex mismatches of 624) done. Fixed for run 4: ImaGene file pairs
  (GSE23323), the sample channel of GSE30272 (both label protocols name "Reference"), ILMN probe symbols (GSE79092). Run 4 redoes
  only these three (`pilot/REDO`).
- 2026-12-30, pilot run 4: GSE79092 (NO-DETECTION; symbols from GPL10558) and GSE15289 done (no XIST probe; Y genes too weakly
  separated, 2.9 SD: sex not predicted). GSE30272: values correlated at r = -0.95 with the authors' log2(sample/reference) on all
  269 arrays, and the Y-gene score was reversed by sex (all 111 males low): in this file format SR holds Cy3 (sample), SG Cy5
  (reference); mapping fixed. GSE23323: one 635 file has another name (pairing by GSM). Sex now also read from the GEO
  characteristics when stage 2 has none. Run 5 redoes GSE23323 and GSE30272.
- 2026-12-30, pilot run 5: GSE23323 (r = 0.94 with the authors' values; sample Cy5 on all 44 arrays) and GSE30272 (r = 0.95 after
  the channel fix) done. The Y-gene sex split of GSE30272 is complete (one borderline case, GSM750157); the 90 mismatches in the
  pilot QC table are a coding error (sex written into a logical column), fixed. **Pilot complete: all 7 technologies work.**
- Tier A batch 1 (`P3_tierA1.tsv`, 40 records: the 33 GEO arrays and author-count records of Tier A with a clear method, plus the
  7 pilot records again, so that every Tier A output comes from one code version). New methods: agilent_auto (Feature Extraction
  or ImaGene, one or two channels), table_quantile, fpkm_log. Batch 2 (later): FASTQ records (salmon), ArrayExpress records,
  GSE84422 (MSBB: only the BA9/46 arrays), GSE87650 and GSE97474 (SuperSeries: subsets), GSE241957 (NanoString, supporting
  only), GSE198048 (normalised matrix only).
- 2026-12-30, Tier A batch 1, run 1: 26 of 40 records done and uploaded. 14 failed; causes and fixes: empty files field merged by
  bash read (GSE33000, GSE44770; now "-"); Illumina files with BEAD_STDERR and NBEADS columns (GSE140829, GSE34198; only AVG_SIGNAL is
  read) and a leading comment line (GSE34198); GSE158699 "TMM counts" are log values with negatives (new flag PROCESSED-LOG: log
  expression, limma-trend); CLC Genomics export with RPKM / TPM and annotation columns (GSE249477: only the "Total counts" columns);
  sample names matched through the value after ":" ("Library name: ..."), text in [ ], the title before "," and FE file names
  (GSE318816, GSE352256, GSE85426, GSE249477); empty first header name (GSE174409); Excel files in the format note (GSE180081,
  GSE221911); a platform annotation file inside the RAW.tar (GSE20686). GSE39400 moves to batch 2: two different people on each
  two-colour array ("each individual sample in a single channel"), so a separate-channel analysis is needed. Run 2 redoes 13 records
  (`tierA1/REDO`).
- 2026-12-30, Tier A batch 1, run 2: 6 of 13 done (GSE174409, GSE318816, GSE33000, GSE352256, GSE44770, GSE85426). Slot 0 pushed
  nothing (its 3 records keep the run-1 files); the runner now pushes each record as soon as it is done. Fixed: GSE85426's
  "raw_data" is gProcessedSignal on a log scale (negative values); it had been logged again (values 0-2.8, the sex genes flattened,
  62 sex "mismatches"). Rule: a table with negative values or a maximum below 30 is on a log scale (flag PROCESSED-LOG). Rows with
  missing values are dropped (GSE249477, GSE140829); ".AVG_Signal" is removed before name matching (GSE34198). GSE180081 (Excel with
  title rows; UNC, RPKM only) moves to batch 2. Run 3 redoes 7 records.
- Review items for P3.6 (no automatic removal, protocol 8.2): GSE63060 53 of 326 sex mismatches with values identical to GEO
  (r = 1), so the labels or the arrays themselves; GSE124326 55 of 480 correlation outliers; GSE63061 25; GSE69683 14; GSE19738 9 of
  132 sex mismatches; GSE33000 10 of 624.
- 2026-12-30, Tier A batch 1, run 3: 5 of 7 done (GSE158699 as PROCESSED-LOG, GSE20686, GSE249477, GSE34198, GSE85426). Slot 0
  pushed record by record this time. GSE140829: the chip barcode is a comma-separated part of the GEO title; matching on unique
  tokens (at least 6 characters) added; run 4 redoes it (slot 1 only). GSE221911 moves to batch 2 (count columns IN### have no link
  in GEO). Status table: `P3_tierA1_status.tsv` (`P3_status.py`). Batch 1: 36 done, 1 to redo, 2 to batch 2 (plus GSE39400).
- **Decision for the supervisor (data integrity), GSE85426** (INCL, AD-C whole blood, 90 v 90): with the corrected values, XIST
  and the Y genes split the samples cleanly (XIST v RPS4Y1 r = -0.87), but 58 of 180 GEO sex labels disagree. GEO has no per-sample
  data tables, so the only link from arrays to labels is the file name in each GEO record; if the sex labels are wrong, the
  diagnosis labels may be wrong too. Proposal: no D role; sensitivity analysis only, unless the authors confirm the mapping.
  GSE63060 (53 of 326, AddNeuroMed batch 1) is a milder case of the same question.
- 2026-12-30, Tier A batch 1 complete: 37 records (GSE140829: 587 of 587 matched, 3 sex mismatches).
- Tier A batch 2 (`P3_tierA2.tsv`, 9 records). Findings while preparing it: GSE297551 is DART-seq (m6A assay; EXCL HX09);
  GSE97474 holds miRNA counts (its cell is now miRNA); the expression part of GSE87650 is GSE86434; GSE140841 and GSE307931 have
  per-sample kallisto files (tximport, no FASTQ needed); GSE68559 has cufflinks FPKM and SOLiD reads (salmon cannot read
  colour space); E-MTAB-12751 has only a processed matrix (whole blood = samples without a cell type); MSBB (GSE84422) has the
  two frontal regions on U133A and U133B only (113 arrays each), each platform normalised on its own. New code: ArrayExpress
  download with a GEO-like series matrix built from the SDRF (`P3_fetch_ae.py`), GSM-subset download, kallisto (tximport with the
  Ensembl 112 transcript-gene map), processed method, sample filter.
- Batch 3 (FASTQ, salmon): PRJNA949611 (INCL; 138 paired-end runs, 327 GB), GSE102556 and GSE248417 (UNC), GSE328687 if its Excel
  file holds no counts. Hand items: GSE39400 (separate channels), GSE180081, GSE221911, GSE241957 (NanoString), GSE198048
  (normalised matrix only), GSE68559 (FPKM).
- 2026-12-30, Tier A batch 2, run 1: 4 of 9 done (GSE84422 U133A and U133B, 113 arrays each; GSE140841; GSE328687, see below).
  The MSBB values in GEO are RMA per region, then corrected for sex, PMI, pH and race by regression, which explains the lower
  correlation with our plain RMA (median r 0.73 and 0.57); sex mismatches 3 and 4 of 113. Fixes: comment and blank lines before a
  header, field counts that keep empty trailing fields, rows with another field count dropped before fread (GSE86434), quoted
  numbers (E-MTAB-12751), a named id column first (PROBE_ID, ID_REF ...), "_count" columns of exports that also hold TPM
  (GSE328687), kallisto files without "abundance" in the name (GSE307931), CEL columns named by file order (E-MTAB-5279), neqc
  fallback (FLAG NEQC-FAILED). GSE86434 holds whole blood and sorted cells: filter on cell type WB. Note: the stage-2 count of
  GSE87650 (99 v 168) may come mostly from its methylation samples; the expression cell counts are to be re-checked in P3.6.
- 2026-12-30, Tier A batch 2, run 2: 3 more done.
  GSE86434: whole blood 69 of 251 samples (cell type WB), values identical to GEO (r 1), 0 sex mismatches; neqc failed on this
  file (FLAG NEQC-FAILED, log2 + quantile). E-MTAB-5279: 89 arrays, 4 sex mismatches. GSE328687: 120 "_count" columns, all
  matched; FLAG NOT-INTEGER (the vendor's "read count" matrix holds non-integer values, probably expected counts): review in P3.6
  before voom; no sex in the metadata (predicted 32 F / 88 M); repeated samples per person (Day 1 / Day 6), a covariate for P3.8.
  GSE307931: the per-sample files are TPM (data processing: kallisto, "TPM data for every sample"), not counts: moved to batch 3
  (FASTQ -> salmon). E-MTAB-12751: the processed matrix names its columns 1..1393; column k is matched to SDRF "Sample k"
  (an assumption that the sex check tests). E-MTAB-5278: EBI refused the connections again (all retries): longer back-off.
  Redo: E-MTAB-5278, E-MTAB-12751.
- 2026-12-31, Tier A batch 2, run 3: E-MTAB-12751 done: whole blood 175 of 1393 samples; the numbered-column assumption holds
  (sex mismatches 2 of 174); 3 correlation outliers (flag only). E-MTAB-5278: the CEL files came through after many EBI
  refusals (80 retries), RMA ran on 234 arrays, then the run stopped because donor DD3056 has two arrays (A1994-008, A1994-013).
  Fix: an ArrayExpress source with more than one array gives one pseudo sample per array ("<source>_<array>") and every sample
  carries a "donor: <source>" field; the replicate is kept for now and de-duplicated in P3.6. Redo: E-MTAB-5278 (slot 2).
- 2026-12-31, Tier A batch 2, run 4: E-MTAB-5278 stopped again: one CEL file (A1994-050) refused by EBI after all retries.
  Fix: files that fail go to a second pass at the end, https and ftp:// in turn; up to 5% missing files are allowed with FLAG
  MISSING-FILES (the arrays are left out, not replaced). Redo: E-MTAB-5278.
- 2026-12-31, batch 3 set up (FASTQ -> salmon). Work table `P3_fastq_samples.tsv` (`P3_fastq_build.py`, ENA file reports):
  PRJNA949611 138 samples (327 GB; metadata from its BioSamples in `meta/PRJNA949611_series_matrix.txt.gz`), GSE102556 DLPFC
  (BA8/9) 48 samples (268 GB; the NAc samples are secondary and wait for Tier B; the other regions are not used), GSE248417 98
  (520 GB), GSE307931 164 (470 GB); 448 samples, 1.59 TB, 14.9 G read pairs, all paired-end. Fixed choices (protocol 11, logged
  here): salmon 1.10 selective alignment, index of Ensembl 112 cDNA + ncRNA, k 31, no decoy sequences, library type detected
  (-l A); all runs of a sample quantified together; FASTQ md5 checked against ENA; SRA open-data bucket + fasterq-dump if ENA
  fails; gene counts with tximport (Ensembl 112 GTF, countsFromAbundance "no"), as for the kallisto records.
  Kaggle: `run_fastq.sh` on 19 notebooks (split by size: 82–85 GB per slot), then one gather notebook (`P3_tierA3.tsv`, method
  salmon). Array and table roles now run one record per CPU (JOBS = nproc).
- 2026-12-31, batch 3, start: the conda salmon (1.10) crashed on Kaggle with a segmentation fault already at "salmon --version",
  so every slot stopped at the index step (no sample processed). Fix in `run_fastq.sh`: a finite stack limit if it is
  "unlimited", a smoke test (version, small index and quant with 4 threads), and if the conda salmon still fails, the official
  salmon 1.10.0 Linux binary from the COMBINE-lab GitHub release (hash kept). The salmon used is written to each slot log.
- 2026-12-31, batch 3, round 1 (19 slots, about 9.5 hours): 155 of 448 samples finished and uploaded. Too slow: in slot 0 salmon
  ran only about half of the time and waited for downloads the rest (about 1 hour per sample from ENA, or SRA + fasterq-dump).
  salmon itself: 1–2.5 M read pairs per minute on the 4 Kaggle CPUs (slower while fasterq-dump ran). The conda salmon crashed
  again; the official 1.10.0 binary worked. Mapping rates in the first samples 45–60% (stranded total RNA, library ISF): to be
  read in P3.6. Changes for round 2 (`run_fastq.sh`): downloads with aria2c (8 connections per file), 3 samples downloading
  ahead, fasterq-dump with 2 threads, upload after every sample, a clean stop at 11.3 hours, no bare "wait" at the end (it
  waited for the log's tee); round 2 (`fastq/ROUND`) splits only the 293 samples that round 1 did not finish (8.0 G read
  pairs, 801 GB) over the same 19 slots, in new tars (salmon_fastq_r2_*); the gather reads the tars of both rounds.
- 2027-01-01, batch 3, round 1 final (the 19 slots ran to the 12-hour limit): 225 of 448 samples uploaded (5 to 20 per slot;
  uploads were every 5 samples, so up to 4 finished samples per slot were lost at the stop). Slots whose samples all came from
  ENA finished 20 (salmon-bound, about 1.2 M read pairs per minute); slots with many SRA + fasterq-dump fallbacks finished 10.
  Source of the 225: ENA 165, SRA 60. Left for round 2: 223 samples (PRJNA949611 118, GSE307931 97, GSE102556 4, GSE248417 4;
  5.65 G read pairs, 559 GB), about 12 per slot. Round 2 also logs why an ENA download fails (aria2c exit code or md5), uses 4
  connections per EBI file (EBI refuses connections when loaded) and 8 for the SRA bucket.
- 2027-01-01, E-MTAB-5278 (run 5): stopped at the file list: https refused once, and the ftp:// fallback returned an FTP LIST,
  which the HTML parser did not read ("NO SDRF"). `P3_fetch_ae.py` now reads both formats. Redo: E-MTAB-5278.
- 2027-01-01, P3.7 Tier B batch 1 set up (`P3_tierB_build.py` -> `P3_tierB1.tsv`): 148 rows from 103 of the 118 Tier B
  records, one row per analysis cell ("<record>__<cell>") when a record holds several tissues or cell types, so that RMA, neqc
  and quantile normalisation and the sample checks run within one cell. The samples of a cell are the GSMs whose stage-2 sample
  field (tissue first, then title, characteristics, compartment: the first that separates the cells) matches the cell's tissue:
  `tierB1/cells/<id>.txt`, used before normalisation (`P3_preprocess.R`, filter "gsmfile="). Methods: RMA 43, author counts 42,
  neqc 20, series-matrix values 14 (targeted arrays such as Toray 3D-Gene and TaqMan: FLAG PROCESSED), per-sample count files 9
  (new reader: htseq-count, featureCounts, RSEM expected counts, STAR ReadsPerGene with the strand read from the counts),
  Agilent 6, raw tables 3, processed matrices 3, inspection only 8. Not in this batch: 6 mRNA FASTQ records (GSE104704,
  GSE113524, GSE185101, GSE218203, GSE222007, GSE243743: salmon after round 2), 6 small-RNA FASTQ records (GSE136243,
  GSE231922, GSE248422, GSE329249, GSE46579, E-MTAB-11103: a small-RNA pipeline is needed, protocol 8.1 is flexible here),
  E-MTAB-6667 (CEDAR, 2967 Illumina idat files: needs the HT-12 v4 BGX manifest), E-TABM-305 (1240 per-sample Illumina csv
  files) and GSE148822 (counts of FANS-sorted nuclei only: tier C). Items for P3.6: GSE5281 arrays are laser-captured layer III
  pyramidal neurons (tier C rather than bulk?); GSE264648 "counts_all_celltype" (sorted cell types? regions to split);
  GSE159541 holds one pooled tissue ("temporal and inferior parietal cortex") for its two cells: one row.
  Checked in the session on a real record: GSE261050__CING (45 of 101 samples, 0 sex mismatches).
- 2027-01-01, FASTQ round 2: 220 of 223 samples done (ENA 218, SRA 3; the first https try failed for some files and a later
  try worked); GSE307931 GSM9234268 salmon failed, GSM9234134 and GSM9234193 not reported. In all 445 of 448 done.
  Round 3 (`fastq/ROUND` = 3, the same 19 notebooks): the 3 left and three Tier B mRNA records added to `P3_fastq_samples.tsv`
  (GSE104704 temporal cortex 30, GSE113524 olfactory bulb 39, GSE243743 neutrophils 94): 166 samples, 116 GB, 2.4 G reads.
  Not added: GSE185101 (its BioProject PRJNA767654 holds colon-cell ncRNA-seq, CD66a+ and CD44+, not the PBMC of the stage-2
  cell: metadata to re-check in P3.6), GSE218203 (BRAINcode titles MCPY / SNDA / TCPY: laser-captured neuron types, tier C),
  GSE222007 (2.3 TB, 19 G read pairs for 40 samples, about 250 notebook-hours: its deposited normalised matrix will be used
  with FLAG FPKM-ONLY; decision for the supervisor). The gather role is now `salmon` (`P3_salmon.tsv`: 4 Tier A and 3 Tier B
  records; notebook `hs3_salmon_gather.ipynb`).
- 2027-01-01, E-MTAB-5278 run 6: all 234 CEL files downloaded and RMA ran; the run stopped in the PCA because no feature was
  finite in every sample. The mapping of arrays to samples is right (checked); most likely one unreadable array. Now an array
  with > 50% non-finite values is left out with FLAG UNREADABLE-ARRAY (technical reason, protocol 8.2), and the log counts the
  complete features. Redo: E-MTAB-5278.
- 2027-01-01, Tier B batch 1, run 1: one row done (GSE120584, 1601 sera, series-matrix values) in 20 minutes, then nothing was
  pushed for 3.5 hours: the four GSE97810 rows (1068 arrays in one file) ran at the same time and each rebuilt the series-matrix
  value table (18415 x 1068) by melt + dcast for the comparison check. Fix: the value table is read wide as deposited and only for
  the selected samples; the prefix fallback of the column matching no longer recomputes the titles per column and logs 3
  examples; a GSE97810 cell now takes under a minute in the session test. JOBS 4. `tierB1/REDO`: the other 147 rows.
- 2027-01-01, hand items 1 (`P3_hand1.tsv`, notebook `hs3_hand1.ipynb`): GSE39400 (one GSM per channel, two people per array,
  no link from the feature files to the GSMs: the deposited channel values, FLAG PROCESSED), GSE180081 (the Excel "RPKMs" file
  also holds raw Helicos counts "<id>(raw)": counts used), GSE221911 (raw read counts; columns IN<n> = GEO title <n>), GSE198048
  (normalised log matrix only; columns <n> = Sample_<n>), GSE68559 (per-sample FPKM: log2(x + 1), FLAG FPKM-ONLY), and the
  E-MTAB-5278 redo. New in `P3_preprocess.R`: Excel title rows skipped, numbered columns matched to numbered titles, raw-count
  columns "(raw)", per-sample FPKM files. GSE241957 (NanoString PanCancer Immune panel) is not pre-processed: a targeted panel
  has a supporting role only (protocol 6.1). GSE222007: its files are single-cell (sample file type), so tier C, not bulk.
- 2027-01-01, FASTQ round 3: 163 of 164 done; in all 610 of 611 samples quantified (GSE243743 GSM7795102: salmon failed).
  Mapping rate (median, min): PRJNA949611 84.5, 79.5; GSE102556 56.7, 41.5; GSE307931 52.1, 29.4; GSE248417 50.9, 36.9;
  GSE104704 54.7; GSE113524 41.1; GSE243743 15.8. GSE243743 is Smart-seq2 with 2 x 38 bp reads (NextSeq 500; the authors used
  fastp and salmon 1.7): k 31 leaves few k-mers in 38 bp reads. Proposal: re-quantify GSE243743 with a k 19 index (salmon
  guidance for short reads), logged as a fixed choice for reads < 50 bp; until then its gene counts carry the low mapping rate.
  The other low rates (45–57%) are stranded total-RNA libraries (intronic reads): read in P3.6.
- 2027-01-01, Tier B batch 1, run 2: 11 rows done and 4 inspected by 13:01, then nothing for 2 hours: the three GSE131617 rows
  (Affymetrix Human Exon 1.0 ST, 142 arrays each) ran RMA at the same time. Fix: rows in `tierB1/HEAVY` run one at a time (flock
  in `run_stage3.sh`). GSE132607 (PrimeView) stopped: no oligo annotation package; now RMA with affy and the CDF package (FLAG
  AFFY-CDF). The remaining 133 rows (`tierB1/REDO`) are split over 10 notebooks (`hs3_tierB1_slot0..9`).
- 2027-01-01, Tier B batch 1, run 3 (10 slots) and hand items 1: Tier B1 63 done, 7 inspected; hand1 4 of 6 done (GSE39400,
  GSE180081, GSE221911, GSE198048); salmon gather 7 of 7 done. Slots 0 and 7 did not run and slots 2 and 6 stopped at 16:14 UTC
  (no error in the logs: memory or disk is likely; the exon-array row GSE131617__EC ran in slot 6). Fixes for run 4:
  - Bioconductor packages are installed one process at a time (a lock): parallel installs of one package failed
    (GSE48350__FC, GSE132607); `bioconductor-affy` is now in the environment (the CDF route for PrimeView).
  - HEAVY rows run alone (exclusive lock; the other rows take a shared lock).
  - With a REDO list, the listed rows are split evenly over the slots.
  - Unreadable (truncated) CEL files are left out with FLAG UNREADABLE-ARRAY (E-MTAB-5278 run 7); samples with no counts
    likewise (GSE311885).
  - ArrayExpress file regexes are matched against file names, not paths (E-MTAB-5621, E-MTAB-2325).
  - Quoted featureCounts comment lines are skipped; BAM paths and suffixes are stripped from column names (GSE223043: 140 of
    140 matched through the series-matrix description, 0 sex mismatches; checked in the session).
  - A title that is the column name plus a suffix is matched (GSE171936: "<chip>_<pos>_Nonsmoker").
  - Per-sample files: genotype / coverage files are skipped; Cufflinks isoform FPKM is summed per gene (GSE68559; checked in
    the session on 3 samples).
  - One file per tissue: GSE215789 serum and GSE354056 TC took the other tissue's file; the build now swaps the tissue word.
    GSE354056 is small-RNA counts (counts, not neqc).
  - LATER: E-MTAB-6094 (Agilent files of two sizes), GSE266459 (bigWig only), GSE260461 (10x single-cell files: tier C).
  - Held for hand mapping (column names not in GEO): GSE181520 (Sample_<n>, 8 regions), GSE159541 (A<n>_BH), GSE345053
    (<id>_L001 BAM names), GSE276898 (Excel), GSE62699 (series matrix with < 50 complete rows).
- 2027-01-01, GSE243743 re-quantified with a k 19 index (`FQ_K=19 FQ_RECORDS=GSE243743`, notebooks `hs3_fastq_k19_slot0..3`;
  tars `salmon_fastq_k19_*`, used in place of the k 31 files by the gather, FLAG SHORT-READ-INDEX). Fixed choice, recorded for
  the SAP: reads shorter than 50 bp are quantified with k 19.
