# Check of the 105 samples counted in round 1 (2026-11-19, before round 2)

Done in the session on the pushed files only (no download). Per-sample values: `check_round1_samples.tsv`.

Result: **no sample needs to be counted again.**

- Files: every sample has qc.json, featurecounts.tsv.gz, salmon_gene.tsv.gz and fastp.json; no empty or unreadable table, no missing value.
- Identity: run, sample name, comparison and layout (paired / single) agree with the design sheet and runs.tsv for all 105.
- Gene tables: 57,186 genes in every featureCounts table (the Ensembl 112 GTF), 52,889 in every salmon table; the featureCounts table sums to the assigned count of its own summary in every sample.
- fastp kept 94.8-100 % of the reads.
- Mapping: salmon 75.5-94.3 %, STAR uniquely mapped 85.2-93.2 %, featureCounts assigned 70.1-82.4 %. About 15,000-17,600 genes with at least 10 reads per sample.
- Library type, detected by salmon and used for featureCounts: stranded (SR / ISR, -s 2) in PRJDB17923, smokingMouse and PRJNA873087; unstranded (IU, -s 0) in PRJNA1533848 and PRJNA342656. Same within every project.
- The two counting methods agree: Spearman correlation of salmon and featureCounts gene counts 0.936-0.960 (median 0.956) in each sample.
- Sex from the data (Xist v Ddx3y, Eif2s3y, Kdm5d, Uty):
  - PRJDB17923: all 12 agree with the sex in the sample names (3 males + 3 females per group), a check of the sample labels.
  - smokingMouse: all 46 female, as stated.
  - PRJNA873087 WT: nicotine 4 female, water 4 male (the sex-group confounding found in the earlier work is confirmed).
    DKO: nicotine 1 female + 2 male, water 4 male.
  - PRJNA342656 and PRJNA1533848: male. One animal of PRJNA1533848 (NW4, nicotine withdrawal) carries Y-gene reads and a
    moderate Xist level in both of its tissues (HIP and PFC), so it is "unclear" by the rule; the two tissues agree, which points to
    the animal and not to the processing. To be shown in the QC report for a decision.
