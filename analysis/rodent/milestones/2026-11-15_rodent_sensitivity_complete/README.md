# Rodent arm, state after the run of 2026-11-14 (commit adcc39e): all stages of the rodent arm

A frozen copy of the figures (`figures/`, open `figures/README.md`) and of the result tables (`tables/`) of that run.
The final report of the rodent arm (`reports/ND-AD_Rodent_Report_2026-11-15_FA.pdf`) reads every number from this folder.

New in this run:
- Two primary nicotine cells of the Genome Sequence Archive, quantified from FASTQ: CRA007157__c1 (rat nucleus accumbens, nicotine v
  saline self-administration, 7 v 7) and PRJCA024389__c1 (rat PVN, 6 v 6). 306 differential-expression analyses in all.
  PRJCA024389__c1 has 46 % of its genes at BH < 0.05 (dose and duration not reported); it is kept and named as a caution.
- Sensitivity analyses (C13: `tables/C13_sensitivity_summary.tsv`, `C13_sensitivity_pairs.tsv`, `C13_sensitivity_loso.tsv`,
  `C13_sensitivity_cells.tsv`; figure 17). Outcome: no pair reaches 10 shared genes in any variant or level (largest 5; 1 without
  the strain-dependent genes); with one study left out the sign of rho changes in 33 of 79 pairs.
- H1, rat whole brain, chronic nicotine x ICV-STZ (level 3): rho +0.355 with 5 nicotine and 2 ICV-STZ studies, permutation
  p 0.005, BH 0.045. Stable when any nicotine study is left out (+0.31 to +0.36); +0.12 or +0.47 when one of the two ICV-STZ studies
  is left out. No shared gene; not replicated in the replication test (C8d).
- miRNA layer as in `../2026-11-14_rodent_mirna_layer/` (logs of C11-C13 are in `tables/`).
Not analysed: 88 primary AD-model cells (FASTQ only; postponed by the researcher's decision), 8 miRNA cells without a processed table.
