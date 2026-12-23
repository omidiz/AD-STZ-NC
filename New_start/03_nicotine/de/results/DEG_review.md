# Nicotine side: review of the DEG results (2026-11-19)

Source: DEG_report.md, DEG_lists.xlsx (Kaggle run of 2026-11-19, R 4.3.3, DESeq2 1.42.0, edgeR 4.0.16, limma 3.58.1). DEG = FDR < 0.05.

1. Nicotine in wild-type mice (main analyses): almost no DEG.
   HIP: CPP 0; withdrawal 0 (salmon: 2). PFC: CPP 2 (mt-Nd3, Tmem47; 1-2 of 4 methods); withdrawal 0 (salmon + DESeq2: 5);
   PRJDB17923 mPFC 18 d: 3 (Fos, Arl4d, Tiparp: immediate-early genes, as expected when tissue is taken 65 min after the last dose);
   smokingMouse nicotine 0 (also with all samples); smokingMouse smoking 0 (salmon + DESeq2: 1).
2. PRJNA873087 WT (PFC): 132 DEG (34 in all four methods), but not interpretable as a nicotine effect:
   - 9 of them are sex-chromosome genes (Xist, Ddx3y, Eif2s3y, Kdm5d, Uty, Kdm5c, Kdm6a, Ddx3x, Eif2s3x): sex equals group;
   - clock genes are higher in the nicotine group (Dbp, Per2, Per3, Ciart, Tef, Bhlhe41, Nr1d2) and Tsc22d3 (glucocorticoid-induced),
     which points to the two groups being killed at different times of day.
3. PRJNA873087 DKO (PFC, nicotine within a cDKO background): 58 DEG with DESeq2 (1 in all four methods); again clock genes
   (Dbp, Per1, Per3, Ciart, Bhlhe41): the same time-of-day difference between the groups of this study.
4. PRJNA342656 (APP/PS1 HIP, age in the model): 36 DEG with DESeq2, 2 with limma-voom; 1 gene in all four methods (Plin4, up).
   Down in the nicotine group: immediate-early genes (Fos, Egr2, Npas4, Arc, Junb, Nr4a1); up: Fkbp5, Tsc22d3. The 3 v 3 per-age
   analyses give 53-87 DEG with DESeq2 but 1-11 with limma-voom: with 3 animals per group DESeq2 is the less conservative method.
5. Agreement of the methods: log2 fold changes correlate 0.95-0.99 between DESeq2 and limma-voom on the same counts and 0.88-0.96 between
   STAR and salmon counts; the disagreement is in which genes pass FDR < 0.05, not in the direction of the changes.

Reading: in the wild-type hippocampus and prefrontal cortex the public nicotine data show no robust single-study DEG; the few DEG found
are immediate-early genes (time since the last dose) or follow sex and time-of-day differences between groups. Single studies with 5-12
animals per group are underpowered for small effects; the next planned step (signatures: combining the studies of one tissue) tests
whether consistent small changes add up across studies.

## FDR 0.05 v 0.10 (researcher's question of 2026-11-19)

No fold-change filter was used at any point (DEG = adjusted p only). Raising the threshold from FDR 0.05 to 0.10 changes nothing in the
nine wild-type nicotine analyses (STAR + DESeq2: 0, 0, 2, 0, 3, 0, 0 stay 0, 0, 2, 0, 3, 0, 0; same in the other three methods);
it changes only the three analyses whose DEG follow sex, time of day or age (PRJNA873087 WT 132 -> 200, DKO 58 -> 96, APP/PS1 36 -> 75).
The raw p-value distributions show why: in the hippocampus, smokingMouse and PRJDB17923 fewer genes have p < 0.05 than chance alone
gives; in PRJNA1533848 PFC there is a small excess at p < 0.001 (31 and 51 genes v 17 expected), which reaches FDR < 0.2 for 8-9 genes.
