# PRJNA873087: disease, nicotine and reversal genes (plan of the supervisor, 2026-11-28)

The plan of Dr. Asadollahi: `supervisor_plan_2026-11-28.pdf`. Mouse prefrontal cortex, 11 months, PS1/PS2 conditional double knockout
(DKO) and wild type (WT), nicotine (N) or water (B) in the drinking water. Counts: STAR + featureCounts of the nicotine stage
(`03_nicotine/results/counts/PRJNA873087_PFC_*`).

| Group | Runs | Sex (from the data) |
|---|---|---|
| WT-Water | SRR21187848-851 | 4 male |
| WT-Nicotine | SRR21187852-855 | 4 female |
| DKO-Water | SRR21187841-844 | 4 male |
| DKO-Nicotine | SRR21187845-847 | 2 male, 1 female (DKO-N-3) |

Steps of the plan (all done by `run_reversal.R`; STRING by `string_network.py`):
- Lists A (DKO-Water vs WT-Water), B (DKO-Nicotine vs DKO-Water), C (WT-Nicotine vs WT-Water): padj < 0.05 and |log2FC| > 0.5.
- B reversal genes (cases 1-4); C the WT response of the List B genes; D interaction (15 samples); E one table; F three groups;
  G GO BP, KEGG, Reactome, STRING network and hub genes.

Additions agreed on 2026-11-28 (the outputs of the plan are unchanged):
- one DESeq2 model of all 15 samples (~ group, 4 levels) for A, B and C; log2FC shrunk with apeglm for the |log2FC| > 0.5 rule
  (the unshrunk MLE value is reported beside it);
- the DKO-Water group is the case in A and the control in B, so chance highs or lows of these 4 samples look like reversal:
  leave-one-out over the 4 DKO-Water samples, and a direction test (opposite directions among disease genes v other genes);
- flags: genes on chromosome X/Y (List C and the interaction: nicotine = females, water = males in WT) and circadian /
  glucocorticoid genes (both nicotine groups differ in clock genes: time of sampling);
- sensitivity: interaction with sex in the model; List B without DKO-N-3;
- GSEA on all genes (A, B, C, interaction), pathway-level reversal, and the pathways named in the plan.

Kaggle: one notebook (CPU, Internet on, no input dataset), cell 1 of `03_nicotine/KAGGLE_STEPS.md`, cell 2:
`!ROLE=reversal bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh`
Outputs in `results/`: `PRJNA873087_reversal.xlsx` (all lists and tables, sheet Guide), full tables (`*.tsv.gz`), `summary.tsv`,
`figures/`, STRING files for Cytoscape (`string_edges_*.tsv`, `string_nodes_*.tsv`).
