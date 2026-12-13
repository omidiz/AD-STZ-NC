# Check against GEO2R (2026-12-13)

GEO2R run in the browser by the researcher: GSE6388, hippocampus, Nicotine (6) v Saline (6), default options. The table is
`GSE6388_hippocampus_GEO2R_top.table.tsv.gz`. It was compared with our limma table
(`results/micro/GSE6388__Nicotine_vs_Saline_hippocampus_.tsv.gz`).

| Check | Result |
|---|---|
| Probes | 12,488 in both tables, identical IDs |
| log2FC | Pearson r = 0.99982 |
| t statistic | r = 0.999995 |
| P value | r = 0.99996 |
| adjusted P | r = 0.99996 |
| Probes differing in log2FC by more than 0.01 | 6 of 12,488 |
| Top 20 probes | the same, in the same order |
| Significant probes | both one: 161866_at (Epha4) |
| Gene symbol | identical for 91 % of the probes; the rest are multi-gene or renamed symbols, e.g. GEO2R "Gm6158///Cnot1" v ours "Cnot1" |

The 6 differing probes are all very weakly expressed (mean log2 2.2-3.7). For values below 1 on the MAS5 scale, GEO2R keeps
log2 < 0 (it removes only values <= 0); we set them to 1 before log2. For probes with mean log2 expression above 5, the largest
difference in log2FC is 0.00005.
