# Nicotine side: differentially expressed genes (DEG)

DEG = adjusted p < 0.05 (Benjamini-Hochberg). Primary result: STAR + featureCounts with DESeq2. Methods = in how many of the four combinations (STAR or salmon counts x DESeq2 or limma-voom) a gene is a DEG.

## DEG numbers, all four combinations

| Analysis | Set | n (treated v control) | Covariates | STAR+DESeq2 (up/down) | STAR+voom | salmon+DESeq2 | salmon+voom |
|---|---|---|---|---|---|---|---|
| HIP_CPP | main | 5 v 5 | - | 0 (0/0) | 0 (0/0) | 0 (0/0) | 0 (0/0) |
| HIP_withdrawal | main | 5 v 6 | - | 0 (0/0) | 0 (0/0) | 2 (2/0) | 2 (2/0) |
| PFC_CPP | main | 5 v 5 | - | 2 (0/2) | 0 (0/0) | 1 (0/1) | 0 (0/0) |
| PFC_withdrawal | main | 5 v 6 | - | 0 (0/0) | 0 (0/0) | 5 (1/4) | 0 (0/0) |
| mPFC_18d | main | 6 v 6 | sex | 3 (3/0) | 0 (0/0) | 3 (3/0) | 0 (0/0) |
| FCX_nicotine | main | 12 v 8 | pregnancy+flowcell | 0 (0/0) | 0 (0/0) | 0 (0/0) | 0 (0/0) |
| FCX_nicotine_all | sensitivity | 12 v 11 | pregnancy+flowcell | 0 (0/0) | 0 (0/0) | 0 (0/0) | 0 (0/0) |
| FCX_smoking | main | 10 v 12 | pregnancy+flowcell | 0 (0/0) | 0 (0/0) | 1 (1/0) | 0 (0/0) |
| FCX_smoking_all | sensitivity | 12 v 12 | pregnancy+flowcell | 0 (0/0) | 0 (0/0) | 0 (0/0) | 0 (0/0) |
| PFC_WT | main | 4 v 4 | - | 132 (76/56) | 66 (32/34) | 131 (77/54) | 39 (19/20) |
| PFC_DKO | apart: nicotine within an AD model | 3 v 4 | sex | 58 (36/22) | 12 (10/2) | 54 (34/20) | 4 (1/3) |
| HIP_APPPS1 | apart: nicotine within an AD model | 6 v 6 | age | 36 (22/14) | 2 (2/0) | 37 (25/12) | 1 (1/0) |
| HIP_APPPS1_7mo | apart: per age | 3 v 3 | - | 87 (41/46) | 1 (1/0) | 80 (41/39) | 1 (1/0) |
| HIP_APPPS1_18mo | apart: per age | 3 v 3 | - | 53 (31/22) | 8 (5/3) | 62 (40/22) | 11 (7/4) |
| HIP_APPPS1_no7M2 | apart: sensitivity | 6 v 5 | age | 56 (36/20) | 0 (0/0) | 54 (38/16) | 0 (0/0) |

## Stability across methods

| Analysis | Set | Tissue | Primary_DEG | In_all_4 | In_3plus | Any_method | rho_featurecounts+limma-voom | rho_salmon+DESeq2 | rho_salmon+limma-voom |
|---|---|---|---|---|---|---|---|---|---|
| HIP_CPP | main | HIP | 0 | 0 | 0 | 0 | 0.979 | 0.893 | 0.879 |
| HIP_withdrawal | main | HIP | 0 | 0 | 0 | 2 | 0.982 | 0.909 | 0.896 |
| PFC_CPP | main | PFC | 2 | 0 | 0 | 2 | 0.986 | 0.927 | 0.918 |
| PFC_withdrawal | main | PFC | 0 | 0 | 0 | 5 | 0.987 | 0.92 | 0.909 |
| mPFC_18d | main | PFC | 3 | 0 | 0 | 3 | 0.987 | 0.964 | 0.952 |
| FCX_nicotine | main | PFC | 0 | 0 | 0 | 0 | 0.974 | 0.948 | 0.93 |
| FCX_nicotine_all | sensitivity | PFC | 0 | 0 | 0 | 0 | 0.982 | 0.964 | 0.953 |
| FCX_smoking | main | PFC | 0 | 0 | 0 | 1 | 0.98 | 0.953 | 0.937 |
| FCX_smoking_all | sensitivity | PFC | 0 | 0 | 0 | 0 | 0.954 | 0.943 | 0.899 |
| PFC_WT | main | PFC | 132 | 34 | 57 | 155 | 0.985 | 0.949 | 0.939 |
| PFC_DKO | apart: nicotine within an AD model | PFC | 58 | 1 | 9 | 68 | 0.987 | 0.948 | 0.94 |
| HIP_APPPS1 | apart: nicotine within an AD model | HIP | 36 | 1 | 2 | 45 | 0.973 | 0.949 | 0.93 |
| HIP_APPPS1_7mo | apart: per age | HIP | 87 | 1 | 1 | 92 | 0.983 | 0.96 | 0.946 |
| HIP_APPPS1_18mo | apart: per age | HIP | 53 | 7 | 8 | 70 | 0.987 | 0.916 | 0.907 |
| HIP_APPPS1_no7M2 | apart: sensitivity | HIP | 56 | 0 | 0 | 68 | 0.969 | 0.922 | 0.9 |

rho = Spearman correlation of the log2 fold changes of the primary result with each other combination (genes in both).

## Top primary DEGs per analysis

**PFC_CPP:** mt-Nd3 (-0.53, 1/4), Tmem47 (-0.25, 2/4)

**mPFC_18d:** Fos (+0.48, 2/4), Arl4d (+0.36, 2/4), Tiparp (+0.36, 2/4)

**PFC_WT:** Xist (+9.66, 4/4), Ddx3y (-8.10, 4/4), Eif2s3y (-8.34, 4/4), Kdm5d (-7.84, 4/4), Eif2s3x (+0.58, 4/4), Serpinb6a (-2.38, 4/4), Gm28800 (-1.77, 4/4), Uty (-9.88, 4/4), Klf4 (+0.98, 4/4), Per2 (+0.63, 4/4), Opalin (-0.69, 4/4), Rprm (-0.42, 4/4), Slc2a1 (+0.43, 4/4), D430019H16Rik (+0.32, 4/4), Gabra2 (-1.04, 4/4)

**PFC_DKO:** 4833420G17Rik (+1.27, 4/4), Dbp (+0.53, 3/4), Atp1a3 (-0.28, 3/4), Ciart (+0.94, 3/4), Col1a1 (-0.81, 1/4), Cyp26b1 (-0.70, 3/4), Lrrk2 (-0.47, 2/4), mt-Rnr2 (+0.24, 3/4), Pxdn (+0.35, 3/4), Per3 (+0.50, 2/4), Ftx (+0.54, 3/4), Cdr1os (+0.47, 2/4), Nktr (+0.37, 2/4), Per1 (+0.44, 2/4), Bhlhe41 (+0.37, 3/4)

**HIP_APPPS1:** Plin4 (+2.18, 4/4), Hif3a (+1.54, 3/4), Gjb6 (+0.54, 2/4), Npas4 (-0.90, 2/4), 1700016P03Rik (-0.75, 1/4), Ezr (+0.34, 2/4), Fos (-1.19, 2/4), Xdh (+1.32, 2/4), Egr2 (-1.84, 2/4), Igfbpl1 (-2.20, 2/4), Fam110d (+1.34, 2/4), Tnc (-0.85, 2/4), Arap1 (-0.36, 2/4), Tekt4 (+1.50, 2/4), Galnt15 (+1.11, 2/4)

**HIP_APPPS1_7mo:** Plin4 (+3.01, 4/4), Egr2 (-3.18, 2/4), Egr1 (-1.36, 2/4), Fos (-1.71, 2/4), Xdh (+2.03, 2/4), Hif3a (+1.94, 2/4), Tekt4 (+2.10, 2/4), Arc (-1.16, 2/4), Agt (+1.38, 2/4), Lcn2 (+4.09, 2/4), Trib2 (-0.61, 2/4), Npas4 (-0.97, 2/4), 1700016P03Rik (-0.96, 1/4), Gm11827 (+4.00, 2/4), Tmem52 (+2.01, 2/4)

**HIP_APPPS1_18mo:** Rpl26 (-1.59, 4/4), Tmem181c-ps (+3.13, 4/4), Gm15772 (+1.03, 4/4), Scg5 (-0.84, 4/4), Plin4 (+1.33, 2/4), Tdg (+1.07, 2/4), P4ha3 (-0.93, 4/4), Trim12a (+5.04, 4/4), Dio2 (+0.70, 2/4), Fndc1 (+0.83, 2/4), Tsc22d3 (+0.64, 2/4), Gm36684 (+5.33, 4/4), Nxph3 (+0.80, 2/4), Bhlhe40 (+0.39, 2/4), AA465934 (+0.76, 3/4)

**HIP_APPPS1_no7M2:** Hif3a (+1.42, 2/4), Gjb6 (+0.50, 2/4), Plin4 (+2.06, 2/4), Npas4 (-0.91, 2/4), Ezr (+0.33, 2/4), 1700016P03Rik (-0.75, 1/4), Prodh (+0.25, 2/4), Mertk (+0.47, 2/4), Junb (-0.59, 2/4), Abcc4 (+0.45, 2/4), Htra1 (+0.36, 2/4), Tnc (-0.71, 2/4), Sdc4 (+0.37, 2/4), Fam110d (+1.20, 2/4), Lrrc8c (+0.34, 2/4)

## Figures

![DEG numbers](figures/deg_counts.png)

![HIP_CPP](figures/volcano_HIP_CPP.png)
![HIP_withdrawal](figures/volcano_HIP_withdrawal.png)
![PFC_CPP](figures/volcano_PFC_CPP.png)
![PFC_withdrawal](figures/volcano_PFC_withdrawal.png)
![mPFC_18d](figures/volcano_mPFC_18d.png)
![FCX_nicotine](figures/volcano_FCX_nicotine.png)
![FCX_nicotine_all](figures/volcano_FCX_nicotine_all.png)
![FCX_smoking](figures/volcano_FCX_smoking.png)
![FCX_smoking_all](figures/volcano_FCX_smoking_all.png)
![PFC_WT](figures/volcano_PFC_WT.png)
![PFC_DKO](figures/volcano_PFC_DKO.png)
![HIP_APPPS1](figures/volcano_HIP_APPPS1.png)
![HIP_APPPS1_7mo](figures/volcano_HIP_APPPS1_7mo.png)
![HIP_APPPS1_18mo](figures/volcano_HIP_APPPS1_18mo.png)
![HIP_APPPS1_no7M2](figures/volcano_HIP_APPPS1_no7M2.png)