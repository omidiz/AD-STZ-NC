# Nicotine stage: quality control of the counted samples

Samples in the design: 128; counted: 128; not counted yet: 0.

Flags (nothing is removed; thresholds fixed before any count was seen): LOWMAP (STAR unique < 60 % or salmon < 50 %), LOWASSIGN (featureCounts assigned < 40 %), LOWLIB (< 5 million assigned), SEXCHECK (sex from the data differs from the design), OUTLIER (median correlation below median - 4 MAD of its comparison), METHODDIFF (salmon v featureCounts rho < 0.9).

## Per comparison

| Comparison | Counted (treated v control) | Median STAR unique % | Median assigned % | Median salmon % | Sex from the data | Flagged samples |
|---|---|---|---|---|---|---|
| PRJDB17923_mPFC_18d | 6 v 6 | 91.0 | 77.4 | 93.5 | male 6, female 6 | D1_Female_18days_Nicotine (OUTLIER), C3_Male_18days_Saline (OUTLIER), D3_Female_18days_Saline (OUTLIER) |
| PRJNA1175674_FCX_nicotine | 12 v 11 | 89.8 | 76.1 | 90.3 | female 23 | 4053 (OUTLIER), 4060 (OUTLIER), 4063 (OUTLIER) |
| PRJNA1175674_FCX_smoking | 12 v 12 | 90.8 | 78.7 | 90.7 | female 24 | FE1P3 (OUTLIER), FE3P2 (OUTLIER), FC2P4 (OUTLIER) |
| PRJNA1533848_HIP_CPP | 5 v 5 | 93.0 | 78.5 | 87.5 | male 10 | N4_HIP (OUTLIER) |
| PRJNA1533848_HIP_withdrawal | 5 v 6 | 93.3 | 78.8 | 87.6 | male 10, unclear 1 | NW4_HIP (OUTLIER) |
| PRJNA1533848_PFC_CPP | 5 v 5 | 93.1 | 79.2 | 87.9 | male 10 | S5_PFC (OUTLIER) |
| PRJNA1533848_PFC_withdrawal | 5 v 6 | 93.0 | 78.2 | 87.1 | male 10, unclear 1 | - |
| PRJNA342656_HIP_APPPS1 | 6 v 6 | 92.7 | 76.3 | 81.7 | male 12 | 7M+Nic-1 (OUTLIER), 7M+Nic-2 (OUTLIER), 7M+Nic-3 (OUTLIER), 7M-1 (OUTLIER), 7M-3 (OUTLIER) |
| PRJNA873087_PFC_DKO | 3 v 4 | 92.3 | 80.9 | 89.0 | male 6, female 1 | - |
| PRJNA873087_PFC_WT | 4 v 4 | 93.2 | 80.7 | 90.0 | female 4, male 4 | - |

## Sex of the animals (from Xist and Y-chromosome genes) by group

| Comparison | Group | Sex from the data |
|---|---|---|
| PRJDB17923_mPFC_18d | treated | male 3, female 3 |
| PRJDB17923_mPFC_18d | control | male 3, female 3 |
| PRJNA1175674_FCX_nicotine | treated | female 12 |
| PRJNA1175674_FCX_nicotine | control | female 11 |
| PRJNA1175674_FCX_smoking | treated | female 12 |
| PRJNA1175674_FCX_smoking | control | female 12 |
| PRJNA1533848_HIP_CPP | treated | male 5 |
| PRJNA1533848_HIP_CPP | control | male 5 |
| PRJNA1533848_HIP_withdrawal | treated | male 4, unclear 1 |
| PRJNA1533848_HIP_withdrawal | control | male 6 |
| PRJNA1533848_PFC_CPP | treated | male 5 |
| PRJNA1533848_PFC_CPP | control | male 5 |
| PRJNA1533848_PFC_withdrawal | treated | male 4, unclear 1 |
| PRJNA1533848_PFC_withdrawal | control | male 6 |
| PRJNA342656_HIP_APPPS1 | treated | male 6 |
| PRJNA342656_HIP_APPPS1 | control | male 6 |
| PRJNA873087_PFC_DKO | treated | male 2, female 1 |
| PRJNA873087_PFC_DKO | control | male 4 |
| PRJNA873087_PFC_WT | treated | female 4 |
| PRJNA873087_PFC_WT | control | male 4 |

## smokingMouse: pregnancy by group

| Comparison | Group | Pregnancy |
|---|---|---|
| PRJNA1175674_FCX_nicotine | treated | 0 9, 1 3 |
| PRJNA1175674_FCX_nicotine | control | 0 8, 1 3 |
| PRJNA1175674_FCX_smoking | treated | 1 8, 0 4 |
| PRJNA1175674_FCX_smoking | control | 1 7, 0 5 |

## Figures

![mapping](figures/mapping_overview.png)

### PRJDB17923_mPFC_18d

![pca](figures/pca_PRJDB17923_mPFC_18d.png)

### PRJNA1175674_FCX_nicotine

![pca](figures/pca_PRJNA1175674_FCX_nicotine.png)

### PRJNA1175674_FCX_smoking

![pca](figures/pca_PRJNA1175674_FCX_smoking.png)

### PRJNA1533848_HIP_CPP

![pca](figures/pca_PRJNA1533848_HIP_CPP.png)

### PRJNA1533848_HIP_withdrawal

![pca](figures/pca_PRJNA1533848_HIP_withdrawal.png)

### PRJNA1533848_PFC_CPP

![pca](figures/pca_PRJNA1533848_PFC_CPP.png)

### PRJNA1533848_PFC_withdrawal

![pca](figures/pca_PRJNA1533848_PFC_withdrawal.png)

### PRJNA342656_HIP_APPPS1

![pca](figures/pca_PRJNA342656_HIP_APPPS1.png)

### PRJNA873087_PFC_DKO

![pca](figures/pca_PRJNA873087_PFC_DKO.png)

### PRJNA873087_PFC_WT

![pca](figures/pca_PRJNA873087_PFC_WT.png)


Per-sample values: qc_samples.tsv. Count tables: ../counts/.