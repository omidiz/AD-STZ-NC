# Nicotine stage: review of the quality-control report (2026-11-19), for the researcher's decision

All 128 samples counted; mapping is good in every sample (STAR unique 85-94 %, featureCounts assigned 70-82 %).
The OUTLIER rule (median correlation < median - 4 MAD of the comparison) flags 17 samples; they fall in three kinds.

1. smokingMouse (PRJNA1175674): our flags agree with the authors' own sample QC (colData of the smokingMouse package).
   | Sample | Experiment | Our median correlation | Our flag | Authors: retained after QC / after manual filtering |
   |---|---|---|---|---|
   | 4053 | nicotine, control | 0.953 | OUTLIER | no / no |
   | 4060 | nicotine, control | 0.948 | OUTLIER | no / no |
   | 4063 | nicotine, control | 0.951 | OUTLIER | no / no |
   | 4050 | nicotine, control | 0.975 | - | no / no |
   | 4067 | nicotine, treated | 0.978 | - | yes / no |
   | FE1P3 | smoking, treated | 0.958 | OUTLIER | no / no |
   | FE3P2 | smoking, treated | 0.874 | OUTLIER (strongest of all) | yes / no |
   | FC41 | smoking, control | 0.981 | - | yes / no |
   | FC2P4 | smoking, control | 0.973 | OUTLIER | yes / yes |
   Pregnancy (authors' colData): nicotine 3 of 12 treated and 3 of 11 controls pregnant; smoking 8 of 12 and 7 of 12.
   Sequencing flowcells (three) are unevenly spread over the groups (smoking: 8 of 12 treated v 5 of 12 controls on one flowcell).
2. PRJNA342656 (APP/PS1, 7 and 18 months): PC1 (87 % of the variance) separates the two ages; the 18-month libraries also map
   less to the transcriptome (salmon 74-77 % v 86-90 %), so age and sequencing batch go together. The five 7-month flags come from
   this split, not from single bad samples; 7M-2 lies between the two ages and is the one sample that stands apart.
3. PRJDB17923 (D1, C3, D3) and PRJNA1533848 (N4_HIP, NW4_HIP, S5_PFC): mild (median correlations 0.955-0.977, all samples of these
   comparisons above 0.95); no group or quality pattern.
Other: NW4 (PRJNA1533848) has Y-gene reads and some Xist in both tissues (sex "unclear"); PRJNA873087 WT: sex equals group (confirmed).

Proposals (not applied; the researcher decides):
  a. smokingMouse: leave out of the main analysis the five samples flagged both by us and by the authors (4053, 4060, 4063, FE1P3,
     FE3P2); keep FC2P4 (ours only, mild) and 4050, 4067, FC41 (authors only; normal in our data). All samples in a sensitivity analysis.
     Covariates: pregnancy and flowcell.
  b. PRJNA342656: keep all 12; age (= batch) as covariate, and each age also on its own.
  c. PRJDB17923, PRJNA1533848: keep all (mild flags); NW4 kept.
