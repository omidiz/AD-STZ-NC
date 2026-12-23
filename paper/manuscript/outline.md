# Manuscript outline (draft 0, 2026-11-21)

Status labels: **[now]** can be written today from finished work · **[later]** needs results not yet produced ·
**[decide]** needs a decision by the researcher.

## Working title [decide]

Option 1 (if the nicotine × AD comparison is the main result):
"Re-analysis of public RNA-seq data on chronic nicotine and Alzheimer's disease mouse models in the hippocampus and prefrontal cortex"

Option 2 (if the main message is the nicotine side):
"Chronic nicotine leaves little reproducible transcriptomic trace in the mouse hippocampus and prefrontal cortex: a uniform
re-analysis of public RNA-seq data"

The final title is chosen after the results; a title states the finding, not only the topic.

## Story in one sentence [later]

Placeholder: "Processed with one uniform pipeline, public mouse data show [strong / no] overlap between the transcriptomic effects of
chronic nicotine and those of AD models in the hippocampus and prefrontal cortex."

## Abstract (250 words, structured) [later]

Background · Methods · Results · Conclusions. Written last.

## 1. Introduction [later; notes now]

1. Smoking is a modifiable risk factor for dementia, yet nicotinic receptors support memory and nicotine has been tried for
   cognitive impairment ("nicotine paradox").
2. Tobacco smoke ≠ nicotine; rodent data separate the effect of nicotine.
3. Many transcriptomic studies of nicotine and of AD models exist, but they use different pipelines and are rarely compared;
   single small studies are underpowered.
4. Gap and aim: uniform re-processing from raw reads, same reference and methods for both conditions, two key regions
   (HIP for memory/AD, PFC for addiction/executive function), directional comparison.

## 2. Methods

2.1 Data search and selection [now] — databases, search dates and strings, three screening steps, eligibility (mouse; HIP/PFC;
    chronic, not acute, nicotine; control in the same study; raw reads available). PRISMA-style flow figure.
2.2 Datasets [now] — Table 1 (nicotine), Table 2 summary (AD models); the two "nicotine within an AD model" datasets analysed apart.
2.3 Read processing [now] — ENA download, fastp, salmon (decoy-aware index), STAR + featureCounts; GRCm39 / Ensembl 112; versions.
2.4 Sample quality control [now] — mapping rates, sex from data, outlier rule, PCA; QC decisions and the sensitivity analysis.
2.5 Differential expression [now] — filterByExpr, DESeq2 and limma-voom, covariates, FDR < 0.05 without fold-change threshold,
    primary and robustness combinations.
2.6 Cross-study signatures per tissue [later]
2.7 AD-model signatures [later]
2.8 Nicotine × AD comparison (gene level, pathway level, genome-wide concordance) [later]
2.9 Software, computing and reproducibility [now] — Kaggle, code in GitHub, versions.

## 3. Results

3.1 Datasets included [now] — numbers, Fig. 1 (flow) and Table 1.
3.2 Read quality and processing [now] — Fig. 2 (mapping, trimming), Supplementary QC.
3.3 Nicotine effects in single studies [now] — Fig. 3 (DEG counts, volcano plots), method agreement; confounded studies.
3.4 Cross-study nicotine signature [later]
3.5 AD-model signatures [later]
3.6 Overlap between nicotine and AD [later]

## 4. Discussion [later]

Main finding in context · why nicotine effects are small or hard to detect (sample size, regimen, time since last dose,
confounding of sex and time of day) · comparison with published nicotine transcriptomic studies · strengths (uniform pipeline,
two quantification and two DE methods) · limitations · what future experiments need (sample size, design).

## Back matter

Data and code availability [now] · Author contributions [decide] · Funding [decide] · Competing interests · References ·
Supplementary tables (all samples, all DEG lists, QC per sample).

## Figures and tables (plan)

| No | Content | Source | Status |
|---|---|---|---|
| Fig. 1 | Study flow: search → screening → datasets → pipeline | search counts, Table 1/2 | to draw |
| Fig. 2 | Processing QC: mapping rates, adapter trimming per project | `03_nicotine/results/qc/` | exists, to restyle |
| Fig. 3 | Nicotine DEG counts and volcano plots | `03_nicotine/de/results/figures/` | exists, to restyle |
| Fig. 4 | Nicotine × AD comparison | — | later |
| Table 1 | Nicotine datasets | `01_datasets/Table1_v7_*` | exists |
| Table 2 | AD-model datasets (summary) | `02_AD_models/Table2_*` | exists, to summarise |

## Open decisions for the researcher

1. Scope: only the new-start work (mouse HIP/PFC), or also the earlier broad rodent analysis (as an extension or supplement)?
2. Language of the manuscript (English assumed) and target journal.
3. Authors and their order; who is corresponding author (usually the supervisor).
4. When to involve the supervisor (outline first, or full draft).
