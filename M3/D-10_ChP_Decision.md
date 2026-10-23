# D-10: Choroid plexus (ChP) tissue-composition contamination (recorded 2026-10-22)

**Status:** decided. The researcher delegated the final wording to the analyst after an external review.
**Nature:** a QC-based amendment made in M3. It was triggered by the M3 step-1 QC, in which the ChP marker pattern by group was already visible in GSE137782 and GSE281803. It was recorded **before any DE, meta-analysis or F1/F2 result**. This is stated openly in the SAP and in the OSF amendment.

## Rules

1. **ChP score (per sample).**
   - Formula: ChPScore_s = (1/|G_s|) · Σ_{g∈G_s} log2(CPM_gs + 1).
   - G = the fixed 10 markers: Ttr, Kl, Folr1, Kcnj13, Clic6, Sostdc1, Prlr, F5, Otx2, Slc4a5.
   - Rat/mouse genes are matched by Ensembl gene ID or symbol. Missing markers and the mapping method are reported per dataset.
   - The score is used only to compare samples **within** a dataset.

2. **Extended ChP gene set.**
   - Taken only from an **independent published ChP reference**, such as a ChP expression atlas or marker database. Source, version and orthology are recorded before DE.
   - It is **not** derived from correlations in our own datasets. Within-dataset correlation with the ChP score is descriptive only.

3. **GSE281803 (rat × STZ).**
   - Primary model: `~ batch + group`.
   - Pre-specified sensitivity analyses:
     - (a) `~ ChP_score + group`.
     - (b) the primary model after removing the extended ChP set.
     - (c) `~ batch + ChP_score + group`, reported as exploratory only, because residual df = 2.

4. **F1/F2 counting (all datasets).**
   - The 10 markers and the extended independent ChP set are tissue-composition genes, not hippocampal genes. They are **flagged** and **do not count as F1/F2 evidence in the primary analysis**.
   - A sensitivity analysis that includes them is reported.
   - This is not a complete solution: contamination effects outside these lists remain possible and are stated as a limitation.

5. **GSE137782 WT (mouse × STZ).**
   - It stays in Layer A, labelled **"High risk of tissue-composition confounding"**: both vehicle samples are ChP-rich and all three STZ samples are ChP-poor.
   - Its primary and sensitivity analyses are reported with this caveat.
   - An F1 sensitivity analysis **without this dataset** is mandatory.
   - The MAVS-KO arm (Layer B, different strain) is **not** a substitute for WT. If GSE137782 WT proves unsuitable, the mouse × STZ evidence gap is reported explicitly.

6. **Ttr > 500 CPM.**
   - This is a descriptive QC flag only. It is not a definition of contamination.
   - Contamination is judged from the joint pattern of the 10 markers.

7. **No sample is removed automatically** because of ChP signal.

8. **Datasets not yet quantified** (GSE47474, PRJNA1533848, Layer B): the same rules are applied without change after quantification. A pilot run (PRJNA1533848 N1_HIP) already shows Ttr = 2,408 CPM.

## Changes from the first proposal and why

- **Extended list from our own data (r ≥ 0.9) was replaced by an independent reference.**
  - Reason: with 6 to 9 samples, correlation can capture true STZ-responsive genes.
- **GSE281803 primary model changed from `~ ChP + group` to `~ batch + group`.**
  - Reason: batch is a design factor. The ChP score comes from the same expression data and could absorb part of a true effect. The ChP-adjusted model becomes a sensitivity analysis.
  - Kept from the first proposal: ChP genes do not count toward the primary F1/F2. This prevents dissection artefacts from producing false STZ × nicotine concordance, because the nicotine data are contaminated too.
- **The Ttr threshold was downgraded to a QC flag.**
