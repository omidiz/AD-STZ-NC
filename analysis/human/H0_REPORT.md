# Stage 1 (P0) report: feasibility of the human arm

Run date: 2026-12-23 (UTC). Only metadata were read. No expression data were downloaded and no statistical test was run.
Protocol: `protocol_ND-AD` v1.6, section 5.3 (two-level gate) and section 14 (phase P0).

## 1. What was done

| Script | Task | Outputs |
|---|---|---|
| `H0_feasibility.py` | Reads 1554 human GEO series and classifies every sample by tissue, smoking status and diagnosis. The series come from search streams A, B, C1, C2, D and H1, plus a sample-level search for smoking. | `H0_series`, `H0_cells`, `H0_fields`, `H0_gate_smoking.tsv`, `H0_gate_AD.tsv` and `H0_summary.txt` |
| `H0b_gwas_availability.py` | Queries the GWAS Catalog (API v2) for AD, nicotine dependence, smoking behaviour and other substance use disorders (SUD). | `H0b_gwas_studies.tsv` (215 studies) and `H0b_gwas_summary.txt` |
| `H0c_feasibility_matrix.py` | Gives each cohort a data kind (bulk, single-cell, small RNA, methylation, etc.) and a compartment (brain region or blood type), then applies the 5.3 gate. | `H0c_cohorts.tsv`, `H0c_matrix.tsv` and `H0c_platforms.tsv` |

Fixes made to H0 at this stage (each is marked "fix of 2026-12-23" in the code):

- **Second channel.** Two-colour arrays such as GSE33000 describe the sample in channel 2, so both channels are now read. Before this fix, GSE33000 (310 AD v 157 controls, DLPFC) was missed.
- **Diagnosis.** The diagnosis is now taken from the *values* of the diagnosis fields, not from the field names. When only a CDR is given: 0 = control, 0.5 = MCI, ≥1 = AD. With this fix GSE84422 (MSBB) is read correctly.
- **Non-brain tissues.** Kidney, lung, tumour, cell lines and similar tissues are no longer counted as brain or blood. GSE213478 (kidney) had been counted as brain.
- **case/control in a smoking field.** These values are now read correctly, e.g. GSE171936, "current smoking status: case".
- **Tissue field.** A brain-bank name or a numeric value is no longer taken as the tissue. GSE30272 had been read as "nimh"; it is now DLPFC.

## 2. Overall numbers

- 1554 series read with no errors, holding 139,077 human samples. 391 series have a smoking field.
- Smoking cohorts (≥2 current smokers and ≥2 non-smokers):
  - brain: 64 (11 with ≥20 per group)
  - blood: 130 (50 with ≥20)
- AD cohorts (≥2 AD and ≥2 controls):
  - brain: 136 (22 with ≥20)
  - blood: 42 (21 with ≥20)
- Data kinds among the gate cohorts: 238 bulk expression (primary), 41 small RNA, 23 single-cell and 7 targeted panels. 63 cohorts are not usable (methylation, genotyping, protein, circRNA and similar).

**Key finding:** no AD cohort in GEO records smoking status (see the note column of `H0c_cohorts.tsv`). A direct "AD × smoking" test inside one cohort is therefore not possible with open GEO data. It needs controlled-access data, such as ROSMAP and AMP-AD on Synapse, or dbGaP.

## 3. Gate 5.3 by compartment (bulk only; key cohorts checked by hand)

| Compartment | Smoking: main independent cohorts | AD: main cohorts | Gate |
|---|---|---|---|
| **Prefrontal cortex (DLPFC/BA9)** | GSE30272 (adults 42 v 119, array); GSE253155 (50 v 46, AUD study); GSE174409 (20 v 17, OUD study); GSE102556 (19 v 14, depression study) | GSE33000 (310 v 157); GSE140841 (37 v 27); GSE118553 (40 v 23); GSE254205 (54 v 23); GSE297551 (30 v 30); GSE84422 (41 v 16); GSE36980 (15 v 18) | **Level 2 (provisional).** The only brain region where both conditions are sufficient. |
| Nucleus accumbens (NAc) | GSE171936 (50 v 171); GSE253155 (54 v 44); GSE102556; GSE181982 | only GSE84422 (38 v 13) | Below Level 1 on the AD side. The NAc smoking signature is strong and can serve as a source signature (role D). |
| Hippocampus | GSE44456 (18 v 12); GSE102556 subiculum (18 v 12); GSE181982 (17 v 5) | GSE84422 (44 v 11); GSE36980 (8 v 10); GSE48350 (19 AD; controls carry no diagnosis label, check by hand) | Below Level 1; exploratory only. |
| Temporal and entorhinal cortex | almost none (GSE68559: 4 v 3) | strong: GSE132903 (97 v 98); GSE125583 (219 v 70); GSE95587; GSE118553; GSE140841 | Below Level 1 (the smoking side is missing). |
| Striatum, amygdala, cerebellum, midbrain | small cohorts only (≤17 v 5) | small, or MSBB only | Below Level 1. |
| **Whole blood** | GSE138974 (48 v 51, a smoking study); GSE23515 (47 v 48); GSE15289 (74 v 211, population sample); GSE324136 (156 v 472); GSE177034; GSE19738; and others | GSE140829 (204 v 249); GSE63060 (145 v 104); GSE63061 (140 v 134); GSE85426 (90 v 90); GSE248417 (49 v 49) | **Level 2 (provisional).** The strongest compartment. |
| PBMC / leukocytes | RA-MAP: GSE97476/97810/97948 (one project, 63 v 82); GSE55962 (66 v 40, COPD); GSE169757 (21 v 24) | GSE226602 (56 v 44); GSE122438 (40 v 29); GSE153104 (27 v 28) | **Level 2 (provisional).** |
| Plasma / serum (extracellular RNA) | small only (12 v 6) | GSE350859 (25 v 50) | Below Level 1 for mRNA. The miRNA layer is assessed separately. |

The full automatic table is in `H0c_matrix.tsv`. Its "brain: other or unstated" row has no defined region, so its "Level 2" gate is not valid:

- GSE181982 falls into that row because its tissue field gives the hemisphere (left/right), not the region.
- GSE5281 gives the region in a separate "organ region" field.

These cohorts must be moved to the correct region by hand in stage 2.

## 4. Caveats (to be checked by hand in stage 2)

1. **Donor overlap.** These series are not independent:
   - GSE63063 is the SuperSeries of GSE63060 and GSE63061.
   - GSE33000 and GSE44770 share 227 samples.
   - GSE84422 (MSBB) is one donor set across 19 regions.
   - RA-MAP has three series (GSE97476, GSE97810 and GSE97948).
   - GSE120906 and GSE120908 are the same data.
   - GSE181982 is the SuperSeries of GSE181520, GSE181741 and others.
   - GSE147040 (methylation) uses the same NAc donors as GSE171936.
   - GSE171936 and GSE253155 probably come from the same brain bank; their donor overlap must be checked.
2. **Smoking confounded by another disease.** Most brain smoking cohorts come from studies of alcohol (GSE253155, GSE44456), opioids (GSE174409), cocaine or depression (GSE102556). In blood they come from studies of COPD, lung cancer, TB and RA. Smoking must be tested within the control group, or with adjustment for the main disease. The note column gives the smoker and non-smoker counts within controls.
3. **Age in GSE30272.** This series includes fetal and child samples, and only adults (42 smokers v 119 non-smokers) are usable. GSE90871 (fetal brain, maternal smoking exposure) is excluded.
4. **"Non-smoker".** Many series do not separate never smokers from former smokers (non = never or former).
5. **Regex classification.** The categories come from regular expressions, so the numbers here are a first screen, not the final PRISMA counts.

## 5. GWAS availability (for the genetics layer: LDSC, MR, MAGMA, TWAS)

| Trait | Open full summary statistics in the GWAS Catalog | Largest studies without open files in the Catalog |
|---|---|---|
| AD | GCST90027158 (Bellenguez 2022, N≈488k); GCST90012877 (Wightman 2021); GCST007320 (Jansen 2019); GCST90444373 (PMID 39250132, N≈1.15M) | GCST91007320 (N≈1.88M, PMID 42951976); GCST90301303 |
| Smoking behaviour | GSCAN 2019: smoking cessation GCST007460 and age of initiation GCST007458; UKB smoking status GCST90029014; smoking initiation GCST007603 | GSCAN 2022 (PMID 36477530, N up to 3.4M) |
| **Nicotine dependence (FTND / TUD)** | **none** | GCST90708780 (TUD, N≈900k); GCST90308686 (N≈530k); GCST011754 (Quach 2020) |
| Other SUD (for S1) | none in the Catalog | CUD, OUD and AUD (probably on the PGC site) |

Conclusions:

- The genetics layer is feasible for AD and for smoking behaviour.
- For nicotine **dependence**, the main target of the title, the files must come from consortium sites (GSCAN, PGC-TUD, dbGaP) or be requested.
- CPD (cigarettes per day) did not appear in the Catalog search. It must be checked directly on the GSCAN site.

## 6. Summary for decision

- **Proposed primary compartments:**
  - **Blood** (whole blood and PBMC) at Level 2. Both conditions have many large cohorts, and blood fits the biomarker aim of the title.
  - **DLPFC** is the only brain region at Level 2 (provisional).
  - **NAc** serves as the smoking source signature, projected onto AD (role D, not a same-tissue conjunction test).
- **Main regions of the rodent model:** the hippocampus and the temporal/entorhinal cortex are below Level 1 in humans on the smoking side. The cross-species comparison (H4) in these regions is therefore exploratory only.
- **AD × smoking interaction test:** possible only with controlled-access data (ROSMAP, AMP-AD). This is a decision for the supervisor.
- **Genetics layer:** ready for AD and smoking behaviour. For nicotine dependence it waits on access to the files.

## 7. Next step (stage 2, only after approval)

Full PRISMA screening of these cohorts:

- hand check of region and diagnosis;
- donor-overlap check;
- inclusion and exclusion criteria.

At the end, freeze the plan with a dated commit and write protocol v1.7.
