# Screen 2 (sample metadata) — rodent arm (protocol v1.5)

Input: 940 records = 879 New_Candidates (Screen 1 INC/UNC/MIR) + 61 rodent Prior_Candidates (v19).
Sample metadata:
- GEO: fetch_geo_samples.py → geo_series.tsv (795 series), geo_samples.tsv.gz (56,812 GSM; series-matrix header for series > 1,500 GSM).
- Outside GEO: fetch_nongeo_samples.py → nongeo_samples.tsv.gz (117 records, 2,531 rows): SRA esummary + NCBI BioSample;
  ENA browser API for EBI/DDBJ BioSamples (SAMEA/SAMD — NCBI efetch returns nothing for them); GSA/NGDC BioSample pages;
  ArrayExpress SDRF; CNGBdb sample list.
- Review sheets: summarize.py (batches of 35; GEO and non-GEO separately via S2_ONLY=geo|nongeo).
- ENCODE 5xFAD records (single-condition experiments) were paired with matched WT ENCODE experiments (s2_encode.py;
  Search_Log "Screen 2 check" rows).

Decision files: s2_01.py … s2_28.py + s2_encode.py, each `D = {Record_ID: (decision, code, role, [cells], note)}`.
Compiled by build_screen2.py → Screen2_Rodent (one row per record), Screen2_Cells (one row per analysis cell), Screen2_Summary.

Cell string: `role:TISSUE[-sub]|Class:model or regimen|control|n_control|n_case|details[|species]`
- role P primary-eligible | S secondary | E exploratory (acute / R-3) | M miRNA stream.
- n = independent animals or pools (never cells or technical libraries).
- `cohort=<label>` in details: records sharing animals or one publication count as one study in the summary.
- Classes: Amyloid, Tau, Combined, ICV-STZ, Abeta-inj (D-21), Tau-seed (D-23), Nic-repeated, Nic-withdrawal, Nic-SA, Nic-CPP,
  Nic-acute, Nic-vapour, Smoke (D-20); 'Unverified' only for unclear records.

Conventions:
- Treatment-only designs inside one model (no WT/non-model arm) → X11. Age-unmatched or cross-cohort controls → X6.
  One unit per group → X7. Model data described but not deposited → X8. In-vitro parts → X3; spinal cord, blood, gut, kidney → X9.
- Floxed Cre-negative or reporter-only animals = WT-equivalent control. Humanized APOE/TREM2/MAPT, Cre/TRAP/RiboTag, KO × model and
  disease backgrounds (HIV-1Tg, 6-OHDA, MPTP, D-galactose) → secondary cells (D-22). Natural-variation backgrounds (BXD, CAST, D2,
  FVB, WSB F1) → primary, strain as covariate.
- Sorted cells, TRAP, LCM, single-cell/nucleus, spatial, choroid plexus, vessels → secondary. MeRIP input libraries → unclear (S).
- Unused arms (drug, diet, KO) are named in the note; only the model-vs-control (or exposure-vs-vehicle) contrast is counted.
- Background mismatch (e.g. 3xTg B6;129 vs C57BL/6J) is kept and flagged for a sensitivity analysis.
- Mirrors (GSA ↔ DDBJ ↔ GEO) → one record kept, the other LINK (X10).

Result (2026-10-29): 496 eligible (P 262, S 205, E 11, M 18) | 67 unclear | 27 pending | 7 supporting | 15 linked | 328 excluded
(X11 178, X2 48, X3 43, X7 32, X6 12, X9 11, X8 2, X4 1, X12 1). 712 cells.

Feasibility (eligible primary cells, same species and exact tissue):
- Nicotine side is the bottleneck: mouse NAc 2 studies; mouse FCX, PFC, mPFC, IPN, MHb 1 each; rat HIP, PFC, STR, PVN, NAc 1 each.
  Mouse hippocampus: no primary nicotine study yet (1 pending author data; 5 exploratory/secondary).
- AD side: mouse amyloid HIP 97 studies, CTX 38, tau HIP 30, combined HIP 16; rat ICV-STZ HIP 2.
- Primary overlap cells today: mouse FCX (1 nicotine v 10 AD), mouse PFC (1 v 6), mouse mPFC (1 v 2), rat HIP (1 v 6).

Open items:
- [ ] Researcher decision: frontal-cortex family (FCX / PFC / mPFC) as separate exact tissues or one rodent cell (proposal D-24).
- [ ] Contact_Log: 27 pending records (author data requests C-03 … C-12).
- [ ] Second reviewer: all UNC + random 20 % of exclusions.
- [ ] Screen 3: papers and files (counts/raw), animal-level independence, confounders, regimen tiers (R-1/R-2/R-3).
- [ ] SuperSeries expansion check; Europe PMC re-run (HTTP 503 at Screen 1).
