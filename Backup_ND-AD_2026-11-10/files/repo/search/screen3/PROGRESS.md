# Screen 3 (paper and files) — rodent arm (protocol v1.5; rules D-24 to D-29 added in v1.6)

What Screen 3 checks for each record (protocol 4.1, 4.3, 6.1, 7, 8.4):
- the paper and its methods; regimen (dose as free base or salt, route, frequency, duration) and the last-dose-to-tissue interval;
- ND_tier: R-1 dependence evidence in the same cohort (self-administration, measured withdrawal signs); R-2 at least daily for >= 7 d;
  R-3 acute, < 7 d, less than daily, or CPP only;
- independent units (animal or non-overlapping pool; regions of one animal are separate cells, never extra units);
- files: raw reads, counts or CEL files; FPKM/TPM tables are not counts and are re-processed from raw reads;
- RNA quality, randomisation and blinding as reported (SYRCLE items); funding, COI statement and tobacco-industry links;
- flags (codes in s3_g1.py: FLAGS).
No expression values are opened before OSF registration (P1). Only papers, file lists, sample sheets and header rows are read.

Decisions: INCL (to the data stage after OSF) | UNC (open issue, second reviewer) | PEND (author reply) | EXCL (+ code) | LINK.
Files: s3_*.py (decisions; cells=None keeps the Screen 2 cells) -> build_screen3.py -> Screen3_Rodent, Screen3_Cells, Screen3_Summary.
Tools (caches stay outside the repo): tools/s3_find_papers.py (accession search in Europe PMC and PubMed), tools/s3_facts.py (AD fact sheets), tools/s3_fetch_papers.py
(PubMed XML, Europe PMC metadata and open full text), tools/s3_excerpt.py (methods, funding and COI excerpts).

## Group 1 — 33 records with a nicotine or smoke cell (2026-10-29)
Result: 27 include, 3 unclear, 3 pending. Roles after Screen 3: P 10, S 10, E 10, M 3. Cells: 73.
- Unclear: PRJCA024389 (rat PVN: regimen and linked paper unverified), GSE303257 (6-OHDA rats: regimen undocumented, no paper),
  CRA016632 (VTA snRNA: dissection done batch-wise by group, so group may be confounded with batch).
- Pending (C-05): PRJCA018156 (no nicotine-naive arm described), PRJNA1521358 and PRJNA1533848 (regimen, paper, animal overlap).
- Changes from Screen 2: GSE115188 exploratory -> primary (nicotine for 10 d, R-2); PMID:41903536 -> LINK to GSE319475 (same authors);
  PMID:30504847 n resolved to 12 v 12 from the supplement sample codes; PMID:39574597 uses the deposited n (11 v 12), not the authors'
  post-QC set; CRA016632 tier R-3 (CPP only); doses given as salts noted (PMID:39289039, GSE89899, GSE319475, GSE280738).
- Tobacco-industry links (affiliation or funding): 9 of 33 — PRJCA024389, PRJCA018156, CRA007157, PRJCA074229, GSE303257,
  PRJNA1521358, PRJNA1533848 (China National Tobacco Quality Supervision & Test Center / Beijing Life Science Academy),
  GSE211983 (Yunnan Academy of Tobacco Agricultural Science), CRA016632 (Joint Research Institute of Tobacco and Health funding).

Feasibility after group 1 (primary nicotine cells that passed Screen 3; AD = Screen 2-eligible primary studies, not yet Screen 3):
- mouse whole brain: nicotine k=2 (PRJNA910147, GSE115188) v 31 AD studies — the only overlap cell with k=2 on the nicotine side;
- mouse FCX 1 v 10; mouse PFC 1 v 6 (the only nicotine study is tobacco-linked); mouse mPFC 1 v 2; rat HIP 1 v 6;
- mouse NAc k=2 (repeated and withdrawal) but no primary AD study in mouse NAc.

## Group 2 — 60 AD records with a primary cell in an overlap tissue (2026-10-29)
Overlap tissues = species x tissue with a primary nicotine study: mouse FCX, PFC, mPFC, whole brain; rat hippocampus.
Result: 55 include, 4 unclear, 1 pending (PMID:35741643, C-07). No tobacco-industry links.
- Unclear: GSE149012 (GEO has one WT group of unknown age; paper describes one per age), GSE295460 (RNA from brain sections of
  unstated region), GSE313022 (GEO design says hippocampus, samples say frontal cortex), PRJDB36643 (AAV-hTau: model class not
  in the protocol list, region not stated).
- Tissue recoded from the papers (GEO said 'brain'): GSE109226 and GSE132177 -> cortex; GSE149248 -> cortex + hippocampus;
  GSE169478, GSE250277 and GSE271286 -> hippocampus. These leave the mouse whole-brain cell.
- Screen 2 doubts resolved: CNP0006258 (brain, 4 v 4), PRJCA046018 (L/R = hemispheres of the same animal; one per animal),
  GSE249924 (Tg-SwDI), GSE274459 (PS19), GSE276471 (5XFAD); GSE283678 control limited to group-housed WT (4 v 4).
- Flags: control not littermates 7, background mismatch 2, pharma/biotech-run 5, < 3 animals per group 2, possible shared
  animals 2 (GSE129015 / GSE129051, same laboratory and model).

Feasibility after groups 1-2 (primary cells that passed Screen 3):
- mouse whole brain: nicotine 2 v AD 26 (amyloid 19, combined 5, tau 3);
- mouse FCX 1 v 9; mouse PFC 1 v 6; mouse mPFC 1 v 2; rat HIP 1 v 6.

## Group 3 — 472 remaining records (2026-10-29)
AD records in tissues without a primary nicotine study, secondary and miRNA cells, and the Screen 2 'unclear' records.
Decisions: s3_g3_01.py ... s3_g3_12.py (40 records per batch, 32 in batch 12). Sources: linked papers (Europe PMC or NCBI full text where
open, otherwise the abstract), GEO / ENA / DDBJ / CNGB / NGDC sample labels, SRA and ENA run tables, and design or barcode sheets from
the repositories (header rows and sample columns only).
Result: 440 include, 19 unclear, 11 excluded, 2 linked (X10), none pending. Included records by role: P 206, S 218, M 16; 544 cells
(amyloid 380, tau 114, combined 40, Aβ injection 5, tau seeding 3, ICV-STZ 2). No tobacco-industry links (the 'tobacco' hint in
GSE296091 is TRDRP, a public tobacco-tax fund).
- Unclear, labels missing: PRJEB58851 (oAβ / PBS; check the E-MTAB-12515 SDRF), PRJNA604404 (9 runs under one BioSample),
  PRJNA1229537 (runs named sample1-12), PRJDB32235 (choroid-plexus scRNA without genotype), PRJEB32503 (12 microglia libraries,
  Baik et al. 2019; X8 if no sample sheet).
- Unclear, mouse identity or model unknown: GSE202297 (MARS-seq wells without mouse ID), PRJNA1275567 (line and the 'OL' / 'C' arms
  not defined; X2 if unresolved), GSE302476 (GEO says rat, titles say mouse; injection model not named; probable paper PMID 41587665
  not open), PRJDB38176 (AD line not named; RNA-seq library type follows genotype, MeRIP input 2 v 2 usable), PRJDB39384 (no WT
  group code; proposed X6).
- Unclear, control mismatch: GSE219628, GSE219799, GSE176725, GSE177619 (ENCODE WT donors of another substrain or age; proposed X6),
  PRJNA1208104 (age of the single WT group), PRJNA482728 (genotypes of 4 old mice conflict with PRJNA343313; proposal: young arm only,
  Tg 3 v non-Tg 2), GSE247390 (no matched gate or background; proposed X11), GSE255004 (WT only under flicker; proposal: sensitivity
  cell under the shared exposure), PRJEB91430 (control is App NL, not WT App; secondary cell or X6).
- Excluded: X7 — GSE127884, GSE209583, GSE300383, GSE287555 (one unit per group), GSE273040 (patch-seq cells without animal identity);
  X6 — GSE97113 (5XFAD only), GSE294900 (AD arm without a matched WT); X11 — GSE291086, GSE296026 (every mouse carries 5xFAD),
  PRJDB38435 (projection-defined neuron types, no AD contrast); X2 — GSE291092 (Abca7 KO without an AD model).
- Linked (X10): PRJNA343313 -> PRJNA482728 and PRJEB105099 -> PRJEB105554 (identical runs re-deposited).
- Resolved from papers or sheets: model named (GSE236731 APP23; GSE200942 Tg2576, not the Arctic48 of the strain field; GSE164415,
  GSE290949, CNP0001317, CNP0004099, PRJNA1050005, PRJNA1063634 5xFAD; PRJNA1327335 APP/PS1); animals separated from design or
  barcode sheets (GSE98969, GSE165306, GSE240950, GSE255965, GSE290076, GSE329430, GSE212606); GSE271074 (both groups carry the
  Trem2 reporter); GSE278032 and PRJCA016280 (MeRIP input libraries).
- New flags: PROC (processed scale only), FRACT (sorted sub-fraction), PANEL (targeted panel), INPUT (MeRIP/ChIP input libraries).
  Most frequent flags (records): abstract only 110, several ages 102, both sexes 88, no paper found 60, < 3 animals per group 50,
  pharma/biotech-run 49, control not littermates 38, labels inconsistent 32, background mismatch 16, pools 13, shared animals 10.
- Industry hints cleared as false: 'Roche' = Rochester (University of Rochester, Mayo Clinic Rochester), 'gsk' = Forschungskredit,
  'Boehringer' = Boehringer Ingelheim Fonds, 'Takeda' = Takeda Science Foundation (but D.H.G. had Takeda research funding:
  GSE89979, GSE89983, GSE90693), 'Servier' = equipment acknowledgement.
- Lane follows genotype in two multiplexed scRNA records (GSE245391 at 3 mo, GSE253581): included with BATCH, sensitivity use only.
- To check at P3 (details in the notes): exact model or control line (GSE93179, GSE261698, PRJDB40931, CNP0004099), WT identity of
  'Ctrl' / 'W' groups (GSE331294, PRJNA1327335), control ages (GSE226093), whether replicates are animals (GSE224647, GSE93824),
  bulk vs neurons (GSE140286), acute isolation vs culture (GSE229620), capture areas per animal (GSE233208), age (GSE231604), the
  3xTg background where the repository says C57BL/6 (GSE214406, PRJEB105554). Tissue codes HIP+CTX (2 cells) and CTX+HIP are the
  same tissue.

After D-26 (2026-10-29): mouse hippocampus gains a primary nicotine cell — SUPP:eLife24771-HIP (6 d oral nicotine + about 19 h
withdrawal; R-2 borderline; per-animal ppm table only) v 153 AD studies (amyloid 103, tau 34, combined 16, other 5); mouse NAc
nicotine k=3 (repeated); rat VTA, NAc core/shell and whole brain gain nicotine cells without AD studies.

Feasibility after groups 1-3 (before D-26; primary cells that passed Screen 3; no AD record is left unscreened):
- mouse whole brain: nicotine 2 v AD 27 (amyloid 20, combined 5, tau 3);
- mouse FCX 1 v 9; mouse PFC 1 v 7 (the only nicotine study is tobacco-linked); mouse mPFC 1 v 2; rat HIP 1 v 6
  (Aβ injection 2, amyloid 2, ICV-STZ 2);
- nicotine without a primary AD study: mouse NAc (k=2), IPN, MHb; rat NAc (self-administration), PFC, striatum.
- Most AD cells are hippocampal (242 of the 544 group-3 cells), but mouse hippocampus has only exploratory (acute / R-3) and secondary
  nicotine cells, no primary one.

## Researcher decisions on the 26 unclear records (2026-10-29)
The researcher accepted every proposal (override blocks at the end of the decision files).
- Pending (2): PRJCA024389 (C-05 reply), GSE303257 (paper not out). GSE302476 was pending the paper's methods; no library access,
  so excluded (X2).
- Included (3): PRJNA482728 (young placebo arm only, non-Tg 2 v Tg 3); PRJNA1208104 and GSE255004 as sensitivity-only secondary cells.
- Excluded (20): X11 — CRA016632 (group = processing batch), GSE247390, PRJEB58851 (the E-MTAB-12515 SDRF gives the labels, but every
  oAβ animal is male and every PBS animal female); X8 — PRJNA604404, PRJNA1229537, PRJDB32235, PRJEB32503 (labels not recoverable),
  GSE295460, GSE313022, PRJDB36643 (region unknown or conflicting); X7 — GSE202297; X6 — GSE219628, GSE219799, GSE176725, GSE177619,
  GSE149012, PRJDB39384, PRJEB91430; X2 — PRJNA1275567, PRJDB38176, GSE302476.
Totals after Screen 3 (565 records): 525 include, 6 pending, 32 excluded, 2 linked, 0 unclear. The feasibility table is unchanged.

## Search completion (2026-10-29)
The SuperSeries expansion check and the Europe PMC re-run added five records; all passed Screen 3 (s3_g3_13.py): E-MTAB-2067 (J20
hippocampus, primary; ArrayExpress-only, so the GEO strings could not find it), GSE121729, GSE174321, GSE224398 and GSE278067
(secondary cells). Totals after Screen 3 (570 records): 527 include, 6 pending, 35 excluded, 2 linked, 0 unclear.
Feasibility: mouse hippocampus now has 154 primary AD studies against the single (borderline) nicotine study; other cells unchanged.

## Open items
- [x] Researcher 2026-10-29 (D-25, not adopted): no sensitivity analysis without tobacco-industry-linked studies; all studies are
      analysed together. The links stay recorded and reported.
- [x] Researcher 2026-10-29 (D-26): 3-6 d of daily nicotine = R-2 with BORDER (GSE59927 3-d/5-d arms, PMID:39289039 3-d arm, GSE280272,
      GSE157726, SUPP:eLife24771-HIP, GSE280738); 5 d/wk stays R-2 borderline; acute only (single or few doses) = excluded, new code X14
      (GSE15774, GSE291083, GSE6614, GSE6388). 
- [x] Researcher 2026-10-29 (D-28): GSE59927 kept and CRA016632 reinstated, both with the BATCH flag (possible group-batch confounding;
      exception to protocol 6.1, to be written into v1.6). Group 1 now: 24 include, 5 pending, 4 excluded.
- [ ] Pending CPP records (PRJNA1521358, PRJNA1533848): set the tier by D-26 once the regimen is known.
- [ ] Contacts: ask the C-05 group about PRJCA024389; optional note to C-18 (GSE319475 found; withdrawal testing of the sequenced mice).
- [x] Researcher: the 26 unclear records (decided 2026-10-29, see above).
- [ ] Second reviewer: none available for now (researcher, 2026-10-29). Screening is single-reviewer so far: report it as a
      limitation, or have a second reviewer check all decisions later (all files and notes are kept for that).
- [x] Researcher 2026-10-29: AAV-mediated human tau overexpression stays in the 'Tau' class (GSE223840, GSE272794, GSE314950,
      GSE329170); PRJDB36643 is excluded for its unknown region.
- [x] Researcher 2026-10-29: App NL-G-F x hMAPT knock-in (humanised wild-type tau) stays in the 'Combined' class (GSE221712,
      GSE171095, GSE262426, PRJNA1086227). The APOE*4/Trem2*R47H knock-in (part of GSE212606) is no protocol class and is not used.
- [x] Researcher 2026-10-29 (D-27): multiplexed single-cell designs in which each genotype has its own lane or library (GSE245391,
      GSE253581) stay included for sensitivity use only.
- [x] Researcher 2026-10-29 (D-24): both analyses — FCX, PFC and mPFC as separate cells (primary, protocol 5.1) and a pre-registered
      'frontal-cortex family' meta-analysis of the three together (tissue as moderator; reported as exploratory).
- [x] Protocol v1.6 written (2026-10-29): D-24 to D-29 in 4.1-4.3, 5.1, 6.1, 7, 9.14, 13, 15 and Appendix D; EN and FA HTML + PDF
      (protocol_ND-AD/make_v1_6.py builds v1.6 from v1.5).
- [ ] Contacts, if wanted (group 3): Evgen'ev / Bobkova group (PRJNA343313 vs PRJNA482728 genotypes), Amit / Schwartz labs
      (GSE202297 mouse IDs), PRJDB32235 and PRJDB38176 submitters (genotype labels; AD line and library protocol), PRJNA1208104
      authors (WT age), Mook-Jung lab (PRJEB32503 sample sheet).
- [x] Group 3: the remaining Screen 2-eligible and unclear records (done 2026-10-29).
- [x] Search completion for the rodent arm: SuperSeries check and Europe PMC re-run (2026-10-29).
- [ ] Next stages: human arm search and the P0 gate; OSF registration before any DE analysis.
