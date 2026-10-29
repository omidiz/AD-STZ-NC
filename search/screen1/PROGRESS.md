# Screen 1 (title/summary) — rodent GEO, fresh search (protocol v1.4)

Input: search/2026-10-28_scoping/rodent_triage.tsv (1,360 unique GSE; 59 already in v19 -> not re-screened).
New records: 1,301 = 29 nicotine/smoke-flagged (s1_nicotine_smoke.py) + 1,272 AD-model/other in 13 batches of 100
(sorted by GSE number; batch files exported to the session scratchpad as ad_01..ad_13.txt).

Decision codes: INC (to Screen 2) | UNC (Screen 2 + second reviewer) | MIR (miRNA stream) | EXCL + X-code | LINK (X10 SuperSeries).
Conventions used:
- Protocol AD-model classes only: amyloid Tg/KI, tau, combined (3xTg), ICV-STZ, Aβ injection (D-21).
  Not classes -> X2: SAMP8, CK-p25, AD11 anti-NGF, proNGF, PS cDKO, UBB+1, risk-gene-only (APOE-TR, TREM2/ABCA7/BIN1 KO), ageing only.
- Treatment-only-within-model with explicit no-WT design -> X11; WT presence unknown -> UNC/INC "verify WT".
- Sorted cells, TRAP/RiboTag, single-cell/nucleus, choroid plexus, pineal -> INC as secondary cells.
- Non-WT background (KO x model) -> D-22 secondary.
- miRNA data of AD model/nicotine in brain -> MIR; circRNA-only / m6A-only -> X12 (or UNC if input RNA-seq may exist).
- Rodent retina, meninges, blood, spinal cord, peripheral organs -> X9.

Status:
- [x] s1_nicotine_smoke.py (29)
- [x] s1_ad_01.py .. s1_ad_09.py (900)
- [x] s1_ad_10 .. s1_ad_13 (372) — Screen 1 complete: 1,301 decisions
  (INC 252 | UNC 453 | MIR 15 | SUPP 5 | LINK 87 | EXCL 489).
- NOTE: ENCODE 5xFAD (Mortazavi) records are single-condition experiments; WT (B6J/CAST) counterparts not captured by the search — fetch ENCODE WT experiments at Screen 2.
- NOTE for researcher: tau-seeding injections are not a current class — decision needed (analogous to D-21):
  GSE169686 (AD-brain sarkosyl-insoluble extract into WT), GSE294261/GSE294331 (human AD-tau injection, ACSS2 study),
  GSE283155 (synthetic tau-fibril LC inoculation arm). Related: GSE329170 (viral circTau6/cTau4R in hMAPT-KI).
- NOTE: viral tau in rodent locus coeruleus (in scope as viral AAV-tau): GSE272794, GSE306235 (rat htauE14), GSE314950 (mouse P364S).
- NOTE: GSE302476 = taxon rat but title says mouse; control vs unspecified AD model vs HFD-AD — check for ICV-STZ/Aβ injection.
- NOTE: human parts of mixed-species records -> human streams: GSE288162, GSE347042 (also GSE147232, GSE233208).
- [x] Recall supplements (GEO): E4/H3 model names, F3/H4 nicotine and F4 smoke without brain clause — after an Expression Atlas
      cross-check found GSE75431 (PS2APP) missing. 516 new GSE (18 in v19); 498 screened (s1_sup_*.py): INC 14, MIR 5, UNC 31.
- [x] Literature route: PubMed → BioProject (search/nongeo/pubmed_links.py); 22 GEO series not in the GEO search, 21 rodent (s1_sup_lit.py;
      ethanol-vapour studies X2; GSE107962 = smoke miRNA incl. brain → MIR).
- [x] Other repositories (search/nongeo/): SRA (INSDC incl. ENA/DDBJ and GSA mirrors; NOT sra_gds), BioProject text supplement,
      ArrayExpress (non E-GEOD), GSA native PRJCA (paging via start/length — first run was wrong and was repeated), CNGBdb native CNP,
      Expression Atlas, OmicsDI (no new transcriptomic sources). Decisions: s1_nongeo_*.py. Europe PMC: HTTP 503 on 2026-10-28; re-run 2026-10-29 (see below).
- [x] All sources compiled by build_screen1.py → New_Candidates (879 to Screen 2), Screen1_Summary, Rodent_Screening, NonGEO_Screening.
- NOTE: new rodent nicotine records outside GEO: PRJCA018156 (mouse IVSA, VTA snRNA; R-1), PRJCA024389 (rat chronic nicotine, PVN).
- [x] D-23 accepted by the researcher (2026-10-28): tau seeding = own AD-model class (protocol v1.5). Class recall strings E5/H5 (GEO)
      → 4 new series, all excluded (s1_sup_tau.py). Tau-seeding records relabelled 'AD model: tau seeding injection (D-23)'.
- [x] Search completion (2026-10-29). (1) SuperSeries expansion check: GEO headers of all 1,933 inventory GSE and of 32 parent SuperSeries
      outside the inventory (search/nongeo/geo_superseries.py): 205 SubSeries never screened (s1_sup_ss.py): 1 to Screen 2 (GSE278067,
      GeoMx PS19 vs WT), 41 human (left to the human streams), the rest off-topic or non-expression. No double counting found among
      included records (no included record is the SuperSeries or SubSeries of another included record).
      (2) Europe PMC accession mining re-run (S-74; S-81 to S-83; search/nongeo/epmc_accessions.py): 4 queries (nicotine, smoke/vapour,
      ICV-STZ in full text; AD models in title/abstract), 3,681 articles, 60,864 accession mentions. New rodent records: 1,120 GEO series
      (s1_sup_epmc.py; 732 rule-excluded: cited external data without a topic term, 61 of them re-read with extra terms) and 80
      ArrayExpress/BioProject records (s1_nongeo_epmc.py). To Screen 2: E-MTAB-2067 (J20 hippocampus arrays), GSE121729, GSE174321,
      GSE224398. 1,853 non-rodent GEO series were not screened here (human streams). Cand_IDs of earlier candidates are kept; the five
      new candidates are NC-880 to NC-884.
- [ ] Human streams (A–D, H1)
