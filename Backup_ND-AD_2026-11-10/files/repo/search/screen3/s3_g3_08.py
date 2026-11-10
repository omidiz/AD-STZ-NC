# Screen 3 — group 3, batch 08 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO/ENA sample
# labels, funding sections of two papers (Pfizer, Lilly hints) and PubMed title searches.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
FT = "Europe PMC full text"
BMS = "Bristol-Myers Squibb study (all authors employees); "
POL = "cohort Polito rTg4510 (GSE56772, GSE57528, GSE57583): count the animals once across the three records."
D3 = {
"GSE302245": G("INCL", [], "MACS CD11b+ microglia of the olfactory bulb, App NL-G-F vs WT, 2 mo, 8 v 8, total RNA-seq. The paper's cortex sentence refers to a public dataset. One author has consulting ties to imaging and pharma companies."),
"GSE304073": G("INCL", ["ABS", "SMALLN", "SEX"], "mPFC snRNA, 5xFAD vs WT, AAV-mCherry arms, 1 F + 1 M per group. iβARK arms not used.",
               paper="PMID 41986732 (Nat Neurosci 2026; probable — title match on astrocytic Ca2+ in mPFC of 5xFAD)", source=AB),
"GSE304308": G("INCL", ["NONLIT"], "Oligodendrocytes isolated from brain, male App NL-G-F vs C57BL/6J (CLEA), normal-diet arms, 4 v 4. HFD arms not used."),
"GSE306854": G("INCL", ["SEX"], "Isolated cortical microglia, 5xFAD vs C57BL/6J littermates, 5.5 mo; males and females by estrous stage (12 v 12). The 'Roche' hint is the University of Rochester."),
"GSE306976": G("INCL", ["ABS", "AGE"], "Hippocampus, J20 vs WT at 15 wk (3 v 1) and 24 wk (3 v 2); quantification xlsx + SRA."),
"GSE307127": G("INCL", ["ABS", "AGE"], "FACS hippocampal microglia, female 5xFAD vs 5xFAD-negative littermates at 3, 6 and 9 mo (9 v 9). Lag3-KO arms = D-22. Paper is a bioRxiv preprint."),
"GSE314159": G("INCL", ["FPKM"], "Cerebral cortex, APP/PS1 vs WT, distilled-water arms (WT 6 v APP 3); FPKM/TPM table + SRA. Trazodone arm not used."),
"GSE314221": G("INCL", ["INDUSTRY"], "Brain, McGill-APP-Thy1 (APPtg) on a human CETP-Tg background vs CETP-Tg littermates, vehicle arms on 1% cholesterol diet (D-22 background). Evacetrapib arms not used. Funding includes an unrestricted grant from Pfizer Canada (public-private partnership)."),
"GSE324992": G("INCL", ["ABS"], "Brain without cerebellum, 5xFAD vs WT, 3 v 3. Cd5l-Tg arm = D-22."),
"GSE327618": G("INCL", [], "Hippocampus, 5xFAD vs WT, vehicle-injected arms (24 h after injection), 3 v 3. QA arm not used."),
"GSE331294": G("INCL", ["LABEL"], "snRNA of brain without cerebellum: 'Ctrl mice' 3 v '5xFAD mice' 3 (titles); 'Ctrl' presumed non-transgenic WT: confirm at P3. Cx3cr1-Cre;CD31fl/+ 5xFAD arm = D-22."),
"GSE348644": G("INCL", ["NOPAPER"], "Cortex, male 5xFAD vs WT, 7 mo (WT 6 v 5xFAD 5); processed xlsx + SRA. BAC-TREM2-R47H arms = D-22."),
"GSE96622": G("INCL", ["ABS"], "FACS microglia, female 5xFAD vs WT (both Hdac1/2 fl/fl Cre-negative), 24-28 wk, arrays (3 v 3). Cre arm = D-22."),
"PRJEB66290": G("INCL", ["POOL", "SEX"], "E-MTAB-13360: FACS microglia, App NL-G-F (paper; repository says 'APP tg/tg') vs App wt/wt, both Cst7+/+, 12 mo; each library pools RNA of 1-4 mice (6 v 6 pools, 3 M + 3 F). Cst7-KO arm = D-22.",
               cells=["S:WB-microglia|Amyloid:App NL-G-F KI|App wt/wt (Cst7+/+)|6|6|FACS CD11b+CD45+ microglia, 12 mo; pools of 1-4 mice; 3 M + 3 F pools"],
               paper="PMID 38085657 (eLife 2023; title match)", source=FT),
"PRJEB91430": G("UNC", ["NOPAPER", "BGMIS"], "Prefrontal cortex snRNA, male 9 mo, on hMAPT;hAPOE3 or hAPOE4 knock-in backgrounds: App NL-F vs App NL (3 v 3 each). The control carries humanised App NL (Swedish) rather than WT App. Proposal: accept as a secondary cell (D-22-type background, 'App NL' control named) or exclude (X6)."),
"GSE103359": G("INCL", ["SMALLN"], "Dorsal hippocampus, male THY-Tau22 vs WT littermates, 8 mo, basal untreated arms (Tau22 3 v WT 2). Trained and treated arms not used."),
"GSE107183": G("INCL", [], "Hippocampus, rTg4510 vs double-negative littermates, 2 mo (6 v 5)."),
"GSE114910": G("INCL", ["ABS"], "Hippocampus, PS19 vs WT, 9 mo, 5 v 5. C3aR-KO arms = D-22. SRA project PRJNA471903 is the same data."),
"GSE118473": G("INCL", ["ABS", "AGE", "FPKM"], "Cerebral cortex lncRNA/mRNA-seq, PS19 vs WT (B6C3 F1) at 3 and 10 mo (genotype from titles); FPKM tables + SRA."),
"GSE118523": G("INCL", ["ABS", "AGE"], "Cortex, TAU58/2 vs non-Tg at 3 and 10 mo (3 v 3 each).",
               paper="PMID 31366728 (J Biol Chem 2019; title match)", source=AB),
"GSE160151": G("INCL", ["BATCH"], "Hippocampus, PS19 vs WT: 9-mo cohort 4 v 4 (two sequencing batches) and 11-mo AAV-HA cohort 3 v 3 (cohort as covariate). Lsd1 arms = D-22."),
"GSE186140": G("INCL", ["ABS", "AGE"], "Hippocampus total lysate, rTg4510 vs non-Tg at 3, 6 and 9 mo, rRNA-depleted RNA-seq."),
"GSE186414": G("INCL", ["INDUSTRY"], "Hippocampus, PS19 vs non-Tg, C1q-WT arms (non-Tg 5 v PS19 4). C1q-KO arms = D-22. Genentech."),
"GSE198667": G("INCL", ["AGE"], "Cortex, tau SPAM (S320F/P301S) vs non-Tg littermates at 2, 4 and 6 mo. T.E.G. co-founded two biotech companies."),
"GSE223840": G("INCL", ["SEX", "INDUSTRY"], "Posterior cortex, AAV-hTauP301L vs AAV-eGFP at 6 mo on B6, CAST, PWK and WSB (8 v 8 each; strain as covariate; both sexes). Two authors held Eli Lilly-Stark fellowships."),
"GSE226380": G("INCL", ["SEX"], "Hippocampus, PS19 vs non-Tg littermates, 8-9 mo, both sexes (non-Tg 7 v PS19 6). Primary-microglia part X3. Two authors hold equity in Aeton Therapeutics."),
"GSE246774": G("INCL", ["NOPAPER"], "Dorsal hippocampus, THY-Tau22 vs WT, vehicle-nanosphere (CSP) arms, 12 mo, 4 v 4. CSP-TTK21 arm not used. The linked PMID 40119587 only cites related data.",
               paper="None found (PMID 40119587 cites related data)", source="GEO metadata"),
"GSE279334": G("INCL", [], "Hippocampus, hTau.P301S vs WT, untreated arms, 14 mo, 4 v 4. NR arms not used. E.F.F. co-owns NAD+-related companies."),
"GSE298505": G("INCL", ["BGMIS"], "Hippocampus, PS19 vs WT, about 7 mo; high- and low-pathology PS19 combined; mixed B6 x B6C3H background. CK2α′ arms = D-22.",
               paper="PMID 42426923 (Transl Neurodegener 2026; preprint PMID 41357971)"),
"GSE301092": G("INCL", ["ABS", "SEX"], "Hippocampus, PS19 vs WT, 9.5 mo, both sexes (WT 8 v PS19 10). P2rx7-KO arms = D-22.",
               paper="PMID 40678243 (Res Sq 2025 preprint; probable — same group and design)", source=AB),
"GSE326626": G("INCL", [], "Hippocampus, female PS19 vs non-carrier littermates, sham arms, 9.5 mo, 3 v 3; TPM xlsx + SRA. BCG arm not used. W.B. co-founded OncoSTING."),
"GSE333191": G("INCL", ["RECODE", "SEX"], "Prefrontal cortex per the paper (GEO says brain cortex): recoded CTX -> PFC; PS19 vs WT littermates, 9.6 mo, 4 M + 4 F per group.",
               cells=["P:PFC|Tau:PS19|WT littermates|8|8|prefrontal cortex (paper); 9.6 mo; 4 M + 4 F per group"]),
"GSE53480": G("INCL", ["REGION"], "Hippocampus (GEO; the paper extracted RNA from forebrain), rTg4510 vs WT littermates, non-injected arms, 4 mo, 4 v 4. AAV-TFEB arms not used."),
"GSE56772": G("INCL", ["AGE", "INDUSTRY"], BMS + "hippocampus arrays, female rTg4510 vs double-negative and tTA-only littermates, 1.7-10.8 mo; keep DN and tTA as separate control levels (tTA alone has effects). " + POL),
"GSE57528": G("INCL", ["INDUSTRY"], BMS + "laser-captured CA1, CA3 and DG cell layers, female, 4.5 mo. " + POL),
"GSE57583": G("INCL", ["INDUSTRY"], BMS + "laser-captured CA1, CA3 and DG cell layers, female, 6.1 mo. " + POL),
"GSE89979": G("INCL", ["AGE", "INDUSTRY"], "Hippocampus arrays, PS19 vs WT littermates at 3, 6, 9 and 12 mo. D.H.G. received research funding from Takeda."),
"GSE90693": G("INCL", ["AGE", "INDUSTRY"], "Hippocampus, cortex, cerebellum and brainstem, TPR50 (P301S) vs WT on three F1 hybrid backgrounds at 3 and 6 mo (strain as covariate). Same group and design as PMID 30510257 (Takeda research funding).",
              paper="PMID 30510257 (Nat Med 2019; probable — same group, P301S on three F1 backgrounds)", source=AB),
"PRJEB106899": G("INCL", ["NOPAPER", "AGE"], "E-MTAB-16551: hippocampal formation, rTg4510 vs WT littermates at 2 and 4 mo (3 v 3 each)."),
"PRJNA1293667": G("INCL", ["NOPAPER", "AGE"], "Hippocampus and olfactory bulb, male PS19 vs WT at 3, 6 and 9 mo (5 v 5 each). Olfactory epithelium X9."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJEB91430'].update(dec='EXCL', code='X6')
D3['PRJEB91430']["note"] += ' Researcher 2026-10-29: excluded: the control carries humanised App NL, not WT App.'
