# Screen 3 — group 3, batch 06 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO/ENA/DDBJ sample
# labels, platform per sample (GSE185407), the GSE165306 covariates sheet (no expression values) and PubMed title searches.
FLAGS = {"INPUT": "Expression taken from MeRIP/ChIP input libraries"}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
FT = "Europe PMC full text"
D3 = {
"GSE253510": G("INCL", [], "Hippocampus, 5xFAD vs nTg littermates (B6SJL), vehicle arms, 12-13 mo, 3 v 3; normalized counts + SRA. JW-65 arm not used."),
"GSE263166": G("INCL", ["NONLIT"], "Isolated brain microglia (bulk), App NL-G-F vs age-matched WT, PBS i.v. arms, treated from 9 mo. BRICHOS arms not used."),
"GSE269222": G("INCL", ["NONLIT", "FPKM"], "Hippocampus, APP/PS1 sham-exposed vs age-matched C57 WT (housed apart in IVC), 14 mo; FPKM table + SRA. Magnetic-field arm not used."),
"GSE270100": G("INCL", ["BGMIS", "NONLIT"], "Cortex, male APP/PS1 (B6C3 background) vehicle vs WT C57BL/6J, 6 mo, 5 v 5. Drug arms not used."),
"GSE272744": G("INCL", ["FPKM"], "Hippocampus rRNA-depleted RNA-seq, 5xFAD vs WT littermates (JAX), 7 mo, 3 v 3; FPKM + SRA. RNase R circRNA libraries X12; CAD cells X3."),
"GSE275435": G("INCL", [], "Hippocampus, male 5XFAD vs WT littermates, adult, 3 v 3. Kcnip3-KO arms = D-22."),
"GSE278571": G("INCL", [], "Hippocampus, PSAPP control-virus arm vs WT, 12 mo, 3 v 3. SynCav1 arms not used. One author holds equity in Eikonoklastes Therapeutics (SynCav1)."),
"GSE281343": G("INCL", [], "Hippocampus, 5xFAD vs WT littermates, 3 mo, 3 v 3; expression xlsx + SRA. ac4C part X12."),
"GSE291086": G("EXCL", [], "All mice carry 5xFAD: the paper compares 5xFAD;nAbca7-/- with littermate 5xFAD controls; GEO 'WT/KO' refers to Abca7. No non-5xFAD control.", code="X11"),
"GSE291092": G("EXCL", [], "nAbca7 KO vs WT without an AD model (cortex, 10 mo).", code="X2"),
"GSE296390": G("INCL", [], "Hippocampus QuantSeq, 5xFAD vs WT, 2 mo, both arms BrdU-injected, 3 v 3. p75NTR-KO arms = D-22."),
"GSE304521": G("INCL", [], "Hippocampus, APP/PS1 vs WT, 6 mo: vehicle arms (batch 1, 8 v 8) and untreated arms (batch 2, 8 v 8); batch as covariate. C-176, Rela-cKO and poly(I:C) arms not used."),
"GSE31372": G("INCL", ["NOPAPER", "AGE"], "Forebrain arrays, TgCRND8 vs NTg littermates at 70, 80 and 150 days (4 v 4 each)."),
"GSE314708": G("INCL", [], "Cortex and hippocampus, 5xFAD vs WT littermates, 7 mo, 3 v 3 each; processed matrices + SRA. 5xTFEB arms = D-22."),
"GSE324517": G("INCL", ["NOPAPER", "SMALLN"], "Hippocampal scRNA, 5xFAD vs WT littermates, PBS arms, 6 mo, 2 v 2. Nanostructure arm not used."),
"GSE329819": G("INCL", ["ABS"], "Hippocampus, APP/PS1 vs WT, empty-AAV arms, 3 v 3; the series file is a comparison table: use SRA reads. CAPNS1-OE arm not used.",
               paper="PMID 42436002 (Neuroscience 2026; title match)", source=AB),
"GSE346759": G("INCL", ["ABS", "FPKM"], "Hippocampus, APP/PS1 vs WT, vehicle arms, 3 v 3; FPKM xlsx + SRA. Drug arms not used.",
               paper="PMID 42834252 (Mol Neurobiol 2026; title match)", source=AB),
"GSE347042": G("INCL", ["ABS", "SEX"], "Hippocampus, 5xFAD vs WT, AAV-shScramble arms, 4 mo, both sexes, two batches (batch as covariate). H2A.Z-KD arms not used; ChIP-seq X12; the human hippocampal part goes to the human stream.",
               paper="PMID 42863472 (Neuron 2026; title match)", source=AB),
"GSE77373": G("INCL", ["ABS", "NONLIT"], "Cortex, 5xFAD vs B6SJLF1/J WT (JAX), PBS arm, about 5 mo, 3 v 3; Gene 1.0 ST. Amylin arm not used."),
"GSE93678": G("INCL", [], "Hippocampus, APP/PS1 vs WT, vehicle arms; FPKM + raw counts. CAD-31 arms not used."),
"PRJCA016280": G("INCL", ["NOPAPER", "INPUT"], "Brain, male 5xFAD vs WT, 9 mo: MeRIP input libraries (4 v 4) used as RNA-seq; IP libraries X12."),
"PRJDB40931": G("INCL", ["NOPAPER", "LABEL"], "Hippocampus RNA-seq libraries, male 'AD' vs WT, 5 mo, 3 v 3 (DDBJ mirror of GSA PRJCA021560). The AD line is not named in the repository (Screen 1 said 5xFAD): verify at P3. MeRIP libraries X12."),
"PRJEB32132": G("INCL", ["SEX"], "Frontal cortex, all on a Mapt-null background (D-22): APP/PS1 10 v Mapt-null 10, and APP/PS1 + reversible hMAPT 10 v Mapt-null 10; 14-14.5 mo; both sexes. hMAPT-only arm not used.",
                paper="PMID 31825838 (Cell Rep 2019; title match)", source=FT),
"PRJNA1181514": G("INCL", ["NOPAPER", "AGE"], "Hippocampus, male 5xFAD vs WT at 3 and 12 mo (3 v 3 each), no-PTZ arms; library source mislabelled GENOMIC (strategy RNA-Seq). PTZ arms not used."),
"PRJNA1208104": G("UNC", ["LABEL", "AGE", "NOPAPER"], "Hippocampus and hypothalamus, male: AppNL-G-F young 4 and old 4 vs one WT group of 4 whose age is not stated. Ask the authors which age the WT matches; otherwise a sensitivity contrast only."),
"PRJNA1462145": G("INCL", ["NOPAPER"], "Hippocampus, male APP/PS1 vehicle (V1-3) vs untreated C57BL/6 (C1-3), 7 mo. Jingfang-granule arm not used."),
"PRJNA677972": G("INCL", ["ABS"], "Cortex RNA-seq libraries (experiment titles separate RNA-Seq from Ribo-Seq): Tg2576 3 v its WT (B6N; B6;SJL) 3, and CVN 3 v C57BL/6J 3 (D-22 background); male, 6 mo. Ribo-seq libraries X12."),
"PRJNA833447": G("INCL", ["AGE"], "Brain microvessels, male Tg-SwDI vs C57BL/6 WT, young and old (3 v 3 each)."),
"GSE140286": G("INCL", ["ABS", "AGE"], "Cortex, 5XFAD vs non-Tg at 3 (2 v 2), 6 (3 v 3) and 12 mo (3 v 2). The GEO title says 'neuronal expression' but samples are cortex tissue: verify bulk vs sorted neurons at P3."),
"GSE147495": G("INCL", ["ABS", "SMALLN"], "Resolved: titles separate the control arms (WT_Con 2, APP_Con 2) from IL-33 arms; microglia scRNA. ATAC / ChIP X12; IL-33 arms not used.",
               cells=["S:WB-microglia|Amyloid:APP/PS1|WT|2|2|scRNA of microglia; control arms (WT_Con, APP_Con)"]),
"GSE151460": G("INCL", ["ABS", "SEX"], "bacTRAP of ECII neurons at 6 mo: APPPS1-21 8 (4 F + 4 M) vs APPPS1-negative littermates 3 (1 F + 2 M). Other neuron types and ages have negative mice only."),
"GSE161848": G("INCL", ["ABS"], "Hippocampus arrays, 5xFAD vs non-Tg, vehicle arms (4 v 4). TPPU arm not used."),
"GSE165306": G("INCL", ["FRACT", "AGE", "SEX"], "Resolved from GSE165306_Bulk_microglia_covariates.csv: XO4-negative microglia of 5xFAD and WT (all WT microglia are XO4-negative) at 1, 4 and 6 mo, both sexes; 'Cx' = cortex and subcortical regions; sequencing run as covariate. XO4+ fraction, scRNA and iMGL parts not used. One author now works at Biogen.",
               cells=["S:FB-microglia|Amyloid:5xFAD|WT|18|19|XO4-negative microglia of cortex + subcortical regions; 1, 4, 6 mo; both sexes|Mus musculus",
                      "S:CB-microglia|Amyloid:5xFAD|WT|10|12|XO4-negative cerebellar microglia; 1, 4, 6 mo; both sexes|Mus musculus"]),
"GSE173242": G("INCL", [], "FACS-sorted hippocampal nuclei (snRNA), APPPS1-21 vs WT littermates, 250 days (3 v 3). Il12b-KO arms = D-22. The 'gsk' hint is the word 'Forschungskredit' (false positive)."),
"GSE175546": G("INCL", [], "Resolved: GEO titles give the genotype (WT, Tau4RΔK, APP;PS1, Tau4RΔK-AP); female cortex scRNA; 2 per genotype at 12 mo and 1 at 6 mo (age as block).",
               cells=["S:CTX-microglia|Amyloid:APP/PS1 (APPswe;PS1dE9)|WT|3|3|scRNA, female; 12 mo (2 v 2) + 6 mo (1 v 1)",
                      "S:CTX-microglia|Tau:Tau4RΔK (CamKII-tTA)|WT|3|3|scRNA, female; 12 mo (2 v 2) + 6 mo (1 v 1)",
                      "S:CTX-microglia|Combined:Tau4RΔK-AP (tau aggregates on APP/PS1)|WT|3|3|scRNA, female; 12 mo (2 v 2) + 6 mo (1 v 1)"]),
"GSE178296": G("INCL", [], "MACS microglia of brain hemispheres, 5xFAD vs WT, 6 mo, 4 v 4. Cnp-KO arms = D-22. The 'Boehringer' hint is a Boehringer Ingelheim Fonds PhD fellowship (foundation)."),
"GSE183050": G("INCL", ["ABS"], "Sorted astrocytes and microglia of cortex + hippocampus + thalamus; tamoxifen-treated APPPS1-21 on hAPOE4-floxed KI vs APOE4fl/fl, Cre-negative arms (D-22 background). The linked PMID 39117630 is an unrelated paper.",
               paper="PMID 35109920 (Mol Neurodegener 2022; title match)", source=AB),
"GSE184881": G("INCL", ["ABS"], "FACS hippocampal microglia, SPF 5xFAD vs WT, 16 wk (4 v 4). Germ-free and acetate arms not used.",
               paper="PMID 34731656 (Cell Metab 2021; title match)", source=AB),
"GSE185407": G("INCL", ["BATCH", "SEX"], "Sequencing platform follows genotype except in males: the female arms (APPPS1 on HiSeq 4000, WT on NovaSeq) are fully confounded and dropped; use the male NovaSeq subset (APPPS1 6 v WT 11). Antibiotic and FMT arms not used. R.E.T. reported ties to MarvelBiome and others.",
               cells=["P:CTX|Amyloid:APPPS1-21|WT littermates|11|6|vehicle arms; male; NovaSeq (GPL24247) subset only; dorsal cerebral cortex"]),
"GSE185622": G("INCL", ["AGE", "FPKM"], "Hippocampus, 5xFAD;Apoe fl/fl vs Apoe fl/fl (both Cre-negative), 4 and 12 mo; TPM table + SRA. Csf1r-Cre arms = D-22."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJNA1208104'].update(dec='INCL', code='', role="S", cells=["S:HIP|Amyloid:AppNL-G-F|C57BL/6|4|8|SENSITIVITY ONLY: WT age unknown; young + old AppNL-G-F (4 + 4) vs one WT group; male", "S:HYP|Amyloid:AppNL-G-F|C57BL/6|4|8|SENSITIVITY ONLY: same design"])
D3['PRJNA1208104']["note"] += ' Researcher 2026-10-29: sensitivity contrast only (WT age unknown); not in the main signature.'
