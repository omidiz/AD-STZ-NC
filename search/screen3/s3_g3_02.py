# Screen 3 — group 3, batch 02 (see s3_g3_01.py for the conventions).
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

ENC = dict(paper="None (ENCODE resource; PMID 22955616 is the generic ENCODE paper)", source="ENCODE / GEO metadata")
D3 = {
"GSE219384": G("INCL", ["NONLIT"], "ENCODE 5xFAD x CAST F1 hippocampus; WT B6CASTF1/J from the same ENCODE lab (age, sex and background matched).", **ENC),
"GSE219628": G("UNC", ["NONLIT", "BGMIS", "AGE"], "ENCODE long-read cortex: C57BL/6NCrl donors vs B6.Cg 5xFAD, ages differ. Proposed X6 (age- and substrain-unmatched control).", **ENC),
"GSE219799": G("UNC", ["NONLIT", "BGMIS", "AGE"], "ENCODE long-read hippocampus: WT males 6 mo (B6NCrl) vs 5xFAD males 8 mo. Proposed X6 (age-unmatched control).", **ENC),
"GSE220012": G("INCL", ["NONLIT"], "ENCODE 5xFAD x CAST F1 left cortex; matched ENCODE WT.", **ENC),
"GSE221712": G("INCL", ["AGE", "SEX"], "snRNA-seq of cortex + hippocampus; App NL-G-F x hMAPT DKI vs WT on C57BL/6J. One author holds Yale IP on PrPC and founded a company."),
"GSE223417": G("INCL", ["SEX"], "Brain section with dorsal hippocampus + cortex; Tg2576 and WT ordered from Taconic (same stock)."),
"GSE224394": G("INCL", ["NOPAPER", "SMALLN"], "Cortical microvessels; scrambled-peptide arms; 5 v 2."),
"GSE226053": G("INCL", ["SMALLN"], "Cortex; male 5xFAD vs WT about 7 mo; only 2 WT. Tet1 arms not used."),
"GSE242902": G("INCL", ["AGE", "NONLIT", "BGMIS"], "Hippocampus; APP/PS1 and P301S vs age-matched C57BL/6 (shared WT, not littermates); P301S line is on another background."),
"GSE272491": G("INCL", ["SEX"], "MACS-sorted forebrain microglia; normoxia arms; 5 per sex and genotype."),
"GSE272662": G("INCL", [], "Crnic T21 atlas cortex 5 mo; 5xFAD vs WT littermates from the Dp16 intercross; Dp16 arms not used."),
"GSE272663": G("INCL", [], "Crnic T21 atlas hippocampus 5 mo; littermates."),
"GSE272690": G("INCL", [], "Crnic T21 atlas cortex 9 mo; littermates."),
"GSE272691": G("INCL", [], "Crnic T21 atlas hippocampus 9 mo; littermates."),
"GSE272693": G("INCL", [], "Crnic T21 atlas cortex 6 mo; sham (vehicle) arms of the tofacitinib study."),
"GSE272694": G("INCL", [], "Crnic T21 atlas hippocampus 6 mo; sham arms."),
"GSE286035": G("INCL", [], "Hippocampus; 5xFAD vs WT littermates. Age is 3 mo per the paper (Screen 2 said 6 mo). ac4C part not used."),
"GSE290305": G("INCL", ["AGE", "SEX"], "Hippocampus; App NL-G-F vs WT littermates at 3, 8, 24 wk; 5 per sex, genotype and age."),
"GSE292277": G("INCL", ["ABS", "SEX"], "Forebrain (GEO); TgCRND8 vs NTG littermates, sham arms 7 d and 3 mo after surgery. Sequencing batch partly follows sex (covariate)."),
"GSE296886": G("INCL", ["NOPAPER", "FPKM", "REGION"], "GEO says 'brain' (Screen 2 coded cortex); vehicle arms; FPKM + SRA."),
"GSE300348": G("INCL", ["BEHAV"], "Hippocampus (paper; GEO says 'brain'); App NL-G-F vs WT on C57BL/6JCrl; water maze before tissue. p16-KO arms not used."),
"GSE303458": G("INCL", ["NOPAPER", "SEX"], "Hippocampus; APP/PS1 vs non-carrier littermates; control arms; 3 F + 3 M."),
"GSE31624": G("INCL", ["NOPAPER", "INDUSTRY"], "Pfizer deposit; hippocampus; Tg2576 vs WT littermates, vehicle arms. Search hits are re-analyses."),
"GSE316829": G("INCL", ["NONLIT"], "Cortex; female 5xFAD (JAX) vs C57BL/6 WT; aged (about 17 mo)."),
"GSE318217": G("INCL", ["REGION"], "TgCRND8 vs NTg littermates 18 mo; GEO says 'brain' (Screen 2 coded forebrain); the linked paper is a proteomics study."),
"GSE50521": G("INCL", [], "Hippocampus; 5xFAD (B6/SJL x B6) vs WT; > 10 mo; eIF2α-S51A arms not used."),
"GSE52022": G("INCL", ["AGE"], "Hippocampus; female 5xFAD vs littermates at 4 and 8 mo."),
"GSE63943": G("INCL", ["ABS"], "CA1 subregion; APPPS1-21 vs WT littermates; vehicle arms; 10 mo."),
"GSE64398": G("INCL", ["AGE", "INDUSTRY"], "Hippocampus, cortex, cerebellum; TASTPM and TAU lines (GSK) with WT from the TAS10/TPM lines; same animals as GSE137313. Parts of the Brain 2015 paper used non-littermate C57BL/6J: check the WT source at P3."),
"GSE67306": G("INCL", ["ABS"], "Hippocampus; male APP/PS1 vs WT littermates, control chow, 6 mo."),
"GSE74995": G("INCL", ["AGE", "INDUSTRY"], "Whole cortex; male PS2APP vs WT at 3, 7, 13 mo; Genentech."),
"GSE75357": G("INCL", ["AGE", "INDUSTRY"], "Whole cortex; female PS2APP vs non-Tg at 7 and 13 mo; Genentech; different animals from GSE74995."),
"GSE80465": G("INCL", ["AGE", "ABS"], "Hemi-forebrain; APP23 vs WT littermates; 1.5-24 mo."),
"GSE87550": G("INCL", ["SMALLN", "NONLIT"], "Cortex; male APP/PS1 vs C57BL/6J WT; 12 mo; 2 v 2."),
"GSE97113": G("EXCL", ["LABEL"], "Only 5XFAD mice (1, 2, 4 mo; both sexes); no WT arm in GEO or the design.", code="X6"),
"PRJEB20583": G("INCL", ["NOPAPER"], "Hippocampus; APP/PS1 vs WT; IL-18 KO arms not used."),
"PRJNA1010141": G("INCL", ["NOPAPER", "SEX"], "Hippocampus; APP/PS1 vs WT; 8 mo; 3 F + 3 M; amylin-agonist arms not used."),
"PRJNA1012900": G("INCL", ["ABS", "NONLIT"], "Corpus callosum (paper title); male 5xFAD (B6SJL) vs B6SJLF1/J; 12 mo."),
"PRJNA1036418": G("INCL", ["BEHAV"], "Anterior cingulate cortex; male 5xFAD vs WT littermates; 3 mo; behaviour tested."),
"PRJNA1229537": G("UNC", ["LABEL", "NOPAPER"], "Runs titled sample1-12 without group labels (WT / 5XFAD / 5XFAD with Akt deletion)."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['GSE219628'].update(dec='EXCL', code='X6')
D3['GSE219628']["note"] += ' Researcher 2026-10-29: excluded: age- and substrain-unmatched ENCODE control.'
D3['GSE219799'].update(dec='EXCL', code='X6')
D3['GSE219799']["note"] += ' Researcher 2026-10-29: excluded: age-unmatched ENCODE control.'
D3['PRJNA1229537'].update(dec='EXCL', code='X8')
D3['PRJNA1229537']["note"] += ' Researcher 2026-10-29: excluded: group labels not recoverable.'
