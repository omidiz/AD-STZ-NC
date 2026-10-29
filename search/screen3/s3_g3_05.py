# Screen 3 — group 3, batch 05 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO/ENA sample
# labels, SRA experiment titles, the GSE98969 experimental-design sheet (mouse per plate; no expression values) and PubMed searches.
FLAGS = {"PANEL": "Targeted panel (not genome-wide)"}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

ENC = dict(paper="None (ENCODE resource; PMID 22955616 is the generic ENCODE paper)", source="ENCODE / GEO metadata")
FT = "Europe PMC full text"
D3 = {
"GSE57181": G("INCL", ["POOL", "ABS"], "ICV Aβ42 fibrils 48 h vs ICV vehicle (D-21 class) in CD11b-Cre;EP2+/+ mice, 8 mo; acutely isolated microglia; arrays are pools of 2 brains (7 v 4). EP2-lox arms = D-22."),
"GSE65067": G("INCL", ["INDUSTRY"], "FACS microglia, 5XFAD 5 v WT 4, 8.5 mo, arrays. One author is affiliated with Eli Lilly. Trem2-KO arms = D-22. PMID 28802038 (Cell 2017) reuses the data.",
              paper="PMID 25728668 (Cell 2015)"),
"GSE66598": G("INCL", ["ABS", "AGE"], "Choroid plexus, J20 vs WT at 3, 5-6 and 11-12 mo; Illumina arrays."),
"GSE74614": G("INCL", ["ABS", "AGE"], "Acutely isolated cortical microglia (CD11b) and astrocytes (GLT1), APP/PS1 vs WT on a mixed B6/129 background (GFAP+/+ Vim+/+ arms), 15-18 mo, 4 v 4 each. The background differs from GSE74615 (B6), so the animals are separate. GFAP/Vim-KO arms = D-22."),
"GSE74615": G("INCL", ["ABS", "AGE"], "Acutely isolated cortical microglia (7 v 7) and astrocytes (4 v 4), APP/PS1 vs WT littermates on B6, 15-18 mo."),
"GSE75431": G("INCL", ["RECODE", "AGE", "INDUSTRY"], "FACS-purified cells of perfused cortex (paper): recoded WB -> CTX for neurons, microglia and astrocytes; PS2APP vs non-Tg at 7 and 13 mo. Genentech.",
              cells=["S:CTX-neurons|Amyloid:PS2APP|non-Tg|12|10|FACS-purified cortical neurons; 7 and 13 mo",
                     "S:CTX-microglia|Amyloid:PS2APP|non-Tg|10|10|FACS-purified cortical microglia; 7 and 13 mo",
                     "S:CTX-astrocytes|Amyloid:PS2APP|non-Tg|10|9|FACS-purified cortical astrocytes; 7 and 13 mo"]),
"GSE89482": G("INCL", ["ABS", "INDUSTRY"], "Cx3cr1-GFP+ cortical microglia, PS2APP vs non-Tg, 14-15 mo. Genentech."),
"GSE93824": G("INCL", ["AGE"], "FACS microglia (GFP+RFP-) of Arctic48 vs WT littermates at 2, 5, 7 and 10-11 mo; 'duplicate samples' per genotype and age (r1/r2; biological or technical not stated: check at P3). C5aR1-KO arms = D-22."),
"GSE98969": G("INCL", ["ABS"], "Resolved from GSE98969_experimental_design_f.txt.gz: 'Batch_desc' names the mouse of each plate. Whole-brain CD45+ at 6 mo: 5XFAD 5 v WT 4 mice (plates nested in mouse; every sequencing batch has both genotypes); cortex and cerebellum 2 v 2 (batch SB126). Single mice at 1, 3, 8, 9 mo, SOD1 (X2) and Trem2-KO (D-22) arms not used.",
              cells=["S:WB-CD45+|Amyloid:5XFAD|C57BL/6|4|5|MARS-seq of CD45+ cells, 6 mo; mouse from the design file; plates nested in mouse",
                     "S:CTX-CD45+|Amyloid:5XFAD|C57BL/6|2|2|MARS-seq of cortical CD45+ cells, 6 mo (batch SB126)",
                     "S:CB-CD45+|Amyloid:5XFAD|C57BL/6|2|2|MARS-seq of cerebellar CD45+ cells, 6 mo (batch SB126)"]),
"PRJDB32235": G("UNC", ["LABEL", "NOPAPER"], "Four choroid-plexus scRNA samples (2 F, 2 M) without genotype labels in DDBJ or GSA (PRJCA028600); needs the authors."),
"PRJEB104173": G("INCL", ["NOPAPER"], "E-MTAB-16239: brain endothelial scRNA, male 5XFAD 3 v WT 3 (named individuals), 12 mo, C57BL/6J."),
"PRJEB47890": G("INCL", ["SEX", "AGE"], "Cortex and hippocampus bulk (APP/PS1 x GFAP-Nrf2 and MAPT x GFAP-Nrf2 cohorts: WT and model arms) and cortical astrocyte TRAP (APP/PS1 at 6 and 12 mo; MAPT-P301S at 3 and 5 mo); 'individual' and 'cohort' fields give the design. GFAP-Nrf2 arms = D-22; spinal cord X9.",
                paper="PMID 35013236 (Nat Commun 2022; found by title search)", source=FT,
                funding="MRC; Chief Scientist Office; NIA NIH HHS; NC3Rs", coi="None declared"),
"PRJNA1073040": G("INCL", ["NONLIT", "AGE"], "Resolved: SRA experiment titles give the group (CTL-1..3 / 5FAD-1..3 at 3.5, 4.5 and 6.5 mo); hippocampus; WT and 5xFAD bought from the same vendor. MDD-LPS samples not used."),
"PRJNA1251037": G("INCL", ["NOPAPER", "AGE", "SEX"], "AD-BXD hypothalamus snRNA; 5XFAD and Ntg per BXD F1 strain (strain as block), both sexes, 6 and 14 mo."),
"PRJNA1472277": G("INCL", ["NOPAPER", "SMALLN"], "Visium HD FFPE brain, male 5xFAD (B6SJL) PBS 3 v B6SJLF1/J PBS 2, 20 wk; two birth cohorts, each with both genotypes. EV and 'Rec' arms not used."),
"PRJNA683892": G("INCL", ["POOL"], "Resolved: SRA experiment titles give 5XFAD 3 v NonTg 3 littermates; FACS microglia of the whole neocortex, 3.5 mo; each sample pools male and female mice."),
"PRJNA714499": G("INCL", ["NOPAPER", "AGE"], "Frontal cortex scRNA, female APP23xPS45 vs WT at 3 and 7 mo (3 v 3 each; several libraries per mouse). Trem2-IPD arms = D-22."),
"PRJNA976296": G("INCL", ["ABS"], "Dentate gyrus snRNA (paper), male APP/PS1 vs WT, 10 mo, sedentary arms (5 v 5). Running arms not used."),
"GSE110743": G("INCL", ["OVERLAP"], "Hippocampal miRNA-seq, probably the same animals as GSE110741 (mRNA): count as one study."),
"GSE138382": G("INCL", ["ABS"], "Hippocampal miRNA arrays, male APP/PS1 vs WT C57BL/6, 6 mo, 3 v 3."),
"GSE176725": G("UNC", ["NONLIT", "AGE", "BGMIS"], "ENCODE cortex miRNA-seq, female 5xFAD (B6.Cg) vs C57BL/6NCrl from other ENCODE records; age not recorded. Proposed X6 (age- and substrain-unmatched control), as for GSE219628.", **ENC),
"GSE177619": G("UNC", ["NONLIT", "AGE", "BGMIS"], "ENCODE hippocampus miRNA-seq; age and substrain differ from the ENCODE WT (C57BL/6NCrl). Proposed X6, as for GSE219799. With GSE177698 (females).", **ENC),
"GSE271276": G("INCL", ["PANEL"], "NanoString miRNA panel (599 miRNAs), cortex and hippocampus, APP/PS1 vs WT, 12 mo, 3 v 3."),
"GSE52023": G("INCL", ["OVERLAP", "AGE"], "Hippocampal miRNA-seq, same animals as GSE52022 (mRNA): count once; female, 4 and 8 mo."),
"GSE55589": G("INCL", ["SMALLN"], "Cortex miRNA-seq, APP/PS1 vs WT sibling pairs (2 v 2), B6C3."),
"PRJEB39314": G("INCL", ["LABEL", "AGE"], "Hippocampal small RNA (Ion Torrent): 3 mo Tg4-42 4 v WT 4; 8 mo Tg4-42 4 (each sequenced twice: count once) v 'OW23' 4, probably the WT C57BL/6J controls of the paper (verify). Single WT littermates of other lines not used."),
"E-MTAB-6772": G("INCL", ["ABS"], "Hippocampus arrays, male 5xFAD vs WT (B6SJL), 7 mo, untreated arms 3 v 3 (A/B/C; pooling not stated). Pantethine arms not used."),
"GSE140793": G("INCL", ["SMALLN"], "Dentate gyrus scRNA, one mouse per library, APP/PS1 vs WT, 12 mo (2 v 2)."),
"GSE14499": G("INCL", ["ABS"], "Entorhinal cortex and hippocampus arrays, J20 with lentivirus-GFP vs non-Tg (GFP 2 + sham 3). BDNF arms not used."),
"GSE149243": G("INCL", ["AGE"], "Hippocampus (L+R), App NL-G-F vs C57BL/6J at 3, 6 and 12 mo; long and small RNA libraries of the same mice. HT-22 cell part X3. PMID 39198865 (NERD-seq) reuses the RNA.",
               paper="PMID 33191914 (eLife 2020)", source=FT, funding="Alberta Innovates; Alzheimer Society of Alberta and NWT; NSERC", coi="None declared"),
"GSE15056": G("INCL", ["ABS", "SMALLN"], "Laser-microdissected hippocampus, female Tg2576 vs non-Tg, 17 mo, 2 v 2; Agilent one-colour arrays."),
"GSE15058": G("INCL", ["ABS", "SMALLN"], "Laser-microdissected neocortex, female APPPS1-21 vs non-Tg, 3 mo, 2 v 2; two-colour dye-swap arrays."),
"GSE183323": G("INCL", ["NONLIT", "SEX"], "Sorted hippocampal neuronal nuclei, Tg4-42 vs C57BL/6J WT from Jackson, vehicle arms; both sexes. Caffeine arm not used. The university holds a patent on Tg4-42 (O.W. inventor)."),
"GSE184855": G("INCL", [], "Cortex and hippocampus, 5xFAD vs WT (B6SJL), vehicle arms, 21 wk. DTMB arms not used.",
               paper="PMID 35917087 (Neurotherapeutics 2022; found by title search)", source=FT),
"GSE186710": G("INCL", ["SEX"], "Hippocampus, APP/PS1 vs WT, 4-5 mo, both sexes."),
"GSE203554": G("INCL", ["INDUSTRY"], "Left dentate gyrus, male APP/PS1 vs WT littermates (control arms), three cohorts. Exercise and drug arms not used. Authors employed by Generable and E-Scape Bio; one consults for Bayer."),
"GSE223593": G("INCL", ["LABEL", "SEX"], "Hippocampus, Tg2576 vs WT littermates, 6 mo, both sexes: WT 5 v Tg 5, plus one sample labelled 'Hippo' (probably the 6th Tg of the paper: leave out unless confirmed). mAb arm and retina (X9) not used.",
               paper="PMID 37759477 (Cells 2023)", coi="None declared"),
"GSE245658": G("INCL", [], "Hippocampus (one per sample), male 5xFAD vs WT littermates, 6 mo, no-light arms (4 v 4). Meninges and meningeal LECs X9."),
"GSE246244": G("INCL", ["NOPAPER"], "PFA-fixed microdissected regions (Smart-seq2), 5xFAD vs WT, saline arms, 6 mo; 'animal id' links the regions of one mouse. 2E-peptide arms not used."),
"GSE248245": G("INCL", [], "Hippocampus, female APP/PS1 vs WT littermates, 6 mo. TRE-A2A arms = D-22. One author sits on the SAB of Marvel Biosciences (A2AR antagonist)."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJDB32235'].update(dec='EXCL', code='X8')
D3['PRJDB32235']["note"] += ' Researcher 2026-10-29: excluded: genotype labels not recoverable.'
D3['GSE176725'].update(dec='EXCL', code='X6')
D3['GSE176725']["note"] += ' Researcher 2026-10-29: excluded: age- and substrain-unmatched ENCODE control.'
D3['GSE177619'].update(dec='EXCL', code='X6')
D3['GSE177619']["note"] += ' Researcher 2026-10-29: excluded: age- and substrain-unmatched ENCODE control.'
