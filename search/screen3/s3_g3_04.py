# Screen 3 — group 3, batch 04 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO sample labels,
# two GEO sample sheets (GSE329430 Flex barcodes; GSE202297 per-well metadata, no expression values) and PubMed searches.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

ENC = dict(paper="None (ENCODE resource; PMID 22955616 is the generic ENCODE paper)", source="ENCODE / GEO metadata")
VASC = "Same Karolinska vascular scRNA cohort as "
D3 = {
"GSE198835": G("INCL", ["SEX"], "Hippocampus snRNA; control-diet 5xFAD vs WT B6SJL (7 v 7), 7-9 mo; both sexes. HFD arms and adipose tissue (X9) not used. M. Schwartz consults for ImmunoBrain Checkpoint."),
"GSE202297": G("UNC", ["LABEL", "NOPAPER"], "MARS-seq plates only: the per-well metadata (GSE202297_metadata_q.txt.gz) has plate and sequencing batch but no mouse ID (Subject_ID = 'MARS_SEQ' for all). Animals per group unknown; ask the authors (Amit / Schwartz labs) or exclude as X7.",
               source=f"PubMed abstract + GEO sample sheet"),
"GSE206629": G("INCL", [], "Brain endothelial cells; female APP/PS1 vs age-matched controls on the same B6C3 background, 1 yr; processing batches 1-4 balanced across genotype."),
"GSE209583": G("EXCL", ["LABEL"], "Visium sections: WT = one mouse (replicate 1, two sections); untreated 5XFAD = 2 mice; the 'Vehicle' mouse is a 5XFAD with immunosuppression (paper) although GEO says C57BL6/J. Control has 1 unit.", code="X7"),
"GSE214244": G("INCL", ["SMALLN"], "snRNA of entorhinal cortex and deep cerebellar nuclei, male App NL-G-F vs WT, 7 mo; 2 v 2 per region (same mice across regions). Part of SuperSeries GSE223076."),
"GSE215438": G("INCL", [], "FACS microglia, female APPPS1-21 (Jucker) vs transgene-negative littermates, PBS-gavage arms (APP 3 v WT 4). B. fragilis arms not used.",
               paper="PMID 38719797 (Nat Commun 2024)", source="Europe PMC full text", funding="NIA NIH HHS; NIH HHS", coi="None declared"),
"GSE221702": G("INCL", ["NOPAPER", "AGE"], "AD-BXD panel, frontal cortex snRNA, female; each BXD F1 strain has 5XFAD and Ntg littermates (strain as block); 6 and 14 mo."),
"GSE221959": G("INCL", ["NOPAPER", "AGE"], "AD-BXD panel, hippocampal formation snRNA, female; 5XFAD and Ntg per BXD F1 strain; 6 and 14 mo. The linked PMID 42006342 is a re-analysis.",
               paper="None found (PMID 42006342 is a re-analysis)", source="GEO metadata + re-analysis paper"),
"GSE224647": G("INCL", ["ABS"], "Mammillary body scRNA, 6 mo: titles give genotype (Wild type / 5XFAD, replicates 1-4); WT littermates (GEO design). Replicate = mouse or pool not stated: check at P3.",
               cells=["S:HYP-mammillary body|Amyloid:5XFAD|WT littermates|4|4|scRNA-seq 10x; 6 mo; mammillary body"]),
"GSE225360": G("INCL", ["ABS", "SEX"], "Hippocampus; 5xFAD on hTREM2-CV KI vs hTREM2-CV KI, no-sleep-deprivation arms, 4 mo, both sexes (D-22 background). Sleep-deprivation arms not used."),
"GSE226937": G("INCL", ["ABS", "AGE"], "FACS hippocampal microglia, male APP/PS1 vs WT at 4, 6, 9 mo (4 v 4 each)."),
"GSE226938": G("INCL", ["ABS", "FRACT", "POOL"], "Smart-seq2 mini-bulk of CD11c- and CD11c+ microglia (cortex, hippocampus), male, 6 mo; titles give mouse IDs and some libraries join two mice (e.g. APP1-2). Use the CD11c- fraction for the main contrast (CD11c+ is rare in WT)."),
"GSE228258": G("INCL", ["FRACT"], "Microglia of App NL-G-F KI ('APP-KI') vs WT, 9 mo, in two blocks: C3aR-tdTomato+ sorted (reps 1-3) and CD45+CD11b+ microglia of the C3aR-KO experiment (reps 4-6); block as covariate. C3aR-KO arms = D-22."),
"GSE229620": G("INCL", ["ABS"], "Adult brain microglia, 5XFAD vs WT (3 v 3). Confirm at P3 that cells were acutely isolated, not cultured (else X3). Trem1 arms = D-22; series files are DE tables only, use SRA."),
"GSE231403": G("INCL", ["ABS"], "FACS microglia, female 5xFAD vs WT, 9 mo (3 v 3). IRF8/Batf3 arms not used. Paper is a bioRxiv preprint."),
"GSE232636": G("INCL", [], "CD11b+ bead-sorted brain microglia, female 5xFAD vs WT, 20 wk (4 v 4). Card9-KO arms = D-22."),
"GSE236268": G("INCL", ["NONLIT"], "MACS microglia of cerebral cortex (paper): App NL-G-F 4 v WT 4 at 8 mo (KI and WT kept as separate inbred lines); rTg4510 3 v CaMKII-tTA 3. The SOD1 arm has its own WT (not shared). Series files are DE tables: use SRA."),
"GSE245201": G("INCL", [], "Hippocampus snRNA (CA1 excitatory nuclei analysed), 5 mo; wake arms: WT 6 v APP/PS1 3. Isoflurane and ketamine arms not used."),
"GSE245391": G("INCL", ["BATCH", "SEX", "AGE"], "Resolved: HTO tags identify each mouse inside a library. At 3 mo each genotype sits in its own lane, so lane follows genotype (same-day capture not stated): sensitivity use only. Aph1-cKO arms = D-22."),
"GSE253570": G("INCL", ["NOPAPER"], "Brain snRNA-seq and spatial libraries of the same mice; male 5xFAD vs C57BL/6, 6 mo (3 v 3)."),
"GSE261698": G("INCL", ["ABS", "SEX"], "Cortex: TRAP astrocytes, TRAP microglia and bulk input over 12 circadian time points (time as covariate). The APP line is not named in the abstract: confirm at P3. Aged-WT arms not used."),
"GSE269886": G("INCL", ["ABS", "AGE", "INDUSTRY"], "CD11b+ MACS cells, APPPS1 vs WT at 4, 6, 12 mo. NLRP3-KO arms = D-22. A Novartis affiliation appears among the authors."),
"GSE271192": G("INCL", ["ABS", "SEX"], "Plate scRNA of CD11b microglia, one GSM per mouse: APP/PS1 5 (3 M + 2 F) vs WT 4 (3 M + 1 F). NLRP3-KO arms = D-22.",
               paper="PMID 39904338 (Immunity 2025; probable — same group and design as GSE269886)", source=f"PubMed abstract + GEO metadata"),
"GSE285694": G("INCL", ["POOL", "SEX"], "Drop-seq neocortex, 24 wk: one pool per sex and genotype (Tg2576 and WT littermates from Taconic): 2 v 2 pools, sex aliased with pool. PMID 40336141 is a later THY-Tau22 study reusing the data.",
               paper="PMID 35980567 (Mol Neurobiol 2024)", coi="None declared"),
"GSE288295": G("INCL", ["NOPAPER", "AGE", "SEX"], "10x multiome of dorsal hippocampus; untreated / sedentary arms at 3, 9, 18 mo; processing reps include both genotypes. Exercise, H151 and DMSO arms not used; ATAC part X12."),
"GSE290101": G("INCL", ["FRACT"], "STAT3-reporter+ sorted PFC astrocytes in both arms (matched gate), male APP/PS1dE9 vs WT littermates, 1 yr. NF-kB and double-positive fractions of the same mice not used."),
"GSE291921": G("INCL", ["NOPAPER", "SEX"], "CD31-bead brain vessels, APP/PS1 vs WT, 6 M + 6 F per group, 9-11 mo."),
"GSE295077": G("INCL", ["SEX"], "Hippocampus snRNA, 5XFAD vs WT littermates, 3 mo, both sexes (4 v 4); vascular-enriched libraries of the same mice.",
               paper="PMID 41508058 (Fluids Barriers CNS 2026; preprint PMID 40635873)"),
"GSE296091": G("INCL", ["SMALLN", "AGE"], "Entorhinal cortex multiome: one mouse per genotype at 2 and 8 mo (5xFAD vs WT littermates). The 'tobacco' hint is the California TRDRP, a public tobacco-tax research programme, not the industry.",
               tobacco="N"),
"GSE300113": G("INCL", ["BATCH", "AGE"], VASC.replace("as ", "as GSE318960: ") + "App NL-G-F vs WT males at 3, 6, 9, 12 mo (about 3 v 3 each); processing dates are shared by both genotypes at each age (partly balanced). One 12-mo WT is female. CADASIL and TBI arms not used."),
"GSE300383": G("EXCL", ["FRACT"], "One sample per genotype and fraction (S-phase positive / negative neurons from L1-GFP/5xFAD and L1-GFP/WT): 1 unit per group.", code="X7"),
"GSE302153": G("INCL", ["NOPAPER", "AGE"], "Dorsal and ventral hippocampus snRNA, male 5xFAD vs WT (B6SJL) at 8, 16 (3 v 3) and 22 mo."),
"GSE307564": G("INCL", ["FPKM"], "FACS microglia, female 5xFAD;Trem2+/+ vs NonTg;Trem2+/+, 8 mo; RPKM tables + SRA. Males have no NonTg arm; T96K arms = D-22."),
"GSE318960": G("INCL", [], VASC + "GSE300113: tg-ArcSwe vs WT males, 12 mo (3 v 3)."),
"GSE323083": G("INCL", ["NONLIT"], "ENCODE 5xFAD x CAST F1 left cortex snRNA, 2 male mice in this record; WT B6CASTF1/J in the matching ENCODE records (cohort ENCODE-Mortazavi-5xFAD).", **ENC),
"GSE323102": G("INCL", ["NONLIT"], "ENCODE 5xFAD x CAST F1 hippocampus snRNA, 2 male mice in this record; WT in the matching ENCODE records.", **ENC),
"GSE327428": G("INCL", ["NOPAPER"], "Hippocampus scRNA (CD11b-enriched) and snRNA, male 5xFAD vs WT, 6 mo (6 v 6); each library sequenced on two platforms (merge per mouse). Gpr34-KO arms = D-22."),
"GSE329430": G("INCL", ["ABS", "SMALLN"], "Resolved: Flex probe barcodes (GSE329430 sample sheets) give 2 WT and 2 5xFAD female mice in brain library Brain_1 (same lane), 12 mo. Chimera libraries not used; bone-marrow parts X9.",
               cells=["S:WB-myeloid|Amyloid:5xFAD|WT|2|2|scRNA (GEM-X Flex) of brain CD11b+CD45+ cells; 12 mo female; Flex barcode = mouse"]),
"GSE329540": G("INCL", [], "Lateral-ventricle choroid plexus, male J20+ vs J20- littermates, 12-14 mo, at ZT6 and ZT18 (time as covariate). Young WT arms not used. One author chairs the SAB of Applied Cognition, Inc."),
"GSE351037": G("INCL", ["NOPAPER", "SMALLN", "SEX"], "Hippocampus snRNA, 5xFAD vs WT, 6 mo, 1 F + 1 M per group. sEH-KO arms = D-22."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['GSE202297'].update(dec='EXCL', code='X7')
D3['GSE202297']["note"] += ' Researcher 2026-10-29: excluded: animals per group cannot be counted (no mouse ID per well).'
