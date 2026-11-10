# Screen 3 — group 3, batch 03 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, GEO/ENA sample labels,
# SRA run metadata (PRJNA343313 vs PRJNA482728) and PubMed searches for records without a linked paper.
FLAGS = {"FRACT": "Sorted sub-fraction of a cell type (e.g. Clec7a−, X04−, Ki67−); see the note for which arms"}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
KUL = dict(paper="PMID 31018141 (Cell Rep 2019)", funding="NIA NIH HHS; Wellcome Trust",
           coi="AbbVie employees among the authors; AbbVie subsidised part of the study; B.D.S. consults for several companies")
D3 = {
"PRJNA1369206": G("INCL", ["SEX"], "Cortex; Tg2576 vs WT littermates from the Tg2576 x GFAP-IL6 cross; 18 mo; 4 F + 4 M per group. GFAP-IL6 and double-transgenic arms = D-22."),
"PRJNA1471440": G("INCL", ["NONLIT", "SEX"], "Hippocampus (paper; BioSample says 'brain'); APP/PS1 (JAX) vs C57BL/6 WT from another vendor; both arms AAV-GFP; 3 M + 2 F per group. HDAC7 arms not used."),
"PRJNA343313": G("LINK", ["OVERLAP", "LABEL"], "All 19 runs are re-deposited in PRJNA482728 (identical spot and base counts): count once there. Old mice 141, 145 (NaCl) and 117, 126 (Hsp70) are Tg here but non-Tg in PRJNA482728; ages differ (4 vs 2.5 mo; 11 vs 9 mo).",
                 code="X10", paper="PMID 28759972 (J Alzheimers Dis 2017; probable — Hsp70 in 5XFAD, hippocampal RNA-seq)", source="PubMed abstract + SRA run metadata"),
"PRJNA482728": G("UNC", ["LABEL", "OVERLAP", "BATCH", "ABS"], "Holds all 19 PRJNA343313 runs plus 9 new NextSeq runs (Tg 12-13 mo) and one duplicate. Genotype labels of 4 old mice conflict with PRJNA343313; under these labels old non-Tg (9 mo, HiSeq) vs old Tg (12-13 mo, NextSeq) differ in age and platform. The young NaCl arm agrees in both deposits (Tg 3 v non-Tg 2). Proposal: use the young arm only unless the authors (Evgen'ev / Bobkova group) clarify the old labels.",
                 paper="PMID 30714962 (J Alzheimers Dis 2019; probable) and PMID 28759972 (2017)", source="PubMed abstracts + SRA run metadata"),
"PRJNA638746": G("INCL", ["NOPAPER"], "Hippocampus; APP/PS1 vs WT, medium-injected arms (3 v 3), 10 mo. BM-MSC arms not used."),
"PRJNA712946": G("INCL", ["SEX"], "Hippocampus; APP/PS1 and age-matched WT bought from the same vendor; 2 F + 1 M per group; mRNA, miRNA and circRNA libraries of the same animals (count animals once)."),
"PRJNA770060": G("INCL", ["NOPAPER"], "Hippocampus; male APP/PS1 + saline (ADNS) vs WT, 12 mo; rRNA-depleted lncRNA and small-RNA libraries of the same groups. Fasudil (ADF) arms not used."),
"E-MTAB-13936": G("INCL", ["NOPAPER", "AGE", "SEX"], "Cerebral cortex astrocyte TRAP (Aldh1l1-EGFP-Rpl10a); App NL-F vs reporter-only WT at 12 and 18 mo; 'individual' gives the mouse (2 libraries each, count once)."),
"PRJEB77405": G("INCL", ["NOPAPER", "SEX"], "Resolved from the ENA attributes (E-MTAB-14233): CMO tags map cells to animals. APP 336, 339, 342 (lane B) + PF503 vs WT 332, 386, 387 (lanes D, E) + PF499. Strain field 'CBA' in all arms. FIRE arms = D-22.",
                cells=["S:CTX-astrocytes|Amyloid:APP/PS1|WT (Csf1r-FIRE WT)|4|4|scRNA of FACS cortical astrocytes, 10-12 mo; CMO-demultiplexed animals; both sexes"]),
"GSE102563": G("INCL", ["ABS", "FRACT"], "FCRLS+ microglia; Clec7a− fraction in both arms (WT 6 v APP/PS1 6). The Clec7a+ fraction of the same APP/PS1 mice is not used for the main contrast."),
"GSE104630": G("INCL", [], "FACS microglia, 9-mo female APP23 vs WT (transgene-negative littermates or C57BL/6J), PBS i.p. arms. LPS arms not used."),
"GSE108520": G("INCL", [], "FACS GFP+ hippocampal astrocytes (paper); APP-GFP vs WT-GFP littermates, 9 mo male. SOCS3 arm not used. The 'Servier' hint is an acknowledgement for equipment, not funding."),
"GSE110741": G("INCL", ["AGE"], "Hippocampus confirmed (the paper's cortex sentence refers to other datasets); 12 per genotype and age; WT littermates."),
"GSE117646": G("INCL", [], "Forebrain RiboTag microglia translatome (the paper says forebrain); APP/PS1 x RiboTag vs RiboTag; AAV-TauP301L vs AAV-GFP. Ageing, LPS and poly(I:C) arms not used. The 'Roche' hint is not a funder."),
"GSE127884": G("EXCL", ["POOL", "INDUSTRY"], "One pool of 2 mice per condition (paper); the only C57BL/6 control is a single 18-mo cortex pool (set C18MC), so the control has 1 unit. Apoe-null arms not used anyway.",
               code="X7", source="Europe PMC full text + GEO sample labels", **KUL),
"GSE127892": G("INCL", ["POOL", "AGE", "SEX", "INDUSTRY"], "Smart-seq2 microglia of cortex and hippocampus; one pool of 2 mice per age x sex x region (3, 6, 12, 21 mo): 8 v 8 pools per region.", **KUL),
"GSE129296": G("INCL", ["NOPAPER"], "CD45+CD11b+ microglia of cortex + hippocampus, 3 mo, Clariom S; J20 and P301S vs WT. Older Clec7a+ arms not used (fraction vs total WT microglia)."),
"GSE129770": G("INCL", ["ABS", "INDUSTRY", "REGION"], "NeuN+, Gfap+ and Cd11b+ sorted cells, 11.5 mo, 5 v 5 each. Gfap+ libraries carry separate sample IDs (maybe another sort or cohort). Brain region not stated in GEO. Genentech."),
"GSE132508": G("INCL", ["ABS", "AGE", "FPKM"], "Brain microglia (CD11b+CD45+) at 4 and 8 mo; some titles join two animal numbers (WT2_3, TRKO4_5): treat as pools. CD33/TREM2-KO arms = D-22. PMID 34262178 (Nature 2021) reuses the data.",
               paper="PMID 31301936 (Neuron 2019)", funding="NIA NIH HHS; NIMH NIH HHS", coi="None declared"),
"GSE135999": G("INCL", ["ABS"], "Cortex and hippocampus arrays; untreated APP/PS1 vs WT, 12 mo. NR arms not used. The linked PMIDs 36330413 and 35837480 are re-analyses.",
               paper="PMID 34497121 (PNAS 2021)", source="PubMed abstract + GEO metadata", funding="Intramural NIH (NIA)",
               coi="V.A.B. has a CRADA with ChromaDex (NR supplier), no personal benefits"),
"GSE137028": G("INCL", ["AGE", "FPKM"], "Titles end in M (microglia) or A (astrocytes): 15 v 15 per cell type (3 per age at 2, 4, 6, 9, 12 mo); male."),
"GSE140510": G("INCL", ["REGION"], "7-mo cohort, one brain sample per mouse (3 v 3); region not stated. The 15-mo pooled cortex / hippocampus cohort is not in GEO. Trem2-KO arms = D-22."),
"GSE141044": G("INCL", ["ABS", "AGE", "LABEL"], "Hippocampal neuron nuclei; WT 3 v APP23 3 at 6 mo, 2 v 3 at 24 mo; one 24-mo APP23 sample has genotype 'APP24' (typo)."),
"GSE143758": G("INCL", ["AGE"], "Male 5xFAD vs WT littermates; hippocampus 1.5-20 mo (20 mo WT only) and cortex 7 and 10 mo. GEO matrices are astrocyte UMI tables; raw reads in SRA."),
"GSE144125": G("INCL", ["RECODE", "SEX"], "Frontal (anterior) cortex per the paper (GEO says brain): recoded WB -> FCX. Humanised APOE3/APOE4 background in both arms (D-22). Trem2-KO arms not used.",
               cells=["S:FCX|Amyloid:APP/PS1 on hAPOE3/hAPOE4 KI|APOE-matched non-APP littermates|14|28|frontal cortex (paper); Trem2-WT arms; both sexes; humanised APOE background (D-22)"]),
"GSE146133": G("INCL", [], "Resolved: GEO titles separate untreated APP/PS1 (4) from N-AS-treated (3); cortical microglia, male, 9 mo. The linked PMID 29662056 is an earlier paper of the group.",
               cells=["S:CTX-microglia|Amyloid:APP/PS1|WT|3|4|cortical microglia, male 9 mo; untreated APP/PS1; N-AS arm not used"],
               paper="PMID 32398649 (Nat Commun 2020)", source="Europe PMC full text", funding="NRF Korea (MSIT); KHIDI (Ministry of Health & Welfare)", coi="None declared"),
"GSE148405": G("INCL", ["ABS"], "Single microglia of cerebellum, cortex and hippocampus; sample 'rep1-4' = mouse (3-4 per genotype and region; same mice across regions)."),
"GSE152506": G("INCL", ["AGE", "REGION", "INDUSTRY"], "Coronal sections (bregma -2.0 to -2.2: cortex, hippocampus, thalamus). Sample prefix = mouse (B02.../N02...): 10 v 10 sections from 6 v 6 mice (2 sections per mouse at 3 and 18 mo).",
               cells=["S:WB|Amyloid:App NL-G-F KI|C57BL/6J|6|6|Spatial Transcriptomics coronal sections; 3-18 mo; 2 sections per mouse at 3 and 18 mo"],
               paper="PMID 32702314 (Cell 2020)", source=AB, funding="Not in abstract",
               coi="Co-authors employed by CARTANA AB and 10x Genomics; B.D.S. consultant (no COI with the study)"),
"GSE154428": G("INCL", [], "FACS hippocampal microglia; SPF-housed male 5xFAD vs WT littermates, 4 mo. Germ-free and antibiotic arms not used."),
"GSE158152": G("INCL", ["INDUSTRY"], "FACS microglia of cortex + hippocampus (GEO source; the paper's 'whole brain' is the plaque analysis); hom 6 and het 6 vs WT 6 littermates, 8 mo; 'animal_id' gives the mouse (2 libraries each, count once). Denali study."),
"GSE158153": G("INCL", ["INDUSTRY", "FRACT"], "Methoxy-X04-negative microglia, App-SAA hom vs WT littermates, 8 mo; WT microglia are all X04-negative (matched gate). X04-positive fraction of the same mice not used. Other animals than GSE158152. Denali."),
"GSE160512": G("INCL", ["ABS", "AGE", "INDUSTRY"], "GEO groups are PS2APP vs non-Tg only (class corrected from 'Combined?' to Amyloid); all female in GEO (Screen 2 said 15-mo males); 3 v 3 at 7 and 15 mo. Genentech.",
               cells=["S:HIP|Amyloid:PS2APP|non-Tg|6|6|scRNA-seq hippocampus; female 7 and 15 mo (3 v 3 each)"]),
"GSE160528": G("INCL", ["ABS"], "FACS CD31+CD45- endothelial cells, male APP/PS1 vs WT, 6 mo. RIPK1-KD arm = D-22.",
               paper="PMID 33296651 (Cell Rep 2020; probable — same senior author, cerebral endothelial necroptosis in AD models)", source=AB,
               funding="NIA NIH HHS", coi="J.Y. consults for Denali Therapeutics and Sanofi"),
"GSE169347": G("INCL", ["NOPAPER", "SMALLN", "FPKM"], "Adult astrocytes of cortex + hippocampus, 5xFAD vs WT, 6 mo, 2 v 2; FPKM table + SRA. Ogt-cKO and in-vitro arms not used."),
"GSE171095": G("INCL", ["ABS", "SEX"], "Cortex + hippocampus bulk; vehicle arms: APP/PS1 vs WT littermates (male) and App NL-G-F x hMAPT DKI vs WT (2 F + 2 M). Drug arms (BMS-984923) not used; COI not visible in the abstract: check at P3."),
"GSE171195": G("INCL", ["SEX"], "Sorted hippocampal microglia; APP/PS1 vs non-transgenic littermates, AAV-control arms; both sexes. Gas6 arms not used. The 'Roche' hint is the University of Rochester."),
"GSE173453": G("INCL", ["AGE", "FRACT"], "Ki67- microglia in both arms (matched gate), male APP/PS1 vs WT littermates at 4, 6, 12 mo. Ki67+ fraction of the same mice and ASC-/- arms not used."),
"GSE180746": G("INCL", ["ABS", "SEXIMB"], "Brain CD8+ T cells: APP/PS1 4 (3 M + 1 F) vs WT 5 (all F): sex almost follows genotype. Blood samples X9."),
"GSE197591": G("INCL", ["AGE", "SEX"], "Hippocampus and cortex bulk; Arctic48 vs WT littermates at 2.7, 5, 7, 10 mo; both sexes. C5aR1-KO and C5a-GFAP arms = D-22."),
"GSE198027": G("INCL", ["ABS"], "Cortex scRNA-seq (astrocyte-focused), APP/PS1dE9 vs WT littermates, 10-11 mo. Regional atlas of 2-mo WT not used.",
               paper="PMID 36378959 (Science 2022)", source="PubMed abstract + GEO metadata (PMID 41006292 reuses the young WT atlas)",
               funding="NIA, NICHD, NIDA, NINDS (NIH)", coi="Not in abstract"),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJNA482728'].update(dec='INCL', code='', cells=["P:HIP|Amyloid:5xFAD|non-Tg littermates|2|3|bulk; male; young placebo arm only (labels agree with PRJNA343313); old arm not used; cohort=Hsp70 5XFAD (PRJNA343313, PRJNA482728)"])
D3['PRJNA482728']["note"] += ' Researcher 2026-10-29: young NaCl arm only (labels agree in both deposits); old arm not used.'
