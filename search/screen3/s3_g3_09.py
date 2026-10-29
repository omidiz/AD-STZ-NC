# Screen 3 — group 3, batch 09 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO sample labels,
# SRA run metadata (GSE306753 vs GSE306761), author affiliations for industry hints and PubMed title searches.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
ZRNA = dict(paper="PMID 42162276 (Nat Neurosci 2026; probable — Z-RNA / ZBP1 in tau mice, title match)", source=AB)
GNE = "Genentech hMAPT-P301S sorted-cell cohort with GSE93180 and GSE129797: count the animals once."
D3 = {
"GSE115243": G("INCL", ["NOPAPER", "AGE"], "Drop-seq of hippocampus, rTg4510 vs WT (double-negative) littermates at 4-6 wk and 33-41 wk (FVB/B6). rTta-only and P301L-only controls not used."),
"GSE118628": G("INCL", [], "Cortical tissue, PS19 vs WT (TREM2+/+), 8-9 mo, B6C3, 4 v 4. TREM2 het/KO arms = D-22."),
"GSE123467": G("INCL", ["AGE", "INDUSTRY"], "Acutely isolated forebrain microglia, female rTg4510 vs WT (129/FVB F1) at 2, 4, 6 and 8 mo; normalized log signal + SRA. Eli Lilly study (authors are employees)."),
"GSE129797": G("INCL", ["ABS", "INDUSTRY"], "Sorted Gfap+ astrocytes and NeuN+ neurons, hMAPT-P301S vs non-Tg littermates, 6 mo. " + GNE),
"GSE226381": G("INCL", ["SEX"], "Hippocampal snRNA, PS19 vs non-Tg (cGAS+/+), 8-9 mo, both sexes. cGAS arms = D-22. Two authors hold equity in Aeton Therapeutics."),
"GSE229553": G("INCL", ["ABS", "SMALLN", "SEX"], "Microglia scRNA of cortex + hippocampus, P301S on INK-ATTAC vs INK-ATTAC, 9.5 mo, 2 v 2 (1 F + 1 M; D-22 background). The 'Roche' hint is Mayo Clinic Rochester."),
"GSE234391": G("INCL", ["ABS"], "FACS Fcrls+ microglia, female, 9 mo: P301S on hAPOE3 or hAPOE4 KI vs the matching APOE-KI (D-22 background). APOE-cKO arms not used."),
"GSE245035": G("INCL", ["SEX"], "Cortex scRNA, THY-Tau22 vs WT littermates, 7 mo, 5 per sex and genotype. PMID 40336141 is the 17-mo follow-up (GSE285506).",
               paper="PMID 38453894 (Cell Death Discov 2024)"),
"GSE253581": G("INCL", ["BATCH", "INDUSTRY"], "CITE-seq of CD11b+ cells (brain without cerebellum and olfactory bulb), male hTau.P301L vs FVB/NJ, PBS-injected, 1 wk, 1 mo and 3 mo after injection. Each condition and time point is one lane with up to 12 hashtagged mice (count animals from the HTO libraries at P3); lane follows genotype: sensitivity use. K18-seeded arm (D-23) not used. Janssen R&D co-authors."),
"GSE264248": G("INCL", ["AGE"], "MACS ACSA-2+ hippocampal astrocytes, THY-Tau22 vs WT, 3 and 9 mo."),
"GSE272373": G("INCL", ["SMALLN", "SEX"], "Resolved: titles give the groups (WT, WT_TPPU, PS19, PS19_TPPU); hippocampal snRNA, 9.5 mo; vehicle arms PS19 2 v WT 2 (1 F + 1 M each). TPPU arms not used.",
               cells=["S:HIP|Tau:PS19|WT|2|2|snRNA of hippocampus, 9.5 mo, vehicle arms; 1 F + 1 M per group"]),
"GSE285506": G("INCL", ["SEX"], "Cortex scRNA, THY-Tau22 vs WT littermates, 17 mo, both sexes."),
"GSE305314": G("INCL", ["AGE"], "Hippocampal 10x multiome (RNA part), R955-hTau transgenic rat (paper) vs WT, 10 and 20 mo. Visium part has one section per group (X7); ATAC X12.",
               cells=["S:HIP|Tau:R955-hTau transgenic rat|WT|6|6|10x multiome snRNA of hippocampus; 10 and 20 mo|Rattus norvegicus"]),
"GSE93179": G("INCL", ["ABS", "INDUSTRY"], "Sorted brain Cd11b+ myeloid cells, Tau-P301L vs WT littermates, 11-12 mo; Genentech. The Tau-P301L line is not named in GEO: verify at P3."),
"GSE93180": G("INCL", ["ABS", "INDUSTRY"], "Sorted brain Cd11b+ myeloid cells, male hMAPT-P301S vs non-Tg littermates, 6 mo, 6 v 6. " + GNE),
"PRJNA1171828": G("INCL", ["RECODE"], "Hemiforebrain snRNA (paper): recoded WB -> FB; male PS19 vs WT, 37 wk, 0-h post-mortem-interval arms (4 v 4). The 3-h PMI arms (5 v 5) are a sensitivity condition only.",
                  cells=["S:FB|Tau:PS19|WT|4|4|snRNA of hemiforebrain, male 37 wk, 0-h post-mortem interval"]),
"GSE106945": G("INCL", ["OVERLAP"], "Hippocampal small RNA-seq, rTg4510 vs double-negative littermates, 2 mo, 3 v 3; the series file is a t-test table: use SRA. Probably the same 2-mo animals as GSE107183 (mRNA): count once."),
"GSE106946": G("INCL", ["SMALLN"], "Hippocampal small RNA-seq, rTg4510 vs double-negative littermates, 6 mo; use SRA reads."),
"GSE333358": G("INCL", ["OVERLAP", "RECODE", "SEX"], "Prefrontal cortex ncRNA-seq of the same mice as GSE333191 (count once); recoded CTX -> PFC; miRNA content of the libraries to verify at P3.",
               cells=["M:PFC|Tau:PS19|WT littermates|8|8|ncRNA-seq of prefrontal cortex; same mice as GSE333191"]),
"GSE89983": G("INCL", ["OVERLAP", "AGE", "INDUSTRY"], "miRNA-seq of hippocampus, cortex, cerebellum and brainstem; same animals as GSE90693 (count once); TPR50 P301S on three F1 backgrounds. D.H.G. received Takeda research funding."),
"E-MTAB-5078": G("INCL", ["BGMIS"], "Hippocampus arrays, hTau (human MAPT genomic transgene on Mapt-KO, Duke line) vs WT, 6 mo, 3 v 3 (2 F + 1 M each); the comparator is WT as published, not Mapt-KO."),
"GSE121264": G("INCL", [], "Cortex arrays, rTg4510 vs non-Tg FVB littermates, normal-feed arms, 5 mo. Doxycycline arms not used."),
"GSE180672": G("INCL", [], "Hippocampal snRNA, PS19 vs WT littermates, 7 mo, B6C3, 3 v 3. Grn arms = D-22."),
"GSE226093": G("INCL", ["AGE", "INDUSTRY"], "Forebrain, end-stage PS19 on hAPOE2/3/4 KI vs the matching APOE-KI (D-22 background); control ages at end stage to verify at P3. One co-author is affiliated with Eli Lilly."),
"GSE226383": G("INCL", [], "Hippocampal snRNA, male PS19 vs non-Tg, control-treated arms, about 6 mo, 4 v 4. TDI-6570 arms not used."),
"GSE242693": G("INCL", ["ABS", "INDUSTRY"], "Hippocampus, PS19 on hAPOE4 KI vs APOE4-KI, control-diet arms, 9.5 mo (D-22 background). LXR-agonist arms not used. Co-authors affiliated with Denali Therapeutics."),
"GSE243650": G("INCL", ["SEX"], "Hippocampus, rTg4510 vs littermate controls, untreated, both sexes, 4 v 4. 3TC arm not used."),
"GSE248068": G("INCL", ["ABS"], "Resolved: lncRNA-seq libraries of hippocampus, PS19 vs WT, 9 mo, 3 v 3; only lncRNA counts were deposited: quantify genes from the SRA reads.", **ZRNA),
"GSE251888": G("INCL", ["SEX", "INDUSTRY"], "Hippocampus, rTg4510 vs littermate controls, 3 mo, both sexes, 4 v 4. Ageing and Nanoligomer arms not used. Co-authors work at Sachi Bio (Nanoligomer developer)."),
"GSE263411": G("INCL", ["SEX"], "Hippocampus, 5xFAD vs WT, 7-8 mo, both sexes, 3 v 3. Ulk1-OE arms = D-22. E.F.F. co-owns NAD+-related companies; the 'roche' hint is not a funder."),
"GSE272794": G("INCL", ["SEX"], "Locus coeruleus snRNA, TH-Cre rats, AAV-htauE14 (pseudophosphorylated tau, viral) vs AAV-GFP, 11 mo, 3 F + 3 M per group."),
"GSE306753": G("INCL", ["ABS", "OVERLAP"], "Hippocampus, PS19 vs WT, 10 mo, 3 v 3; lncRNA-annotated library. Same titles as GSE306761 but different runs: probably the same mice with another library type: count once. Zbp1+/- arm = D-22.", **ZRNA),
"GSE306761": G("INCL", ["ABS"], "Hippocampus bulk RNA-seq, PS19 vs WT, 10 mo, 3 v 3; gene FPKM + SRA. Zbp1+/- arm = D-22.", **ZRNA),
"GSE314950": G("INCL", ["ABS"], "TH-Cre;Slc6a2-eGFP/Rpl10a mice, AAV-P364S hTau into the LC vs AAV-EYFP: total brainstem input (pre-IP) and LC noradrenergic TRAP (IP) of the same mice. bioRxiv preprint."),
"GSE329170": G("INCL", ["ABS"], "Hippocampus, AAV-circTau6 on hMAPT-KI vs hMAPT-KI controls, 6 mo, 5 v 5 (D-22 background).",
               paper="PMID 42477443 (Mol Psychiatry 2026; title match)", source=AB),
"PRJNA1018595": G("INCL", [], "Hippocampus bulk, male THY-Tau22 vs age-matched WT (Gal3+/+), 11.5 mo, 3 v 3. Gal3-KO arms = D-22; the scRNA part (1 v 1) is X7."),
"GSE122663": G("INCL", ["NONLIT", "SEX"], "Small RNA-seq of freshly isolated adult microglia, PS19 vs B6C3F1/J WT (JAX 100010), 6 mo, both sexes. The mRNA part (Dicer-KO PS19 vs Cre-negative WT, confounded) is not used."),
"GSE180041": G("INCL", ["INDUSTRY"], "scRNA (FACS) of hippocampal cells, TauP301S vs TauP301S-negative littermates, Tpl2-WT arms, about 9 mo; Roche/Genentech study. TPL2-KD arms = D-22. The linked PMID 37118504 is another Genentech paper.",
               paper="PMID 37555828 (eLife 2023; title match)", source=AB),
"GSE181678": G("INCL", ["ABS"], "Hippocampal snRNA, P301S on hTREM2-R47H KI vs hTREM2-R47H, untreated arms (D-22 background). MK-2206 arms not used."),
"GSE198013": G("INCL", [], "Cortex bulk: male PS19 vs Ikbkb+/+ WT (4 v 4); adult microglia: PS19 vs NTG, 11 mo, male (4 v 4). Primary-microglia parts X3; Ikbkb arms = D-22. L.G. founded Aeton Therapeutics."),
}
