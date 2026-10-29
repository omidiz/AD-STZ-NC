# Screen 3 — group 3, batch 12 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO/ENA/DDBJ sample
# labels, ENA run reports (PRJEB105099 vs PRJEB105554, PRJEB32503), NGDC and BioProject pages, methods sections of seven papers,
# PubMed affiliations for industry hints and PubMed searches for records without a linked paper.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
FT = "Europe PMC full text"
TIM3 = "TIM-3 cohort with GSE223421-GSE223423 (Butovsky lab); one co-author is affiliated with Genentech."
D3 = {
"GSE212680": G("INCL", ["POOL", "SMALLN", "NOPAPER"], "Sorted CD3+ T cells of brain parenchyma, female 9 mo, 5xFAD vs WT: 2 v 2 pooled GEX libraries (TCR libraries not used). PS19 and PS19 x 5xFAD have one pool each (X7 part).",
               paper="None found (PMID 41794902 re-analyses public T-cell data)", source="GEO metadata"),
"GSE223421": G("INCL", ["SMALLN", "INDUSTRY", "ABS"], "Sorted Tmem119+ microglia, female 7 mo: 5xFAD 2 v C57BL/6 control 4. " + TIM3),
"GSE223422": G("INCL", ["INDUSTRY", "ABS"], "Sorted microglia, female 4 mo: 5xFAD 7 v C57BL/6 control 7 across three collection cohorts, each with both genotypes (cohort as covariate); one 'control' sample of unclear strain not counted. " + TIM3),
"GSE223423": G("INCL", ["SMALLN", "INDUSTRY", "ABS"], "Cortex snRNA, female 5 mo: 5xFAD 3 v control 2. Tim3-cKO arms = D-22. " + TIM3),
"GSE229373": G("INCL", ["RECODE", "SEX"], "CD11b+ cells sorted from cortex + hippocampus (paper; GEO says brain): recoded WB -> CTX+HIP; 5XFAD vs NTG, 6 mo, 3 v 3 (2 M + 1 F each). Fgg390-396A arms = D-22. Same paper as GSE229372; K.A. founded Therini Bio.",
               cells=["S:CTX+HIP-myeloid|Amyloid:5xFAD|NTG|3|3|FACS CD11b+ scRNA of cortex + hippocampus, 6 mo; 2 M + 1 F per group"]),
"GSE231604": G("INCL", ["SEX", "LABEL", "ABS"], "Hippocampus, 'APP129/PSEN1' vs WT (8: 4 F + 4 M v 6: 3 F + 3 M): input fraction (cell suspension before CD11b MACS) and CD11b+ fraction of the same mice. Age and the meaning of 'APP129' are given neither in GEO nor in the abstract: read at P3."),
"GSE233208": G("INCL", ["AGE", "SEX", "LABEL"], "Visium sections of mouse brain, 5xFAD vs WT at 4, 6, 8 and 12 mo, both sexes. GEO lists 48 5xFAD and 46 WT capture areas, while the paper reports 8-12 brains per group: map capture areas to animals at P3 (repeat sections count once). Two '5X?' samples not used; human snRNA/Visium = human stream."),
"GSE235607": G("INCL", [], "Sorted microglia, untreated 5xFAD (Trem2-WT) vs non-5xFAD WT, 3 v 3; normalized counts + SRA. BMT/PLX5622 and Trem2-KO arms not used.",
               paper="PMID 37541210 (Cell Stem Cell 2023; title match)", source=AB),
"GSE237776": G("INCL", ["BGMIS", "NONLIT", "SMALLN"], "inDrop scRNA of septum, 5xFAD (B6SJL hybrid per GEO) vs C57BL/6 WT, 5 mo, 2 v 2: sensitivity only. Habenula (3 mo: WT 1 v 5xFAD 2; other ages one genotype only) = X7 part; hippocampus WT only. Same lab as GSE230240."),
"GSE263679": G("INCL", ["SEX", "ABS"], "Microglia TRAP of cortex, 6 mo: 5xFAD;Cx3cr1-CreERT2;Eef1a1-LSL.eGFPL10a 4 (given ASV, inert without iPKR) v TRAP-only controls 5 (tamoxifen only); both sexes; two batches, each with both genotypes (batch as covariate). ASV in the 5xFAD arm only: noted. iPKR and Eif2s1 arms = D-22."),
"GSE271074": G("INCL", ["FRACT", "SEX", "LABEL", "INDUSTRY"], "Resolved from the paper: both groups carry the Trem2-mKate2 reporter (KI/wt; D-22 background); 'disease' = APP/PS1 tg/wt, 'healthy' = non-transgenic littermates (GEO genotype fields 'wt' / 'wt/ki' are misleading). Microglia sorted by reporter level: low (5 v 5) and mid (5 v 4) fractions from the same mice; high fraction only in disease. About 10 mo. Several co-authors are Denali Therapeutics employees.",
               cells=["S:WB-microglia|Amyloid:APP/PS1 on Trem2-mKate2 KI/wt|Trem2-mKate2 KI/wt littermates|5|5|Trem2-low sorted microglia, about 10 mo, both sexes; mid fraction (5 v 4) from the same mice"], source=FT),
"GSE275326": G("INCL", [], "Microglia isolated from cortex + hippocampus, 3xTg vs WT, control-diet arms, 4 v 4. Lithium-deficient arms not used; the paper's hippocampal snRNA-seq is another dataset. WT strain not stated."),
"GSE277245": G("INCL", ["AGE"], "Hippocampus, 5xFAD vs WT, about 9 mo: two experiments with their own count matrices (3 v 3 each; experiment as covariate). Ripk1-D138N and Zbp1-KO arms = D-22; ZBP1 RIP-seq libraries = X12 part.",
               paper="PMID 40902587 (Immunity 2025; title and first-author match)", source=AB),
"GSE284797": G("INCL", [], "Sample titles show snRNA-seq (not bulk): role set to Secondary. Hippocampus, APP/PS1 vs WT, aCSF-infused arms, 3 v 3, about 12 mo (paper figures). KYL arm not used.",
               cells=["S:HIP|Amyloid:APP/PS1|WT|3|3|snRNA-seq of hippocampus; aCSF-infused arms; about 12 mo"], role="S"),
"GSE286094": G("INCL", ["SMALLN", "ABS"], "scRNA of FACS microglia, 5 mo: Atg7 fl/fl;5xFAD 2 v Atg7 fl/fl (Cre-negative, WT-equivalent) 3. Atg7-cKO arms = D-22."),
"GSE292341": G("INCL", [], "scRNA of hippocampus and hypothalamus, 5xFAD vs WT, 5 mo, 2019 batch: 3 v 3 per region (the 2020 5xFAD batch has no WT). Fructose, DHA and NR arms not used.",
               paper="PMID 42936480 (iScience 2026; title and author match)", source=AB),
"GSE294900": G("EXCL", ["LABEL"], "The AD arm (App NL-G-F;Aldh1l1-GFP with AAV-control, age not given) has no matched WT: the WT astrocyte arms belong to the ageing sub-study (4 and 18 mo, no AAV, another experiment), so genotype is confounded with virus and experiment. Sox9 arms not used.", code="X6"),
"GSE296026": G("EXCL", [], "All 12 libraries are 5xFAD-positive microglia (early or late stage x untreated, LPS or antibiotics x CD11c- or +; one library each): no 5xFAD-negative arm in this series (the negative mice are in GSE296027).", code="X11"),
"GSE296027": G("INCL", ["FRACT", "SMALLN"], "scRNA of CD11c-negative microglia, PBS arms: 5xFAD on Cx3cr1-CreERT2;R26-Confetti 2 v Confetti-only 3 (D-22 background); female. Csf1 arms and the CD11c+ fraction (5xFAD only) not used."),
"GSE316928": G("INCL", ["LABEL", "SMALLN", "RECODE"], "Resolved: 12-mo microglia 'Microglia_1y' (2 mice x 2 libraries) vs 'mg_fad' (3 mice); all samples are annotated C57BL/6, so 5xFAD comes from the names and the paper (5xFAD studied at 12 mo). Cells were isolated from cortex + hippocampus (paper): recoded CTX -> CTX+HIP. The 12-mo astrocytes are AD-only (X6 part); P40 cell-type arms off-topic.",
               cells=["S:CTX+HIP-microglia|Amyloid:5xFAD|WT (C57BL/6)|2|3|sorted microglia, 12 mo; WT = 2 mice x 2 libraries (merge per mouse); 5xFAD from sample names"]),
"GSE324258": G("INCL", [], "scRNA of cortex + hippocampus (combined per mouse), male 5xFAD vs Ctrl (WT per paper), 7 mo, 3 v 3 (DNBelab C4). 5xFAD;Tmem59-cKO arm = D-22. Five authors hold a related patent."),
"GSE350952": G("INCL", ["SMALLN", "NOPAPER"], "Sorted astrocytes, experiment 2: APP/PS1 vs WT, 2 v 2; experiment 1 (APP/PS1 vs CAR-A) and the CAR-A arms not used.",
               paper="None found (PMID 41785364 is another CAR-astrocyte study, from WashU)", source="GEO metadata"),
"PRJDB38435": G("EXCL", [], "Patch-seq of supramammillary neurons projecting to dorsal or ventral dentate gyrus (12 each) plus two 10x libraries, with no genotype labels: the paper profiles SuM subpopulations, not AD vs WT. No isolated AD contrast.", code="X11",
                paper="PMID 41045929 (Neuron 2025; linked on the NGDC project page)", source="NGDC project page + PubMed abstract"),
"PRJEB105099": G("LINK", ["OVERLAP", "LABEL"], "All 7 runs are re-deposited in PRJEB105554 (E-MTAB-16400) with identical read and base counts: count once there. Sex labels differ (all F here, mixed in E-MTAB-16400).", code="X10"),
"PRJEB105554": G("INCL", ["SEXIMB", "NOPAPER"], "E-MTAB-16400: sorted O4+ oligodendrocytes of brain, adult, 3xTg-AD 3 (1 F + 2 M) v WT 4 (3 F + 1 M). ENA gives C57BL/6 as the strain of both groups (3xTg-AD is usually B6;129): check at P3. Same runs as PRJEB105099.",
                 paper="None found (same group's zebrafish study is PMID 40087862)", source="ENA/ArrayExpress metadata"),
"PRJEB32503": G("UNC", ["LABEL"], "12 unlabelled microglia libraries (sample names 1-12). The ENA study title is that of Baik et al. 2019 (Mook-Jung lab), whose RNA-seq covers Aβ-exposed primary microglia (X3) and microglia from 5XFAD mice, so the libraries cannot be assigned. Proposal: ask the authors for the sample sheet; X8 if none.",
                paper="PMID 31257151 (Cell Metab 2019; ENA study title)", source=AB),
"PRJNA1063634": G("INCL", ["POOL", "SMALLN"], "Resolved from the paper: AD model = 5xFAD; MACS microglia and ACSA-2 astrocytes from 6-mo males; each library pools 3 mice; WT vs 'WT AD' (Rack1-intact), 2 v 2 per cell type. Exact control genotype (Cre-negative flox?) to read at P3. Rack1-cKO arms = D-22. GEO mirror GSE256191.",
                   cells=["S:WB-microglia|Amyloid:5xFAD|WT|2|2|MACS microglia, male 6 mo; each library pools 3 mice",
                          "S:WB-astrocytes|Amyloid:5xFAD|WT|2|2|ACSA-2 MACS astrocytes, male 6 mo; each library pools 3 mice"],
                   paper="PMID 41168999 (Adv Sci 2026)", source=FT),
"PRJNA1086227": G("INCL", [], "MACS CD11b+ brain microglia, female App NL-G-F/hTau dKI vs WT, DMSO-vehicle arms (i.p. three times a week for 2.5 mo from 10 mo), about 12.5 mo, 3 v 3. H-151 arms not used.",
                  paper="PMID 39218977 (Exp Mol Med 2024; same lab and design)", source=FT),
"GSE234109": G("INCL", ["INDUSTRY"], "Cortex and hippocampus arrays, male ddY: sham ('Vehicle') 8 v Aβ25–35 i.c.v. 8 per region (paper: a sham-operated group is the control; 'Abeta' = Aβ after vehicle pre-treatment). Propolis arm not used. Run by Yamada Bee Company (GEO submitter; three authors are employees)."),
"GSE137782": G("INCL", [], "Hippocampus, male C57BL/6J, 3 wk after ICV-STZ vs ICV vehicle (2 v 3; one control mouse sequenced on two flow cells, author-confirmed). muMT part off-topic."),
"GSE262426": G("INCL", ["SEX", "ABS"], "snRNA of cortex + hippocampus, App NL-G-F x hMAPT DKI vs C57BL/6J WT, control-diet arms, 11.5 mo, 2 F + 2 M per group. Class kept as Combined, as for GSE221712 (hMAPT-KI is humanised WT tau: second-reviewer item). HFD arms not used. Paper is a bioRxiv preprint."),
"GSE137782:MAVSKO": G("INCL", [], "Hippocampus, 3 wk after ICV-STZ vs ICV vehicle on MAVS-KO (4 v 3; two lanes per animal: merge per animal); D-22 background."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJEB32503'].update(dec='EXCL', code='X8')
D3['PRJEB32503']["note"] += ' Researcher 2026-10-29: excluded: libraries cannot be assigned to groups.'
