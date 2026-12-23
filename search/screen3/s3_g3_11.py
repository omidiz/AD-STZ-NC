# Screen 3 — group 3, batch 11 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO/ENA/CNGB/DDBJ sample
# labels, SRA run metadata (PRJNA1050005), the E-MTAB-2738 SDRF, BioProject and NGDC project pages, the header row of the GSE212606
# cell annotation, methods sections of eight papers and PubMed searches for records without a linked paper.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
FT = "Europe PMC full text"
BOHR = "Bohr lab (NIA intramural); E.F.F. and V.A.B. have CRADA ties with ChromaDex."
D3 = {
"E-MTAB-2738": G("INCL", ["PANEL", "AGE", "REGION", "NONLIT", "ABS"], "Custom neuro-specific ncRNA arrays (1472 ncRNA species), 3xTg-AD vs WT (both from JAX) at 3, 10 and 20 mo, 3 pairs per age (9 v 9). Two-colour design: each array holds one WT and one 3xTg sample, with a dye swap (2 arrays per pair); the 20-mo arrays use another design (A-MTAB-504). Tissue not stated in the SDRF or abstract: verify at P3."),
"GSE214406": G("INCL", ["SEX"], "Hippocampus arrays, 3xTg-AD vs WT, vehicle arms, 18 mo after 5 mo of treatment (WT 7: 4 F + 3 M; 3xTg 8: 4 F + 4 M). UA and 3xTg/Polb+/- arms not used. GEO gives a C57BL6/J background for every group (3xTg-AD is usually B6;129): check at P3. " + BOHR),
"GSE227292": G("INCL", ["BGMIS", "NONLIT"], "Hippocampus, female 3xTg-AD vs C57BL/6J (not the B6;129 background), vehicle arms, 9 mo, 3 v 3; counts + FPKM. Sensitivity only. LP-10d arms not used.",
               paper="PMID 39300597 (J Med Chem 2024; probable — LP-10d tested in 3xTg mice, same institute)", source=AB),
"GSE231332": G("INCL", [], "Hippocampus, female 3xTg vs B6/129 WT: WT vehicle 4 v 3xTg vehicle 8 (two vehicle groups, for navitoclax and D+Q: vehicle type as covariate). ABT263 and D+Q arms not used. The 'Roche' hint is Mayo Clinic Rochester."),
"GSE286571": G("INCL", ["NONLIT"], "Hippocampus, female 3xTg-AD vs B6129SF2/J, control-diet arms, about 9 mo (WT 4 v 3xTg 3); normalized counts + SRA. MCT and ketogenic arms not used; liver part GSE273337 (X9). Public funding (CIHR, NSERC); one author has research funding from and consults for Nestlé Health Science and Cerecin."),
"GSE83996": G("INCL", [], "Hippocampus arrays, male 3xTg-AD-H (homozygous) vs non-Tg WT, 5 mo, 3 v 3. Mth1/Ogg1-DKO arm = D-22."),
"GSE164461": G("INCL", ["SEX"], "Hippocampus, APP/PS1 vs WT littermates, ad-libitum arms, 8 mo (WT 15: 8 F + 7 M; APP/PS1 14: 7 F + 7 M); FPKM xlsx + SRA. Intermittent-fasting arms not used. Same lab and age as GSE164618, other animals."),
"GSE164618": G("INCL", ["SEX"], "Hippocampus, APP/PS1 vs C57BL/6J, standard-feed arms, 8 mo (WT 21: 10 F + 11 M; APP/PS1 22: 11 F + 11 M); FPKM xlsx + SRA. Methionine-restriction arms not used; separate cohort from GSE164461.",
               paper="PMID 39745486 (J Agric Food Chem 2025; probable — 16-wk MR diet from 4 mo in APP/PS1 of both sexes)", source=AB),
"GSE236731": G("INCL", [], "Resolved: the paper names APP23 transgenic (TG) mice for the hippocampal transcriptome; NTG 16 v APP23 19, ad-libitum arms, sampled at ZT0/6/12/18 (time as covariate); DESeq-normalized counts + SRA. TRF arms not used.",
               cells=["P:HIP|Amyloid:APP23|NTG|16|19|ad-libitum arms; sampled at ZT0/6/12/18 (time as covariate); normalized counts + SRA"], source=FT),
"GSE92926": G("INCL", [], "Cortex arrays, male 12 mo: 3xTg-AD-H vs non-Tg (3 v 3) and App NL-G-F/NL-G-F vs App+/+ (3 v 3)."),
"GSE129586": G("INCL", ["NONLIT"], "Pineal gland, male 5xFAD (JAX 34848) vs C57BL/6 bought from Koatech, 4 v 4; processed table + SRA."),
"GSE230240": G("INCL", ["BGMIS", "NONLIT", "AGE", "SMALLN"], "inDrops scRNA of hippocampus, 5xFAD (B6SJL hybrid per GEO) vs C57BL/6 WT: 12 wk 2 v 2 and 20 wk 1 v 1 (age as block); the 24-wk 5xFAD pair has no control and is not used. NextSeq and NovaSeq runs are mixed within groups (platform as covariate). Sensitivity only.",
               cells=["S:HIP|Amyloid:5xFAD (B6SJL)|C57BL/6|3|3|inDrops scRNA; 12 wk 2 v 2 + 20 wk 1 v 1; 24-wk 5xFAD without control not used; mixed NextSeq/NovaSeq"]),
"GSE277483": G("INCL", ["RECODE"], "Prefrontal cortex per the paper (GEO says cortex): recoded CTX -> PFC; 5xFAD vs WT, 6 mo; standard small RNA-seq 7 v 7 and PANDORA-seq 8 v 8 of the same animals: one library type per analysis. The 'Roche' hint is the University of Rochester.",
               cells=["M:PFC|Amyloid:5xFAD|WT|7|7|standard small RNA-seq of prefrontal cortex, 6 mo; PANDORA-seq (8 v 8) on the same animals"]),
"PRJNA1275567": G("UNC", ["LABEL", "NOPAPER"], "Hippocampus, female 12 wk: WT 3, 'OL' 3 and 'C' 3. The BioProject describes an AD-model and faecal-transplant study (Huaqiao University) but names no line, and the 'OL' and 'C' arms are not defined. No paper found. Proposal: pending until a paper or the authors name the model and arms; otherwise X2 (no verifiable AD model)."),
"CNP0001317": G("INCL", [], "Resolved from the paper: the CNGB project holds the AZ1 experiment (WT + vehicle, 5xFAD + vehicle, 5xFAD + AZ1; 8 each): hippocampus of male littermates after 28 d of daily i.p. injections from 7 mo. AZ1 arm not used. Our sample list shows no Dp16 or Usp25 sets: check at P3.",
                cells=["P:HIP|Amyloid:5xFAD|WT littermates (vehicle)|8|8|male; vehicle i.p. (5% DMSO in corn oil) for 28 d from 7 mo; CNGB"], source=FT),
"CNP0004099": G("INCL", [], "Resolved from the paper: hippocampus, male, 7 mo; groups Control, CD2AP-cKO, FAD and FAD;CD2AP-cKO (3 each); FAD = 5xFAD. Exact control genotype (Cre-negative flox or Cre-only) to read at P3. CD2AP-cKO arms = D-22.",
                cells=["P:HIP|Amyloid:5xFAD|Control (Cd2ap-intact)|3|3|male 7 mo; CNGB"], source=FT),
"GSE146400": G("INCL", ["LABEL", "INDUSTRY"], "Cerebral cortex arrays, male ddY, 10 wk: sham 4 v Aβ25–35 i.c.v. 5 (titles G1 and G2; the source field of G2.6 says sham and that of G3.11 says Aβ without Tyr-Trp: titles used). Tyr-Trp arm not used. One author is employed by Nihon Bioresearch Inc. (contract research company).",
               cells=["P:CTX|Abeta-inj:Aβ25–35 i.c.v.|sham (saline)|4|5|array; male ddY, 10 wk; groups from sample titles"]),
"GSE153109": G("INCL", [], "Hippocampus, APPPS1-21 vs WT littermates, both injected with scrambled control oligos, 7 mo, 6 v 6; normalized counts + SRA. Anti-miR-mix arm not used. Three authors hold a pending patent on the miRNA signature."),
"GSE171312": G("INCL", [], "Nanopore direct RNA-seq of left + right hippocampus, App NL-G-F vs C57BL/6J WT, 6 mo, 3 v 3; one WT was run on another device (note at P3). Processed files are modification tables: count genes from the SRA reads."),
"GSE212972": G("INCL", ["AGE"], "Hippocampus arrays, male APP/PS1 vs WT: 8-mo water arms (WT 4 v APP 3) and 9-mo water-washout arms (WT 5 v APP 3); cohort as covariate. Urolithin A arms not used. " + BOHR),
"GSE213122": G("INCL", [], "Ago-bound small RNA (Ago1-4 peptide pull-down) of hippocampus, male human tau45-230 transgenic (Thy1.2 promoter) vs WT, 3 mo, 3 v 3. RISC-bound fraction, not total small RNA: note at synthesis.",
               cells=["M:HIP|Tau:tau45-230 transgenic (Thy1.2)|WT|3|3|Ago-RP-seq (RISC-bound small RNA); male 3 mo"]),
"GSE214917": G("INCL", ["SEX", "AGE", "SMALLN"], "scRNA of whole brain, FAD4T (APPSwe/Ind + PSEN1 M146L/L286V; new line) vs WT at 2 and 8 mo, 1 F + 1 M per genotype per age (2 v 2 per age). Bone-marrow parts X9. Three authors hold patents on the FAD4T model."),
"GSE235489": G("INCL", [], "Hippocampus, female Tg-SwDI vs non-Tg littermates, miR-34a+/+ arms, 5 v 5. miR-34a-KO arms = D-22."),
"GSE236683": G("INCL", ["AGE"], "Cortex, 5xFAD vs WT littermates (C57BL/6J), 5 and 7 mo (3 v 3 each), standard libraries. The A-tailing/RNase R libraries of the same animals are circRNA-enriched (X12 for gene expression)."),
"GSE278032": G("INCL", ["INPUT"], "Resolved: MeRIP input (pre-IP) libraries of hippocampus, 5xFAD (vehicle) vs untreated WT littermates (C57BL/6J, JAX), 4 v 4; raw reads on SRA (GEO holds only peak files): count genes from the input reads. The WT arm had no vehicle. MS1262 arm and m6A-IP libraries not used. Two authors founded biotech companies (Transchromix, Cullgen)."),
"GSE290949": G("INCL", [], "Resolved from the paper: 5xFAD vs WT at 15 mo (amyloid confirmed), hippocampus, 3 v 3; read counts + SRA. Sex not stated.",
               cells=["P:HIP|Amyloid:5xFAD|WT|3|3|bulk RNA-seq of hippocampus, 15 mo; read counts + SRA"]),
"GSE302476": G("UNC", ["LABEL", "ABS"], "GEO organism and platform are rat (GPL25947), while titles and summary say mouse; the probable paper used rats. The AD model is not named: sham-operated controls suggest an injection model (Aβ, D-21, or ICV-STZ). Sham 4 v AD 4; HFD-AD arm not used. Proposal: read the paper's methods (not open access) or ask the authors, then code the class and species.",
               paper="PMID 41587665 (Brain Res Bull 2026; probable — same authors, HFD-aggravated AD, transcriptomic sequencing)", source=AB),
"GSE317499": G("INCL", ["AGE"], "CA2 punched from fresh hippocampal slices, 5xFAD (backcrossed to C57BL/6J) vs 5xFAD-negative WT, 3 and 7 mo (4 v 4 each), one batch; sex per animal not given in GEO."),
"PRJDB38176": G("UNC", ["LABEL", "NOPAPER", "INPUT"], "DDBJ mirror of PRJCA018680 (m6A study, Beijing Institute of Genomics). Hippocampus, male C57BL/6, 5 mo; the AD line is not named. RNA-seq WT 3 (poly(A)) v AD 3 (random-primed): library type follows genotype; MeRIP input WT 2 v AD 2 (same library type). ADKI/ADKO arms = D-22. No paper found. Proposal: ask the GSA submitter for the line and library protocol; then keep the input cell (2 v 2), and the RNA-seq cell only if the library type was in fact the same."),
"PRJDB39384": G("UNC", ["LABEL", "NOPAPER"], "DDBJ mirror of PRJCA046461 (mRNA vaccine against Aβ and tau; Jilin University). Hippocampus, 10-11 mo; groups A, L, T and TL (2-3 per sex) with no WT code, and sex labels differ between the DDBJ and NGDC records. No paper found. Proposal: X6 (no matched WT control) unless the authors show that one group is WT."),
"PRJNA1050005": G("INCL", ["REGION"], "Resolved: SRA sample names give WT 3, AD 3 and EPs 3; the paper names 5xFAD (bred with C57BL/6J); female, 9 mo; brain region not stated. EPs arm not used.",
                  cells=["P:WB|Amyloid:5xFAD|WT|3|3|brain (region not stated), female 9 mo; groups from SRA sample names"],
                  paper="PMID 40252828 (J Adv Res 2026; probable — same group and design: WT, 5xFAD, 5xFAD + EPs)", source=FT),
"PRJNA1173896": G("INCL", [], "Hippocampus, male 5xFAD vs C57BL/6 WT, vehicle-diet arms, 6.5 mo, 5 v 5 (sample names wt-veh and 5f-veh). Capsaicin arm not used."),
"PRJNA1327335": G("INCL", ["LABEL"], "Resolved from the paper: 'A' = male APP/PS1 from the Kunming Institute of Zoology, 9 mo, hippocampus; 'W' presumed WT (the paper does not describe the control group): confirm at P3.",
                  cells=["P:HIP|Amyloid:APP/PS1|WT ('W'; not described in the paper)|3|3|male 9 mo; bulk RNA-seq"]),
"PRJNA972124": G("INCL", ["POOL", "AGE", "SMALLN", "RECODE"], "CA1 microdissected from acute hippocampal slices (paper): recoded HIP -> CA1. Non-HFS slices only (handled like the HFS slices, ex vivo); each library pools CA1 from 3 mice; one pool per genotype at 2 and 6 mo, so the contrast exists only with age as block (as for E-MTAB-1937). Male B6C3F1 background. HFS arms not used. Sensitivity only.",
                 cells=["S:CA1|Amyloid:APP/PS1|WT|2|2|non-HFS acute slices (ex vivo); pools of 3 mice; one pool per genotype at 2 and 6 mo (age as block); male B6C3F1"], source=FT),
"GSE163857": G("INCL", ["SEX"], "MACS CD11b+ brain cells, both sexes: 5xFAD on APOE3-TR vs APOE3-TR (12 v 3) and 5xFAD on APOE4-TR vs APOE4-TR (10 v 5); D-22 background. Human iPSC microglia X3."),
"GSE164415": G("INCL", ["SMALLN"], "Resolved from the paper: 'AD' = 5xFAD; Calhm2 fl/fl vs Calhm2 fl/fl;5xFAD (2 v 2; Cre-negative, WT-equivalent as for GSE115437), 6 mo; microglia freshly isolated from whole brain on a Percoll gradient (not cultured). Cx3cr1-CreER arms = D-22.",
               cells=["S:WB-microglia|Amyloid:5xFAD|Calhm2 fl/fl (Cre-negative)|2|2|Percoll-isolated microglia of whole brain, 6 mo"], source=FT),
"GSE166548": G("INCL", ["SMALLN"], "Smart-seq2 single microglia of prefrontal cortex: female 5xFAD at 7 mo (4 mice) vs C57BL/6J WT at 6-7 mo (2 mice); pseudobulk per mouse. The 5-mo male 5xFAD (3 cells) and the ageing, white/grey-matter, Trem2-KO and Apoe-KO parts are not used."),
"GSE205485": G("INCL", ["SEX", "AGE", "SMALLN"], "Smart-seq2 of sorted Fcrls+/CD11b+/Ly6C- brain microglia, APP/PS1 vs WT, one mouse per sex at 4 and 8 mo (4 v 4 mice, 2 v 2 per age); 4-7 libraries per mouse: aggregate per mouse. miR-155 cKO arms = D-22."),
"GSE207701": G("INCL", ["POOL", "SMALLN"], "Sorted brain-parenchyma immune cells (CD45 int/+), 5xFAD vs Non-Tg, 8 mo, sex-matched; each GEX library pools 3 mice (2 pools per genotype; paper methods). scTCR libraries and meninges (1 v 1, X7) not used.",
               cells=["S:WB-immune (CD45+)|Amyloid:5xFAD|NonTg|2|2|scRNA (+scTCR) of brain parenchyma, 8 mo, sex-matched; pools of 3 mice"], source=FT),
"GSE212606": G("INCL", ["SEX"], "Resolved: the cell annotation of the mouse RNA GSM has Type, Sex and Replicate_ID columns, so animals can be separated; 5xFAD vs WT at 3 mo, 2 M + 2 F each (whole brain). The APOE*4/Trem2*R47H knock-in (a risk-gene model, not a protocol class), the 6- and 21-mo WT arms, ATAC and human parts are not used. The paper cites JAX 034840 (B6SJL hybrid) yet states a C57BL/6 background: check at P3. GEO links PMID 37774676, another paper of the same lab.",
               cells=["S:WB|Amyloid:5xFAD|WT C57BL/6 (3 mo)|4|4|EasySci-RNA single-nucleus, 3 mo, 2 M + 2 F per group; one multiplexed GSM, animals from the cell annotation"],
               paper="PMID 38036784 (Nat Genet 2023)", source=FT),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJNA1275567'].update(dec='EXCL', code='X2')
D3['PRJNA1275567']["note"] += ' Researcher 2026-10-29: excluded: no verifiable AD model.'
D3['GSE302476'].update(dec='PEND', code='')
D3['GSE302476']["note"] += " Researcher 2026-10-29: pending the paper's methods (PMID 41587665, via the university library) for species and model; X2 if unavailable."
D3['PRJDB38176'].update(dec='EXCL', code='X2')
D3['PRJDB38176']["note"] += ' Researcher 2026-10-29: excluded: AD line not named and RNA-seq library type follows genotype.'
D3['PRJDB39384'].update(dec='EXCL', code='X6')
D3['PRJDB39384']["note"] += ' Researcher 2026-10-29: excluded: no WT control group.'
D3['GSE302476'].update(dec='EXCL', code='X2')
D3['GSE302476']["note"] += ' Researcher 2026-10-29 (later): no library access to the paper, so species and model stay unverified: excluded.'
