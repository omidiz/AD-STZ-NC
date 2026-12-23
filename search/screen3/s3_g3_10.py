# Screen 3 — group 3, batch 10 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO sample labels,
# the APP/Tau lines in PMID 39885298 and PubMed title searches.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
J9 = "APP (J9, APPSw,Ind) and Tau (PS19) lines from the paper; "
TG3 = "3xTg-AD vs "
D3 = {
"GSE198014": G("INCL", [], "Cortical snRNA, female PS19 vs Ikbkb+/+ WT (WT 4 v PS19 3). Ikbkb arms = D-22. L.G. founded Aeton Therapeutics."),
"GSE218728": G("INCL", ["ABS", "AGE"], "Hippocampus bulk RNA-seq, PS19 vs WT at 4 and 9 mo (WT 11 v PS19 10). The snRNA part lacks genotype labels (not used); CLEAR-mutant arms = D-22.",
               paper="PMID 37985800 (Nat Neurosci 2024; preprint PMID 36798205)"),
"GSE221856": G("INCL", ["ABS", "SMALLN"], "Resolved from titles: E4 = APOE4-KI, TE4 = P301S on APOE4-KI, A-PE4 = APP/PS1 on APOE4-KI (one sample: not used). Sorted CD45+ cells of cortex + hippocampus, 9.5 mo: TE4 2 v E4 2 ('CD45 Total' libraries; the 'CD45 High' libraries of the same samples and the meninges not used). D-22 background.",
               cells=["S:CTX+HIP-CD45+|Tau:P301S on hAPOE4 KI (TE4)|APOE4-KI (E4)|2|2|scRNA of sorted CD45+ cells, cortex + hippocampus, 9.5 mo; 'CD45 Total' libraries"]),
"GSE222327": G("INCL", [], "Sorted NeuN+ cortical nuclei (bulk), P301S with scrambled-peptide i.p. vs untreated WT, 7-9 mo, 3 v 3 (mild control asymmetry: inactive peptide in the model arm only). Cdk5i arm not used. One author sits on several company SABs."),
"GSE242180": G("INCL", ["ABS", "SMALLN", "INDUSTRY"], "Hippocampal snRNA, PS19 on APOE4-KI vs APOE4-KI, control-diet arms, 9.5 mo, 2 v 2 (D-22 background). GW3965 arms not used. Co-authors affiliated with Denali Therapeutics (same paper as GSE242693)."),
"GSE246090": G("INCL", [], "Hippocampal snRNA (GEO; the paper's frontal cortex data are bulk RNA-seq), female PSUK P301S (Tg/Tg) vs WT, Dap12+/+ arms (WT 5-6 mo, tau 6 mo), 3 v 3. Dap12-KO arm = D-22."),
"GSE254104": G("INCL", ["ABS", "SEX"], "Hippocampal snRNA (GEO), TREM2-WT arms: P301S on APOE4-KI vs APOE4-KI (6 v 6, 3 F + 3 M) and P301S on APOE3-KI vs APOE3-KI (3 v 3, female); D-22 background. TREM2-R47H arms not used; the bulk part (GSE254103) is in vitro.",
               paper="PMID 39353433 (Neuron 2024); PMID 39607927 (Science 2024) reuses the data"),
"GSE255975": G("INCL", [], "Hippocampus bulk, PS19 vs WT (CAG::Cre-negative Nr1d1fl/fl), 10 mo, 5 v 5. Rev-erbα-KO arms = D-22."),
"GSE275386": G("INCL", ["ABS"], "Hippocampus bulk, male P301S on APOE4-KI (TE4) vs APOE4-KI, air-control arms, 9.5 mo (D-22 background). Xenon arm not used."),
"GSE282329": G("INCL", ["ABS", "SEX"], "Hippocampal snRNA, P301S on APOE4-KI x four-core genotypes vs APOE4-KI FCG (3 v 3 per FCG genotype; D-22 background). Cuprizone and TLR7 parts are off-topic."),
"GSE294816": G("INCL", ["ABS"], "Hippocampus bulk, female PS19 vs WT, 8 mo, 4 v 4. p16-KO arms = D-22. The 'Roche' hint is Mayo Clinic Rochester."),
"GSE297721": G("INCL", ["ABS"], "Hippocampal snRNA, male P301S on APOE3-KI vs APOE3-KI, untreated + vehicle arms, about 8-10 mo (D-22 background). APOE3-R136S and TDI arms not used."),
"GSE306235": G("INCL", ["SEX"], "Hippocampal snRNA (an LC projection target), TH-Cre rats, AAV-htauE14 into the LC vs AAV-GFP, 3 F + 3 M per group. Stress / enrichment arms not used. Same group as GSE272794 (LC tissue)."),
"GSE311230": G("INCL", ["ABS"], "Hippocampal snRNA (NeuN+ / PU.1+ nuclei), P301S on floxed-APOE4 KI (TFE4) vs FE4, Irf8-WT arms, 3 v 3 (D-22 background).",
               paper="PMID 42693199 (Nat Neurosci 2026; preprint PMID 41890046)", source=AB),
"GSE313021": G("INCL", ["ABS"], "Hippocampal snRNA, female PS19 (Ch25h+/+) vs WT (Ch25h+/+), 9 mo, 4 v 4. Ch25h-KO arms = D-22. Cohort with GSE313022.",
               paper="PMID 41446190 (bioRxiv 2025; title match)", source=AB),
"GSE314609": G("INCL", ["ABS"], "Hippocampal snRNA, male PS19 vs WT littermates, control-diet arms (diet in titles), about 9.5 mo, 3 v 3. Ketone-ester arms not used. bioRxiv preprint."),
"GSE109055": G("INCL", ["ABS", "AGE"], "Hippocampus and cortex arrays, " + TG3 + "WT, vehicle arms, 22-24 mo, 4 v 4 each. Polb+/- and NR arms not used."),
"GSE144459": G("INCL", ["NONLIT"], "Hippocampus arrays, male " + TG3 + "B6129SF2 WT (separate colony), 12 and 52 wk (8 v 8 each). Blood arrays X9. PMID 35404279 re-analyses the data.",
               paper="PMID 32816243 (Mol Neurobiol 2020)"),
"GSE144746": G("INCL", [], "Hippocampus, female APP/PS1, tau P301L and APP/PS1 x tau P301L vs a shared WT, standard-diet arms. The processed file is batch-corrected VST: use SRA reads. Western-diet arms not used."),
"GSE161904": G("INCL", ["AGE"], "Insular cortex (paper), " + TG3 + "control littermates at 2, 7, 8, 11 and 14 mo (3 v 3 each)."),
"GSE167601": G("INCL", ["NONLIT", "BATCH"], "Hippocampus, female " + TG3 + "WT (B6129S1): 8-mo untreated (4 v 4) and 10-mo ICV-DMSO (4 v 4) cohorts (cohort as covariate). SCDi arms not used. Cohort with GSE189693 (other animals)."),
"GSE168428": G("INCL", ["NONLIT", "AGE"], "Hippocampus, female " + TG3 + "WT (B6;129, JAX) at 3, 8 and 15 mo (4 v 4 each); RPKM matrix + SRA. Sister AppNL-G-F / AppNL-F series under GSE168431."),
"GSE189693": G("INCL", ["NONLIT"], "Hippocampus, female " + TG3 + "WT (B6129S1), 10-mo ICV-DMSO arms, 4 v 4; other animals than GSE167601. SCDi arms not used."),
"GSE246670": G("INCL", [], "Hippocampus, " + TG3 + "WT, sham-irradiated arms, 9 mo, 3 v 3. X-ray arms not used. Cohort with GSE246671."),
"GSE246671": G("INCL", [], "Hippocampus, " + TG3 + "WT, sham-irradiated arms, 17 mo (WT 6 v 3xTg 3). X-ray arms not used."),
"GSE279050": G("INCL", ["SEX"], J9 + "TRAP input (total tissue RNA) of hippocampus and basolateral amygdala, female 9 mo, naive arms, APP/Tau vs Camk2a-Cre;RiboTag controls (5 v 5; D-22 background). Fear-trained arms not used.",
               cells=["S:HIP|Combined:APP (J9) x Tau (PS19) on Camk2a-Cre;RiboTag|Camk2a-Cre;RiboTag|5|5|TRAP input (total RNA); female 9 mo; naive arms",
                      "S:AMY-BLA|Combined:APP (J9) x Tau (PS19) on Camk2a-Cre;RiboTag|Camk2a-Cre;RiboTag|5|5|TRAP input (total RNA); female 9 mo; naive arms"]),
"GSE280199": G("INCL", [], J9 + "TRAP input of hippocampus, female 6 mo, naive arms, on PV-Cre;RiboTag with a shared control (D-22 background). MWM-trained arms not used.",
               cells=["S:HIP|Amyloid:APP (J9) on PV-Cre;RiboTag|PV-Cre;RiboTag|6|5|TRAP input (total RNA); female 6 mo; naive arms; shared control",
                      "S:HIP|Tau:Tau (PS19) on PV-Cre;RiboTag|PV-Cre;RiboTag|6|4|TRAP input (total RNA); female 6 mo; naive arms; shared control",
                      "S:HIP|Combined:APP (J9) x Tau (PS19) on PV-Cre;RiboTag|PV-Cre;RiboTag|6|6|TRAP input (total RNA); female 6 mo; naive arms; shared control"]),
"GSE305112": G("INCL", ["BGMIS", "NONLIT"], "Cortex + hippocampus, female " + TG3 + "C57BL/6J (background mismatch: sensitivity only), 11 mo, 3 v 3; log2TPM on GEO + SRA."),
"GSE35210": G("INCL", ["SMALLN", "AGE"], "Hippocampus, two-colour direct-design arrays, female " + TG3 + "WT (129 x B6) at 3 and 12 mo (2 v 2 each; one technical replicate per contrast): analyse log-ratios."),
"GSE36981": G("INCL", [], "Hippocampus arrays, male homozygous " + TG3 + "non-Tg, 14 mo, 3 v 3. The hemizygous-transgene 3xTg arm is not used."),
"GSE60460": G("INCL", ["ABS"], "Lateral-ventricle SVZ, two-colour arrays (one 3xTg + one WT per array), female " + TG3 + "WT (B6 x 129S), 7 mo, 4 v 4.",
              paper="PMID 26321199 (Cell Stem Cell 2015; title match)", source=AB),
"PRJNA1417811": G("INCL", ["NOPAPER", "BGMIS", "NONLIT"], "Hippocampus, male " + TG3 + "C57BL/6J (background mismatch: sensitivity only), 10 mo, 4 v 4. CRSE arm not used."),
"PRJNA894145": G("INCL", ["NOPAPER", "BGMIS", "NONLIT", "AGE"], "Hippocampus (SOLiD), male " + TG3 + "C57BL (background mismatch: sensitivity only) at 3 and 16 mo (3 v 3 each)."),
"GSE153895": G("INCL", ["ABS", "SMALLN", "INDUSTRY"], "Sorted hippocampal cells (scRNA), male 19-22 mo: TauP301L (homozygous) vs NonTg and PS2APP x TauP301L vs NonTg (NonTg 2). Trem2-KO control (n = 1) and Trem2-KO arm = D-22. Genentech; cohort with GSE181786."),
"GSE181786": G("INCL", ["ABS", "INDUSTRY"], "Sorted hippocampal cells (scRNA), male 20-22 mo: PS2APP vs NonTg (4 v 4) and TauPS2APP vs NonTg (4 v 3). Genentech; cohort with GSE153895."),
"GSE218309": G("INCL", ["RECODE"], "Medial PFC (prelimbic + infralimbic, paper) snRNA, male " + TG3 + "WT (B6;129), air-control arms, 22 wk, 4 v 4: recoded PFC -> mPFC. Alcohol-vapour arms not used.",
               cells=["S:mPFC|Combined:3xTg-AD|B6;129|4|4|snRNA of medial PFC (prelimbic + infralimbic), male 22 wk, air-control arms"]),
"GSE218323": G("INCL", ["NONLIT"], "FACS-sorted neural stem and progenitor cells of the dentate gyrus subgranular zone, juvenile (P35), " + TG3 + "B6129SF2/J WT kept as a separate colony, 3 v 3; normalized abundance on GEO + SRA."),
"GSE261596": G("INCL", ["AGE"], "Hippocampal snRNA (left hippocampus), female " + TG3 + "WT littermates at 6 and 12 mo (3 v 3 each).",
               paper="PMID 40026671 (J Cell Commun Signal 2025; preprint PMID 38826305)"),
"GSE273040": G("EXCL", [], "Patch-seq of single VTA dopamine neurons (33 3xTg v 35 WT cells): titles are cell numbers and no animal identity is recorded, so cells cannot be grouped into independent animals.", code="X7"),
"GSE304499": G("INCL", ["SEX"], "Anterior cortex snRNA, 9 mo, 2 M + 2 F per group: 5xFAD, PS19 and 5xFAD x PS19 vs shared WT littermates (4 v 4 each)."),
}
