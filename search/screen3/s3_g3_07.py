# Screen 3 — group 3, batch 07 (see s3_g3_01.py for the conventions). Read 2026-10-29: fact sheets, grouped GEO sample labels,
# three GEO sample sheets (GSE240950, GSE255965, GSE290076; no expression values) and PubMed title searches.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
FT = "Europe PMC full text"
DEN = "Denali scRNA of forebrain microglia, CMO-tagged per animal, male App KI vs WT, "
DEN2 = "; App KI line not named (probably Denali App-SAA): verify. Gpr34/Trem2-KO arms = D-22. Cohort GSE293040, GSE293041, GSE293116 (SuperSeries GSE293117)."
D3 = {
"GSE195518": G("INCL", ["ABS"], "Sorted CD45+ cells of cortex (scRNA), female 5XFAD vs Syk fl/fl Cre-negative WT, 6 mo, 3 v 3. Cre and Trem2-KO arms = D-22."),
"GSE200942": G("INCL", ["LABEL"], "Resolved: the paper used Tg2576 (not Arctic48) and WT littermates, female, 15 mo; GEO 'genotype' (WT / APP) and the title (_H2O_ / _205_) give the arms; the 'strain' field is wrong (copied C5ar1 / C5a lines). Vehicle arms: WT 5 v Tg2576 4 per region. PMX205 arms not used.",
               cells=["S:CTX|Amyloid:Tg2576|WT littermates|5|4|scRNA of cortex, female 15 mo; vehicle (H2O) arms",
                      "S:HIP|Amyloid:Tg2576|WT littermates|5|4|scRNA of hippocampus, female 15 mo; vehicle (H2O) arms"]),
"GSE205048": G("INCL", ["FRACT", "AGE"], "Laser-captured Cx3cr1-GFP cortical microglia: plaque-distant microglia of APP/PS1-CX3 vs microglia of Cx3cr1+/gfp non-Tg at 4, 8 and 12 mo. The plaque-associated fraction of the same mice is not used for the main contrast."),
"GSE206114": G("INCL", ["ABS", "SMALLN"], "scRNA of cortical border stromal and immune cells, male 5xFAD vs C57BL/6J, 5-7 mo, 2 v 2. The 'SC' hint is not the RNA tissue."),
"GSE206202": G("INCL", ["SMALLN"], "Cerebrum hemisphere scRNA, male APPPS1 (H2O) vs WT littermates, 180 days (APP 3 v WT 2). Spermidine arm not used."),
"GSE208683": G("INCL", ["SMALLN"], "snRNA of brain hemispheres, 5xFAD vs WT, 6 mo, 2 v 2. Cnp-KO arms = D-22. The 'Boehringer' hint is a Boehringer Ingelheim Fonds PhD fellowship."),
"GSE212277": G("INCL", [], "Brain microglia, female 5xFAD (Syk fl/fl Cre-negative) vs WT controls, 20 wk, 4 v 4. Syk-cKO arms = D-22."),
"GSE215439": G("INCL", [], "FACS microglia, female 5xFAD (B6SJL) vs transgene-negative littermates, H2O arms, about 11 mo (5 v 5). Metronidazole arms not used. Same paper as GSE215438.",
               paper="PMID 38719797 (Nat Commun 2024)", source=FT, funding="NIA NIH HHS; NIH HHS", coi="None declared"),
"GSE217885": G("INCL", ["SMALLN"], "Cortex and hippocampus, 5xFAD vs WT littermates, non-transplanted arms (WT 2 v 5xFAD 3). HSPC-transplant arms not used. S.C. co-founded a company on the transplant technology."),
"GSE222257": G("INCL", ["SEX"], "Whole-brain microglia, APP/PS1 vs WT, both p38fl/fl Cre-negative and tamoxifen-fed, 1 F + 3 M per group. Cre arms = D-22."),
"GSE223156": G("INCL", ["ABS"], "Hippocampal microglia (CD45low CD11b+), 5xFAD vs WT, normal-diet arms. PLX3397 repopulation arm not used.",
               paper="PMID 37482204 (Brain Behav Immun 2023; title match)", source=AB),
"GSE227193": G("INCL", ["SEX"], "Hippocampus, 5xFAD vs WT, 7 mo, 3 F + 3 M per group; voom-normalized table + SRA. Casp11-KO arms = D-22."),
"GSE229372": G("INCL", ["FRACT", "RECODE"], "Sorted CD11b+ ROS- myeloid cells of cortex + hippocampus (paper; GEO says brain): recoded WB -> CTX+HIP; 5XFAD vs NTG, 12 mo, 3 v 3. The ROS+ fraction of the same mice is not used. K.A. founded Therini Bio.",
               cells=["S:CTX+HIP-myeloid|Amyloid:5XFAD|NTG|3|3|scRNA of CD11b+ ROS- cells of cortex + hippocampus, 12 mo"]),
"GSE240950": G("INCL", ["SEX"], "Resolved from GSE240950_sampleMetadata.csv: per-sample barcodes give the mice; hippocampus, 10 mo; H2O arms: scRNA microglia WT 6 v Arctic48 6 and snRNA WT 4 v Arctic48 4 (half females). PMX205 arms not used.",
               cells=["S:HIP-microglia|Amyloid:Arctic48|WT|6|6|scRNA of hippocampal microglia, 10 mo, 3 F + 3 M; H2O arms",
                      "S:HIP|Amyloid:Arctic48|WT|4|4|snRNA of hippocampus, 10 mo, 2 F + 2 M; H2O arms"]),
"GSE242751": G("INCL", ["NONLIT"], "Hippocampus, female App NL-G-F (RIKEN) vs C57BL/6J (JAX), 3 mo. ApoE4 arms = D-22."),
"GSE243110": G("INCL", [], "Unstimulated acute hippocampal slices, male T41B (APP Lond/Swe) vs WT B6, vehicle-treated, 16 mo, 4 v 4; stimulated slices of the same mice and BD10-2 arms not used. F.M.L. holds patents on the drug and is a principal of its developer."),
"GSE247390": G("UNC", ["FRACT", "BGMIS", "NOPAPER"], "7-mo arm: 5xFAD;Spp1-GFP microglia only as GFP+ and GFP- fractions (4 + 4) vs total WT microglia without the reporter (4): no matched gate or background. Proposed X11 unless the reviewer accepts GFP- vs total WT as a sensitivity contrast."),
"GSE249440": G("INCL", ["ABS", "FPKM", "SMALLN"], "Brain microglia, rRNA-depleted RNA-seq, 5xFAD vs WT, AAV-EGFP arms; FPKM + SRA. circRNA and PKR-KO arms not used."),
"GSE255004": G("UNC", ["AGE"], "WT mice exist only under 20 or 40 Hz flicker (1 h); 5xFAD under the same and other exposures. A genotype contrast is possible only under a common active exposure. Proposal: a sensitivity cell with the exposure fixed, not part of the main signature. A.C.S. holds shares in Cognito Therapeutics."),
"GSE255965": G("INCL", ["ABS", "SEX"], "Resolved from the Split-seq sample sheet: 5xFAD 4 v WT 4 (2 F + 2 M), 8 mo; per mouse a single-cell library of the right cortex + hippocampus and single-nucleus libraries of the left cortex and left hippocampus.",
               cells=["S:CTX+HIP|Amyloid:5xFAD|C57BL/6J|4|4|Split-seq single-cell, right cortex + hippocampus, 8 mo, 2 F + 2 M",
                      "S:CTX|Amyloid:5xFAD|C57BL/6J|4|4|Split-seq single-nucleus, left cortex, 8 mo",
                      "S:HIP|Amyloid:5xFAD|C57BL/6J|4|4|Split-seq single-nucleus, left hippocampus, 8 mo"]),
"GSE263789": G("INCL", ["ABS", "SMALLN"], "Stereo-seq sections: at 3 mo each chip carries one App NL-G-F and one WT hemisphere (2 chips: 2 v 2); the 18-mo arm has one WT section (not used)."),
"GSE266033": G("INCL", ["SMALLN", "SEX"], "Hippocampal scRNA, sham-operated 5xFAD vs WT littermates, 12 mo, 2 v 2 (1 F + 1 M). Stroke arms not used."),
"GSE266470": G("INCL", ["INDUSTRY"], "Microdissected hippocampus, 5xFAD vs WT C57BL/6J, vehicle arms, 12 mo, 8 v 8; raw counts xlsx + SRA. Dendrimer arms not used. Co-authors include the CEO of Ashvattha Therapeutics (dendrimer developer)."),
"GSE267137": G("INCL", [], "Sorted brain microglia and CD206+ BAMs (scRNA), App NL-G-F vs WT (Fit2-WT), 6 mo, 4 v 4. Fit2-mutant arms = D-22."),
"GSE269314": G("INCL", [], "MACS CD11b+ cells of bilateral hippocampus, female APP/PS1 vs WT (no knock-down). Slc11a2-KD arms = D-22.",
               paper="PMID 39334471 (J Neuroinflammation 2024; preprint PMID 38978579)"),
"GSE272781": G("INCL", [], "Immunopanned microglia of cortex + hippocampus, APP/PS1 vs WT littermates, 9 mo, 3 v 3. Cx43-cKO arm = D-22."),
"GSE273690": G("INCL", ["ABS", "FRACT"], "Neocortex snRNA: DAPI+ nuclei (all) of 5xFAD vs Cx3cr1-Cre (Adgrg1 WT), 6 mo, 6 v 6; the NeuN- fraction of the same mice is not used for the main contrast. Adgrg1-cKO arms = D-22."),
"GSE274896": G("INCL", ["SEX"], "TRAP translatome of cortical microglia (GEO), 5xFAD vs Cx3cr1-CreERT2;eGFP-L10a, 6 mo, 3 F + 3 M per group. Spi1 and CSF1Ri arms not used. One author advises Genentech."),
"GSE276656": G("INCL", ["ABS", "FRACT"], "10x multiome RNA of FANS-sorted mPFC engram nuclei, APP/PS1 vs WT, 10 mo, 3 v 3. OSK arm not used; ATAC X12."),
"GSE277167": G("INCL", [], "Acutely isolated whole-brain CD11b+ microglia, female APP/PS1 (APdE9) vs non-Tg, 13 mo. The cortex part has one non-Tg sample (X7 for that part); P522R arms = D-22."),
"GSE287555": G("EXCL", ["POOL"], "One scRNA library per genotype, each a pool of 3 mice (paper): 1 unit per group. TCR libraries and the Cd3e-KO arm not used. The 'Takeda' hint is the Takeda Science Foundation.", code="X7"),
"GSE290076": G("INCL", ["LABEL"], "Resolved from GSE290076_samples_description_barcode.tsv: libraries are barcoded per mouse; 5xFAD IgG-injected vs WT PBS-injected (both control injections); sequencing batches 5-10 contain both genotypes. Mouse 2618 is 'IgG' in its name but 'CD38' in the description: leave out. Anti-CD38 arms not used. M.S. co-founded ImmunoBrain.",
               cells=["P:CTX|Amyloid:5xFAD|WT (PBS-injected)|7|6|bulk cortex, barcoded per mouse; 5xFAD IgG-injected",
                      "P:HIP|Amyloid:5xFAD|WT (PBS-injected)|6|6|bulk hippocampus, barcoded per mouse; 5xFAD IgG-injected"]),
"GSE291239": G("INCL", ["NOPAPER", "SEXIMB"], "Sorted brain astrocytes and microglia, App NL-G-F vs WT (WT 1 F / 3 M vs KI 4 F / 1 M); outlier-removed normalized tables + SRA."),
"GSE292137": G("INCL", ["SMALLN"], "Hippocampus snRNA: 3-mo 5XFAD 2 v 3-mo WT 2 (titles). The 2-mo 5XFAD and the 4-mo CA1 AAV arms are not used (their control vectors differ)."),
"GSE292822": G("INCL", ["POOL", "SMALLN"], "Frontal cortex snRNA of three cell-type-restricted APP lines (CaMKII 6 mo, Vglut1 9 mo, Gad2 24 mo) vs their controls; each sample pools 2 mice (2 v 2 pools per line)."),
"GSE293040": G("INCL", ["NOPAPER", "INDUSTRY"], DEN + "4 mo (WT 6 v KI 5)" + DEN2),
"GSE293041": G("INCL", ["NOPAPER", "INDUSTRY"], DEN + "8 mo (6 v 6)" + DEN2),
"GSE293116": G("INCL", ["NOPAPER", "INDUSTRY"], DEN + "17 mo (6 v 6)" + DEN2),
"GSE296768": G("INCL", ["AGE"], "Forebrain microglia scRNA, male 5xFAD vs WT at 3, 6 and 8 mo (1-2 per age). Cd28-cKO arms = D-22. Same paper as GSE274896."),
"GSE299030": G("INCL", ["ABS"], "CD11b+ brain myeloid cells, 5xFAD vs WT, no-stress arms, 3 v 3; the series file is a DESeq2 table: use SRA reads. Stress arms not used.",
               paper="PMID 41421732 (Brain Behav Immun 2026; title match)", source=AB),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['GSE247390'].update(dec='EXCL', code='X11')
D3['GSE247390']["note"] += ' Researcher 2026-10-29: excluded: no matched gate or background.'
D3['GSE255004'].update(dec='INCL', code='', role="S", cells=["S:HIP|Amyloid:5xFAD|WT|15|24|SENSITIVITY ONLY: both genotypes under 20 or 40 Hz flicker 1 h (exposure fixed)", "S:VCX|Amyloid:5xFAD|WT|14|24|SENSITIVITY ONLY: both under flicker"])
D3['GSE255004']["note"] += ' Researcher 2026-10-29: sensitivity cell with the exposure fixed (both genotypes under the same flicker); not in the main signature.'
