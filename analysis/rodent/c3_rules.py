"""Sample-selection rules for C3 (records C3a marked 'review'). Read by C3b_apply_rules.py; field meanings are in its docstring.
Each rule picks the control and case samples of one analysis cell as recorded in the inventory (Screen3_Cells: n_control v n_case,
Details). Treatment arms, other genotypes, ages or assays that the inventory does not use are left out by the regexes."""
RULES = {}


def R(rec, cell, C="", K="", W="", **kw):
    RULES.setdefault(rec, []).append(dict(cell=cell, C=C, K=K, W=W, **kw))


# ---- batch 1 (overlap tissues) ----
R("GSE103359", 1, C=r"^WT_rep\d+ \|\|", K=r"^THY-Tau22_rep\d+ \|\|", F="S14061", CC=r"^WT_rep\d+ \(raw", KC=r"^THY-Tau22_rep\d+ \(raw",
  note="basal (untrained) arms; S14061 count file")
R("GSE104249", 1, C=r"^Control group", K=r"^Model group", note="HPYD-treated arm not used")
R("GSE104424", 1, C=r"postPlqwtPla", K=r"postPlqTgPla", note="10-mo placebo arms; anle138b arms and 6-mo arms not used")
R("GSE104514", 1, C=r"^mRNA_Wt_Co", K=r"^mRNA_Tg_Co")
R("GSE104514", 2, C=r"^mRNA_Wt_Wh", K=r"^mRNA_Tg_Wh")
R("GSE104514", 3, C=r"^miRNA_Wt_Co", K=r"^miRNA_Tg_Co")
R("GSE104514", 4, C=r"^miRNA_Wt_Wh", K=r"^miRNA_Tg_Wh")
R("GSE107183", 1, C=r"\(control\)", K=r"\(tau\)")
R("GSE109055", 1, C=r"^Hippocampus_WT_vehicle", K=r"^Hippocampus_AD_vehicle", note="NR and Polb arms not used")
R("GSE109055", 2, C=r"^Cortex_WT_vehicle", K=r"^Cortex_AD_vehicle")
R("GSE10908", 1, C=r"^FVB/N, biological", K=r"^female APP, biological", note="females; ADAM10 arms not used")
R("GSE110741", 1, C=r"^APP_WT_", K=r"^APP_TG_")
R("GSE110741", 2, C=r"^TAU_WT_", K=r"^TAU_TG_")
R("GSE111737", 1, C=r"^WT_VEH", K=r"^HIPP_APP_PS1_VEH", note="urolithin arm not used")
R("GSE113141", 1, C=r"^\d+C_WT_Water", K=r"^\d+C_APP_Water", note="MSX-3 arms not used")
R("GSE113141", 2, C=r"^\d+H_WT_Water", K=r"^\d+H_APP_Water")
R("GSE114910", 1, C=r"genotype: WT$", K=r"genotype: PS19$", note="C3aR-KO arms not used")
R("GSE115188", 1, C=r"group: WW", K=r"group: NW", note="ethanol arms (WE, NE) not used")
R("GSE115437", 1, C=r"^RNA-Seq WT", K=r"^RNA-Seq 5XFAD", note="GEO holds FPKM only -> counts from FASTQ")
R("GSE119215", 1, C=r"genotype[^:]*: Ntg", K=r"genotype[^:]*: 5XFAD", CG="GSE119408",
  note="Ntg controls in GSE119408; matrices are sample x gene (transposed)")
R("GSE129015", 1, C=r"^Control", K=r"^AD\b")
R("GSE129051", 1, C=r"^Sham", K=r"^AD\b")
R("GSE135999", 1, C=r"Cortex_WT_CTR_REPLICATE", K=r"Cortex_AD_REPLICATE", note="nicotinamide riboside arms not used")
R("GSE135999", 2, C=r"Hippocampus_WT_CTR_REPLICATE", K=r"Hippocampus_AD_REPLICATE")
R("GSE136861", 1, C=r"^Brain \d+m WT", K=r"^Brain \d+m APP/PS1", note="retina samples not used")
R("GSE137782", 1, C=r"^WT-C-(1|2_\d)$|^WT-C-(1|2_\d) \|\|", K=r"^WT-STZ-\d", lanes=r"_\d$",
  F=r"wt-veh-vs-stz-protein-coding-gene-counts", CC=r'^"?(Veh|WT-C)', KC=r'^"?(STZ|WT-STZ)',
  note="WT-C-2 = one mouse on two flowcells (sum lanes); check which controls the wt-veh-vs-stz file holds")
R("GSE137782:MAVSKO", 1, C=r"^MAVSKO-Veh-\d_\d", K=r"^MAVSKO-STZ-\d_\d", lanes=r"_\d$",
  F=r"4veh-vs-3stz-mavsko-protein-coding-gene-counts", CC=r'^"?Veh\d"?$', KC=r'^"?STZ\d"?$', note="2 lanes per animal (summed in the author file)")
R("GSE142633", 1, C=r"^WT_", K=r"^TG_")
R("GSE144459", 1, C=r"C(12|52)[ _]Hip", K=r"AD(12|52)[ _]Hip", note="blood samples not used")
R("GSE144746", 1, C=r"genotype: wild type \|\| diet: standard diet", K=r"genotype: APP/PS1 transgenic \(A\+Tw\) \|\| diet: standard diet",
  note="western-diet arms not used; batch 0/1 as covariate")
R("GSE144746", 2, C=r"genotype: wild type \|\| diet: standard diet", K=r"genotype: tau P301L transgenic \(AwT\+\) \|\| diet: standard diet")
R("GSE144746", 3, C=r"genotype: wild type \|\| diet: standard diet", K=r"genotype: transgenic for both .* \|\| diet: standard diet")
R("GSE14499", 1, C=r"^Entorhinal cortex, non-transgenic", K=r"^Entorhinal cortex, APP transgenic animals, GFP", note="BDNF arms not used")
R("GSE14499", 2, C=r"^Hippocampus, non-transgenic", K=r"^Hippocampus, APP transgenic animals, GFP")
R("GSE145907", 1, C=r"^WT RNA-Seq", K=r"^APP/PS1 RNA-Seq", CC=r"^WT\d$", KC=r"^APPPS\d$",
  note="sample names repeat in 3 blocks (counts first; take the first block in C4)")
R("GSE149243", 1, C=r"^Ctrl-\d+m-L", K=r"^APP-\d+m-L", note="long-RNA libraries; HT22 cell samples not used")
R("GSE149243", 2, C=r"^Ctrl-\d+m-s", K=r"^APP-\d+m-s")
R("GSE149661", 1, C=r"_WTPBS", K=r"_APPPS1PBS", CC=r"_WTPBS_counts", KC=r"_APPPS1PBS_counts", note="anti-CD8 arm not used")
R("GSE152539", 1, C=r"^wild-type mouse fed with control diet", K=r"^App\[NL-F/NL-F\] mouse fed with control diet", note="high-fat arms not used")
R("GSE153109", 1, C=r"WT control", K=r"^APP control", note="anti-miR arm not used")
R("GSE160151", 1, C=r"treatment: (HA )?control$", K=r"treatment: PS19 (transgene|control)$", note="Lsd1 and rescue arms not used; cohort covariate")
R("GSE161848", 1, C=r"^N-Tg Vehicle", K=r"^Tg Vehicle", note="TPPU arm not used")
R("GSE163878", 1, C=r"^WT_\d", K=r"^TG_\d", assign="transgene",
  note="count columns are Sample1-8 with no key to the GEO samples: genotype from App transgene expression in C4")
R("GSE164798", 1, C=r"^Brain WT sedentary", K=r"^Brain 5xFAD sedentary", note="wheel-running arms not used")
R("GSE165111", 1, C=r"^HIPP_WT_F_H", K=r"^HIPP_3XTGAD_F_H", note="females; JHT arms and males not used")
R("GSE165111", 2, C=r"^BRAIN_WT_F_B", K=r"^BRAIN_3XTgAD_F_B")
R("GSE166393", 1, C=r"^WT\d* \|\|", K=r"^APP\d* \|\|", F=r"mRNA_Expression", CC=r"^WT\d$", KC=r"^APP\d$",
  note="'Expression_Summary' files: check in C4 that they hold raw counts")
R("GSE166393", 2, C=r"^WT\d_miRNA", K=r"^APP\d_miRNA", F=r"MicroRNA_Expression", CC=r"^WT\d$", KC=r"^APP\d$")
R("GSE167601", 1, C=r"^WT_(8M|DMSO)_", K=r"^X3xTG_(8M|DMSO)_", CC=r"^WT_(8M|DMSO)_", KC=r"^3xTG_(8M|DMSO)_",
  note="SCD1-inhibitor arms not used; 'exp_anno' file: check in C4 that it holds raw counts")
for k, area in ((1, "Hippocampus"), (2, "PFC"), (3, "Striatum"), (4, "Amygdala")):
    R("GSE167739", k, W=rf"area: {area}", C=r"genotipe: Non-Carrier", K=r"genotipe: APP/PSEN1", note="young + old; age as covariate")
R("GSE168137", 1, C=r"^BL6_cortex", K=r"^5xFAD_cortex", CC=r"^BL6_cortex", KC=r"^5xFAD;BL6_cortex")
R("GSE168137", 2, C=r"^BL6_hippocampus", K=r"^5xFAD_hippocampus", CC=r"^BL6_hippocampus", KC=r"^5xFAD;BL6_hippocampus")
R("GSE169478", 1, C=r"WT_Normoxia", K=r"P301S_Normoxia", note="hypoxia arms not used")
R("GSE169686", 1, C=r"_Ctrl_\d", K=r"_AD_\d", CC=r"\.(neg|minus)$", KC=r"\.(pos|plus)$", note="3 & 12 mo x 1/3/5 mpi; age and mpi as covariates")
R("GSE174314", 1, C=r"^\d+_WT_[MF] \|\|", K=r"^\d+[_ ]APP_[MF] \|\|", note="FTnKO (APPFCre) arm not used")
R("GSE184855", 1, C=r"^Cortex_WT-V", K=r"^Cortex_TG-V", note="DTMB arms not used")
R("GSE184855", 2, C=r"^Hippocampus_WT-V", K=r"^Hippocampus_TG-V")
R("GSE186414", 1, C=r"C1Q WT TauP301S Neg", K=r"C1Q WT TauP301S Pos", note="C1q-KO arms not used")
R("GSE189693", 1, C=r"^WT-D", K=r"^3xTg-D", note="SCD1-inhibitor arms not used")
R("GSE197591", 1, C=r"^T\d+H_WT_", K=r"^T\d+H_Arc_[FM]", note="C5aR1-KO and C5a-GFAP arms not used; age and sex as covariates")
R("GSE197591", 2, C=r"^T\d+C_WT_", K=r"^T\d+C_Arc_[FM]")
