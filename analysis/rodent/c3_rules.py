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
R("GSE198226", 1, C=r"^\d_WT_cortex", K=r"^\d_AD_cortex", note="2/5/8 mo; age as covariate; counts file named .xls.gz")
R("GSE198226", 2, C=r"^\d_WT_hippocampus", K=r"^\d_AD_hippocampus")
R("GSE206562", 1, C=r"\[TC_\d\]", K=r"\[5C_\d\]", CC=r"^TC_\d$", KC=r"^5C_\d$")
R("GSE206562", 2, C=r"\[TH_\d\]", K=r"\[5H_\d\]", CC=r"^TH_\d$", KC=r"^5H_\d$")
R("GSE211983", 1, C=r"^(?=.*wildtype)(?=.*treatment: water)", K=r"^(?=.*wildtype)(?=.*treatment: nicotine)",
  note="PS1/PS2-DKO arms not used; per-sample files: check content in C4")
R("GSE212972", 1, C=r"^WT_(CTR|WASHOUT)", K=r"^APP-PS1_(CTR|WASHOUT)", note="urolithin arms not used; 8 v 9 mo cohort covariate")
R("GSE214406", 1, C=r"^WT_[FM]_VEH", K=r"^3xTgAD_[FM]_VEH", note="urolithin and PolB arms not used")
R("GSE217430", 1, C=r"^(?=.*Tg2576 -/-)(?=.*treatment: vehicle)", K=r"^(?=.*Tg2576 \+/\+)(?=.*treatment: vehicle)", note="DHA arms not used")
R("GSE217885", 1, C=r"^(?=.*genotype: WT)(?=.*tissue: Cortex)(?=.*treatment: N/A)", K=r"^(?=.*genotype: 5xFAD)(?=.*tissue: Cortex)(?=.*treatment: N/A)",
  note="non-transplanted arms only")
R("GSE217885", 2, C=r"^(?=.*genotype: WT)(?=.*tissue: Hippocampus)(?=.*treatment: N/A)", K=r"^(?=.*genotype: 5xFAD)(?=.*tissue: Hippocampus)(?=.*treatment: N/A)")
R("GSE218728", 1, C=r"^WT, replicate \d+, \d+ months, bulkRNAseq", K=r"^PS19, replicate \d+, \d+ months, bulkRNAseq", note="snRNA-seq and CLEAR arms not used")
R("GSE223376", 1, C=r"genotype: WT_[IO]( \|\||$)", K=r"genotype: Tau_[IO]( \|\||$)", note="TMEM106B KI/KO arms not used; batch covariate")
R("GSE226380", 1, C=r"^(?=.*bulk hippocampal)(?=.*genotype: P301S-)", K=r"^(?=.*bulk hippocampal)(?=.*genotype: P301S\+)", F="cGAS_PS19",
  CC=r'^"?(35|46|55|61|62|68|71)"?$', KC=r'^"?(29|36|43|63|65|77)"?$', note="columns are animal numbers (GEO description cGAS_##); microglia samples not used")
R("GSE227292", 1, C=r"\[Control\d\]", K=r"\[Model\d\]", CC=r"^Control\d$", KC=r"^Model\d$", note="LP-10d arm not used")
R("GSE231332", 1, C=r"^Hippocampus, BL\S*, Veh treated", K=r"^Hippocampus, 3xTg, Veh[DN] treated", note="DQ and NAVI arms not used")
R("GSE231604", 1, C=r"^C[FM]\dInput", K=r"^AD[FM]\dInput", F="input_fraction", note="'data_matrix' files: check in C4 that they hold raw counts")
R("GSE231604", 2, C=r"^C[FM]\dPos", K=r"^AD[FM]\dPos", F="pos_fraction")
R("GSE234109", 1, C=r"^Vehicle_Cortex", K=r"^ABeta_Cortex", note="propolis arms not used")
R("GSE234109", 2, C=r"^Vehicle_Hippocampus", K=r"^ABeta_Hippocampus")
R("GSE235489", 1, C=r"^Non-Tg miR34a\+/\+", K=r"^TgSwDI miR34a\+/\+", note="miR-34a-KO arms not used")
R("GSE242751", 1, C=r"^WT, Batch", K=r"^APP, Batch", note="ApoE4 and double-mutant arms not used; batch covariate")
R("GSE242902", 1, C=r"^C57_\d+M", K=r"^APP/PS1_\d+M", note="3/6/12 mo; age covariate")
R("GSE242902", 2, C=r"^C57_\d+M", K=r"^P301S_\d+M")
R("GSE243110", 1, C=r"^(?=.*genotype: WT)(?=.*\bnoSTIM\b)(?=.*treatment: VEH)", K=r"^(?=.*genotype: T41B)(?=.*\bnoSTIM\b)(?=.*treatment: VEH)",
  note="unstimulated vehicle slices; batch covariate")
R("GSE243650", 1, C=r"^Littermate Controls", K=r"^rTg4510\s+\[", CC=r"^LM[FM]\d", KC=r"^C[FM]\d", note="3TC arm not used")
R("GSE245658", 1, C=r"^WT_HP", K=r"^5xFAD_HP", note="light arms, meninges and LEC not used; GEO holds FPKM only -> counts from FASTQ")
R("GSE245979", 1, C=r"^WT\d", K=r"^Tg\d", F="WT_TG", note="DZ/DIB file not used")
for k, t in ((1, "Cortex"), (2, "Hippocampus"), (3, "Brain_stem"), (4, "Hippocampus_Cortex")):
    R("GSE246244", k, W=rf"tissue: {t} \|\|", C=r"genotype: WT \|\| treatment: saline", K=r"genotype: 5xFAD \|\| treatment: saline", note="2E-treated arm not used")
R("GSE246670", 1, C=r"^Sham irradiated hippocampus from 9-month-old WT", K=r"^Sham irradiated hippocampus from 9-month-old 3xTg", note="X-ray arms not used")
R("GSE246671", 1, C=r"^Sham irradiated hippocampus from\s+17-month-old WT", K=r"^Sham irradiated hippocampus from\s+17-month-old 3xTg")
R("GSE246774", 1, C=r"^Wt_CSP", K=r"^Tau_CSP", assign="unknown",
  note="count columns NSLC434-445 have no key to the GEO samples; needs the key (GEO/authors) before use")
R("GSE248068", 1, C=r"^WT_\d", K=r"^PS19_\d", CC=r'^"?WT_\d_?"?$', KC=r'^"?PS19_\d"?$', note="column 'WT_2_' = WT_2")
R("GSE248245", 1, C=r"genotype: WT( \|\||$)", K=r"genotype: APP/PS1( \|\||$)", note="A2A arms not used")
R("GSE249924", 1, C=r"^Brain, WTCtrl", K=r"^Brain, CAACtrl", CC=r"^WTCtrl\d$", KC=r"^CAACtrl\d$", note="restraint-stress arms not used")
R("GSE250277", 1, C=r"^brain tissue, wild-type, rep", K=r"^brain tissue, Tau transgenic, rep", note="Ch25h-KO arms not used")
R("GSE251888", 1, C=r"treatment: Littermate control", K=r"^(?=.*genotype: rTg4510)(?=.*treatment: Control( \|\||$))",
  note="GEO lists littermates under genotype rTg4510 with treatment 'Littermate control'; nanoligomer and young WT arms not used")
R("GSE254650", 1, C=r"wildtype, chow", K=r"alzheimer, chow", note="western-diet arms not used; sex and cohort covariates")
R("GSE255975", 1, C=r"^CAG::Cre-/Nr1d1fl/fl \(WT\)", K=r"^P301S/CAG::Cre-/Nr1d1fl/fl \(PS19\)", note="Rev-erb-alpha KO arms not used")
R("GSE263411", 1, C=r"^WT_?\d", K=r"^FAD_?\d", CC=r'^"?WT_\d"?$', KC=r'^"?FAD_\d"?$', note="ULK1 arms not used")
R("GSE266470", 1, C=r"^(?=.*Wild-type)(?=.*treatment: Vehicle)", K=r"^(?=.*genotype: 5xFAD)(?=.*treatment: Vehicle)", note="D45113 arms not used")
R("GSE271286", 1, C=r"genotype: Wild-type", K=r"^(?=.*Tg-SwDI)(?=.*treatment: PBS)",
  note="D4F arms not used; xlsx has a library-size row above the header (read the second row in C4)")
R("GSE272663", 1, C=r"^Wild-type; Hippocampus", K=r"^5xFAD; Hippocampus", note="Dp16 arms not used")
R("GSE272691", 1, C=r"\|\| Wild-type; sample", K=r"\|\| 5xFAD; sample", note="Dp16 arms not used")
R("GSE272694", 1, C=r"^HP_WT_Sham", K=r"^HP_5xFAD_Sham", note="tofacitinib and Dp16 arms not used")
R("GSE272744", 1, C=r"^AT_WT", K=r"^AT_FAD", note="PROVISIONAL: AT_ and CG_ are two 3 v 3 library sets; FPKM only in GEO -> counts from FASTQ; pick the set when the paper is checked")
R("GSE274459", 1, C=r"treatment: WT", K=r"treatment: hTau$", CC=r'^"?WT_\d"?$', KC=r'^"?hTau_\d"?$', note="CgA-KO arm not used")
R("GSE275435", 1, C=r"genotype: WT$", K=r"genotype: 5xFAD$", CC=r"^WT_[abc]$", KC=r"^5xFAD_[abc]$", note="Kcnip3-KO arms not used")
R("GSE277245", 1, C=r"^(JZ|SQ)\d+-WT\d", K=r"^(JZ|SQ)\d+-WF\d", CC=r'^"?WT\d"?$', KC=r'^"?WF\d"?$',
  note="two experiments with own count files (experiment covariate); Ripk1, Zbp1 and RIP arms not used")
R("GSE278571", 1, C=r"treatment: Needle pass sham", K=r"treatment: Ctrl virus", note="SynCav1 arms not used")
R("GSE279334", 1, C=r"treatment: WT hippocampus", K=r"treatment: Tau P301S hippocampus", CC=r"^WT\d_count$", KC=r"^Tau\d_count$", note="NR arms not used")
R("GSE281218", 1, C=r"genotype: P301S -/- Tm1c -/-", K=r"genotype: P301S \+/- Tm1c -/-", CC=r"^WT_\d$", KC=r"^PS19_\d$", note="Tia1-cKO arms not used")
