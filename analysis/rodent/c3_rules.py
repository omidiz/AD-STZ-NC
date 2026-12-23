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
R("GSE110741", 1, C=r"^APP_WT_", K=r"^APP_TG_", expect_cols="24v22", note="count file lacks 2 APP-TG samples (24 v 22 analysable)")
R("GSE110741", 2, C=r"^TAU_WT_", K=r"^TAU_TG_")
R("GSE111737", 1, C=r"^WT_VEH", K=r"^HIPP_APP_PS1_VEH", note="urolithin arm not used")
R("GSE113141", 1, C=r"^\d+C_WT_Water", K=r"^\d+C_APP_Water", note="MSX-3 arms not used")
R("GSE113141", 2, C=r"^\d+H_WT_Water", K=r"^\d+H_APP_Water")
R("GSE114910", 1, C=r"genotype: WT$", K=r"genotype: PS19$", note="C3aR-KO arms not used")
R("GSE115188", 1, C=r"group: WW", K=r"group: NW", note="ethanol arms (WE, NE) not used")
R("GSE115437", 1, fastq=True, C=r"^RNA-Seq WT", K=r"^RNA-Seq 5XFAD", note="GEO holds FPKM only -> counts from FASTQ")
R("GSE119215", 1, transposed=True, F=r"genesERC", C=r"genotype[^:]*: Ntg", K=r"genotype[^:]*: 5XFAD", CG="GSE119408",
  note="Ntg controls in GSE119408 (its matrix must be downloaded too); matrices are sample x gene (transposed)")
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
R("GSE161848", 1, drop=True, C=r"^N-Tg Vehicle", K=r"^Tg Vehicle", note="NanoString nCounter panel (GPL28383): targeted panel, not genome-wide -> supporting only (PANEL), not in the DE meta-analysis")
R("GSE163878", 1, fastq=True, C=r"^WT_\d", K=r"^TG_\d",
  note="Ion Torrent; the GEO count columns Sample1-8 have no key to the GEO samples -> counts from FASTQ (changed 2026-11-15; was C4-ASSIGN)")
R("GSE164798", 1, C=r"^Brain WT sedentary", K=r"^Brain 5xFAD sedentary", CC=r"_wt_A_", KC=r"_tg_A_",
  note="wheel-running arms not used; sedentary = group A in the column names (GEO description)")
R("GSE165111", 1, C=r"^HIPP_WT_F_H", K=r"^HIPP_3XTGAD_F_H", note="females; JHT arms and males not used")
R("GSE165111", 2, C=r"^BRAIN_WT_F_B", K=r"^BRAIN_3XTgAD_F_B")
R("GSE166393", 1, C=r"^WT\d* \|\|", K=r"^APP\d* \|\|", F=r"mRNA_Expression", CC=r"^WT\d$", KC=r"^APP\d$",
  note="'Expression_Summary' files: check in C4 that they hold raw counts")
R("GSE166393", 2, C=r"^WT\d_miRNA", K=r"^APP\d_miRNA", F=r"MicroRNA_Expression", CC=r"^WT\d$", KC=r"^APP\d$")
R("GSE167601", 1, C=r"^WT_(8M|DMSO)_", K=r"^X3xTG_(8M|DMSO)_", CC=r"^WT_(8M|DMSO)_", KC=r"^3xTG_(8M|DMSO)_",
  note="SCD1-inhibitor arms not used; 'exp_anno' file: check in C4 that it holds raw counts")
for k, area in ((1, "Hippocampus"), (2, "PFC"), (3, "Striatum"), (4, "Amygdala")):
    R("GSE167739", k, W=rf"area: {area}", C=r"genotipe: Non-Carrier", K=r"genotipe: APP/PSEN1", colkey=r"Sample\.(\d+)", note="young + old; age as covariate")
R("GSE168137", 1, C=r"^BL6_cortex", K=r"^5xFAD_cortex", colkey=r"_(cortex_\d+mon_[a-z]+_\d+)$")
R("GSE168137", 2, C=r"^BL6_hippocampus", K=r"^5xFAD_hippocampus", colkey=r"_(hippocampus_\d+mon_[a-z]+_\d+)$",
  note="groups from GEO metadata: some count-file column names carry the wrong genotype (e.g. BL6_hippocampus_8mon_Male_299 is 5xFAD)")
R("GSE169478", 1, C=r"WT_Normoxia", K=r"P301S_Normoxia", note="hypoxia arms not used")
R("GSE169686", 1, C=r"_Ctrl_\d", K=r"_AD_\d", CC=r"\.(neg|minus)$", KC=r"\.(pos|plus)$", note="3 & 12 mo x 1/3/5 mpi; age and mpi as covariates")
R("GSE174314", 1, C=r"^\d+_WT_[MF] \|\|", K=r"^\d+[_ ]APP_[MF] \|\|", note="FTnKO (APPFCre) arm not used")
R("GSE184855", 1, C=r"^Cortex_WT-V", K=r"^Cortex_TG-V", note="DTMB arms not used")
R("GSE184855", 2, C=r"^Hippocampus_WT-V", K=r"^Hippocampus_TG-V")
R("GSE186414", 1, fastq=True, C=r"C1Q WT TauP301S Neg", K=r"C1Q WT TauP301S Pos", note="GEO count matrix has no gene IDs (rows unlabelled) -> counts from FASTQ; C1q-KO arms not used")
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
R("GSE214406", 1, drop=True, C=r"^WT_[FM]_VEH", K=r"^3xTgAD_[FM]_VEH", note="NanoString nCounter panel (GPL32670): targeted panel -> supporting only (PANEL)")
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
R("GSE231604", 1, C=r"^C[FM]\dInput", K=r"^AD[FM]\dInput", F="input_fraction", CC=r"^C[FM][2-4]_Input_S\d+\(raw\)", KC=r"^AD[FM]\d_Input_S\d+\(raw\)", note="'data_matrix' files: check in C4 that they hold raw counts")
R("GSE231604", 2, C=r"^C[FM]\dPos", K=r"^AD[FM]\dPos", F="pos_fraction", CC=r"^C[FM]\d_Pos_S\d+\(raw\)", KC=r"^AD[FM]\d_Pos_S\d+\(raw\)")
R("GSE234109", 1, C=r"^Vehicle_Cortex", K=r"^ABeta_Cortex", note="propolis arms not used")
R("GSE234109", 2, C=r"^Vehicle_Hippocampus", K=r"^ABeta_Hippocampus")
R("GSE235489", 1, C=r"^Non-Tg miR34a\+/\+", K=r"^TgSwDI miR34a\+/\+", note="miR-34a-KO arms not used")
R("GSE242751", 1, C=r"^WT, Batch", K=r"^APP, Batch", note="ApoE4 and double-mutant arms not used; batch covariate")
R("GSE242902", 1, C=r"^C57_\d+M", K=r"^APP/PS1_\d+M", note="3/6/12 mo; age covariate")
R("GSE242902", 2, C=r"^C57_\d+M", K=r"^P301S_\d+M")
R("GSE243110", 1, C=r"^(?=.*genotype: WT)(?=.*\bnoSTIM\b)(?=.*treatment: VEH)", K=r"^(?=.*genotype: T41B)(?=.*\bnoSTIM\b)(?=.*treatment: VEH)",
  note="unstimulated vehicle slices; batch covariate")
R("GSE243650", 1, fastq=True, C=r"^Littermate Controls", K=r"^rTg4510\s+\[",
  note="3TC arm not used; the GEO xlsx count file could not be read -> counts from FASTQ (changed 2026-11-15)")
R("GSE245658", 1, fastq=True, C=r"^WT_HP", K=r"^5xFAD_HP", note="light arms, meninges and LEC not used; GEO holds FPKM only -> counts from FASTQ")
R("GSE245979", 1, C=r"^WT\d", K=r"^Tg\d", F="WT_TG", note="DZ/DIB file not used")
for k, t in ((1, "Cortex"), (2, "Hippocampus"), (3, "Brain_stem"), (4, "Hippocampus_Cortex")):
    R("GSE246244", k, W=rf"tissue: {t} \|\|", C=r"genotype: WT \|\| treatment: saline", K=r"genotype: 5xFAD \|\| treatment: saline", note="2E-treated arm not used")
R("GSE246670", 1, C=r"^Sham irradiated hippocampus from 9-month-old WT", K=r"^Sham irradiated hippocampus from 9-month-old 3xTg", note="X-ray arms not used")
R("GSE246671", 1, C=r"^Sham irradiated hippocampus from\s+17-month-old WT", K=r"^Sham irradiated hippocampus from\s+17-month-old 3xTg")
R("GSE246774", 1, fastq=True, C=r"^Wt_CSP", K=r"^Tau_CSP",
  note="the GEO count columns NSLC434-445 have no key to the GEO samples -> counts from FASTQ (changed 2026-11-15; was special)")
R("GSE248068", 1, fastq=True, C=r"^WT_\d", K=r"^PS19_\d", CC=r'^"?WT_\d_?"?$', KC=r'^"?PS19_\d"?$', note="GEO table holds lncRNA/repeat features only (lncRNA-seq) -> gene counts from FASTQ; column 'WT_2_' = WT_2")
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
R("GSE272744", 1, fastq=True, C=r"^CG_WT", K=r"^CG_FAD", note="CG_ = standard libraries (AT_ = A-tailing/RNase R circRNA libraries, not used, as in GSE236683); FPKM only in GEO -> counts from FASTQ")
R("GSE274459", 1, C=r"treatment: WT", K=r"treatment: hTau$", CC=r'^"?WT_\d"?$', KC=r'^"?hTau_\d"?$', note="CgA-KO arm not used")
R("GSE275435", 1, C=r"genotype: WT$", K=r"genotype: 5xFAD$", CC=r"^WT_[abc]$", KC=r"^5xFAD_[abc]$", note="Kcnip3-KO arms not used")
R("GSE277245", 1, C=r"^(JZ|SQ)\d+-WT\d", K=r"^(JZ|SQ)\d+-WF\d", CC=r'^"?WT\d"?$', KC=r'^"?WF\d"?$',
  note="two experiments with own count files (experiment covariate); Ripk1, Zbp1 and RIP arms not used")
R("GSE278571", 1, C=r"treatment: Needle pass sham", K=r"treatment: Ctrl virus", note="SynCav1 arms not used")
R("GSE279334", 1, C=r"treatment: WT hippocampus", K=r"treatment: Tau P301S hippocampus", CC=r"^WT\d_count$", KC=r"^Tau\d_count$", note="NR arms not used")
R("GSE281218", 1, C=r"genotype: P301S -/- Tm1c -/-", K=r"genotype: P301S \+/- Tm1c -/-", CC=r"^WT_\d$", KC=r"^PS19_\d$", note="Tia1-cKO arms not used")
R("GSE281343", 1, C=r"^Hippocampus, WT", K=r"^Hippocampus, 5xFAD", CC=r"^WT\d$", KC=r"^5xFAD\d$", note="xlsx: notes above the header; raw counts in columns B-G (edgeR-normalised H-M not used)")
R("GSE281803", 1, C=r"_Sham_", K=r"_STZSal_", CC=r"_Sham_", KC=r"_STZSal_", note="rat; intranasal DFO arm not used")
R("GSE283678", 1, C=r"^GH_WT", K=r"^GH_Co", note="group-housed only; social-isolation and enriched-environment arms not used")
R("GSE283790", 1, C=r"WT-mCherry", K=r"5xFAD-mCherry", note="columns are library letters (GEO description 'Library name'); i-betaARK arms not used")
R("GSE286035", 1, C=r"^6m-WT", K=r"^6m-5xFAD", CC=r"^WT-6M-\d$", KC=r"^5xFAD-6M-\d$", note="xlsx: notes above the header; raw counts in columns B-G")
R("GSE286571", 1, fastq=True, C=r"WT, Control diet", K=r"3xTG, Control diet", note="GEO holds normalised counts only -> counts from FASTQ; ketogenic and MCT arms not used")
R("GSE290076", 1, meta=False, CC=r"_WT_CTX_PBS", KC=r"_FAD_CTX_IgG", expect_cols="9v8", note="GEO samples are barcoded pools; groups from the per-mouse columns (9 v 8 CTX, 8 v 8 HIP; inventory n came from the pool descriptions); anti-CD38 arm not used")
R("GSE290076", 2, meta=False, CC=r"_WT_HIPP_PBS", KC=r"_FAD_HIPP_IgG", expect_cols="8v8")
R("GSE290305", 1, C=r"^Hippocampus_WT_W\d+_RNAseq", K=r"^Hippocampus_NLGF_W\d+_RNAseq", CC=r"^T\d+_WT_[FM]\d", KC=r"^T\d+_NLGF_[FM]\d",
  note="3/8/24 wk; age and sex covariates")
R("GSE290949", 1, C=r"^Hippocampus of WT mouse", K=r"^Hippocampus of AD mouse", CC=r"^WT\d_Aligned", KC=r"^AD\d_Aligned")
R("GSE294261", 1, C=r"^male-WT-PBS", K=r"^male-WT-Tau", note="ACSS2-KO arms and females not used")
R("GSE294331", 1, C=r"^PBS injected control diet", K=r"^Tau injected control diet", note="acetate-diet arms not used")
R("GSE294816", 1, C=r"^(?=.*p16 ge\w*: wildtype)(?=.*ps19 ge\w*: wildtype)", K=r"^(?=.*p16 ge\w*: wildtype)(?=.*ps19 ge\w*: PS19)", note="p16-KO arms not used")
R("GSE296390", 1, C=r"^Hippocampal tissue, WT, biol", K=r"^Hippocampal tissue, 5xFAD, biol", note="p75NTR-KO arms not used")
R("GSE298505", 1, C=r"genotype: Control, wild type", K=r"genotype: (High|Low) PS19", note="high- and low-pathology PS19 combined; CK2a' arms not used")
R("GSE300348", 1, C=r"- WT genotype", K=r"- APP NLGF genotype", note="p16-KO arms not used")
R("GSE301092", 1, C=r"^WT-\d+[FM]", K=r"^PS19-\d", note="P2rx7-KO arms not used")
R("GSE304212", 1, W=r"tissue: brain", C=r"^(?=.*genotype: B6129SF2/J)(?=.*treatment: (Vehicle|Untreated), week 8)",
  K=r"^(?=.*genotype: 3xTg-AD)(?=.*treatment: Vehicle, week 8)", note="brain only (blood samples not used); CBD arms not used")
R("GSE304521", 1, C=r"^Hippocampus, control (vehicle )?(female|male)", K=r"^Hippocampus, Alzheimer (vehicle )?(female|male)",
  note="vehicle (batch 1) + untreated (batch 2); batch covariate; C-176, Rela-cKO and poly(I:C) arms not used")
R("GSE305471", 1, C=r"^NTg_[fm]", K=r"^PS19_[fm]", note="PS19 x Cx3cr1 arm not used")
R("GSE306976", 1, C=r"genotype: WT", K=r"genotype: hAPP-J20", note="15 & 24 wk (batch); 'Read_Quantification_Summary' xlsx: check in C4 that it holds raw counts")
R("GSE309404", 1, C=r"^NTg, Non-inj", K=r"^Tg, Non-inj", note="sIL10ra and sIL4r arms not used")
R("GSE314708", 1, fastq=True, C=r"^WT_CX", K=r"^5xFAD_CX", note="processed csv holds fold changes and group averages: per-sample values only if present further right, else counts from FASTQ; TFEB arms not used")
R("GSE314708", 2, fastq=True, C=r"^WT_HP", K=r"^5xFAD_HP")
R("GSE327618", 1, C=r"vehicle-injected WT", K=r"vehicle-injected 5xFAD", CC=r"^WT_Veh_\d", KC=r"^5xFAD_Veh_\d", note="QA arm not used")
R("GSE329819", 1, C=r"^WT_NC_", K=r"^APP_NC_", CC=r"^WT_NC_C\d+_L_H_count$", KC=r"^APP_NC_C\d+_L_H_count$",
  note="'all_compare' file: per-sample count columns used; shRNA/OE arms not used")
R("GSE333191", 1, fastq=True, C=r"genotype: WT", K=r"genotype: PS19\+/-", note="GEO holds normalised values ('.norm') -> counts from FASTQ")
R("GSE342347", 1, C=r"^Brain, WT, vehicle", K=r"^Brain, 5xFAD, vehicle", CC=r'^"?WT_', KC=r'^"?TG_', note="itaconate arm (ITA_) not used")
R("GSE347042", 1, C=r", HPC, WT, shScr,", K=r", HPC, 5xFAD, shScr,", note="AAV-shScramble arms; human samples and H2A.Z.1-KD arms not used; batch covariate")
R("GSE36237", 1, C=r"^(?=.*tissue: Hippocampus)(?=.*genotype[^:]*: Tg-)(?=.*Vehicle)", K=r"^(?=.*tissue: Hippocampus)(?=.*genotype[^:]*: Tg\+)(?=.*Vehicle)", note="PDE9-inhibitor arms not used")
R("GSE36237", 2, C=r"^(?=.*tissue: Prefrontal)(?=.*genotype[^:]*: Tg-)(?=.*Vehicle)", K=r"^(?=.*tissue: Prefrontal)(?=.*genotype[^:]*: Tg\+)(?=.*Vehicle)")
R("GSE36981", 1, C=r"genotype: non-Tg", K=r"genotype: 3xTg-Homo", note="heterozygous arm not used")
R("GSE50521", 1, C=r"genotype[^:]*: wild-type", K=r"genotype[^:]*: 5xFAD \|\|", note="eIF2a-S51A arms not used")
R("GSE52022", 1, C=r"genotype: littermate", K=r"genotype: AD mutant", note="4 & 8 mo; age covariate")
R("GSE53480", 1, C=r"^Wild-type control mouse", K=r"^Tg\d+ control mouse", note="AAV-TFEB arms not used")
R("GSE56772", 1, C=r"genotype: (DN|tTA alone)", K=r"genotype: Tg4510", note="1.7-10.8 mo; age covariate")
R("GSE60911", 1, C=r"genotype/variation: wild type", K=r"genotype/variation: 3XTG-POLB\+/\+", note="PolB+/- arms not used")
for k, src in ((1, "HIP"), (3, "Cortex"), (5, "Cerebellum")):
    R("GSE64398", k, W=rf"^[^|]*\|\| {src} \|\|", C=r"^(?=.*genotype: WILD)(?=.*grown with: (TAS10|TPM))", K=r"genotype: HET_TASTPM",
      note="WT littermates of the TAS10 and TPM lines; 8-72 wk (age covariate); HO_TASTPM, TAS10 and TPM arms not used")
    R("GSE64398", k + 1, W=rf"^[^|]*\|\| {src} \|\|", C=r"^(?=.*genotype: WILD)(?=.*grown with: TAU)", K=r"genotype: TAU( \|\||$)")
R("GSE67306", 1, C=r"^Hippocampus_WT_Con", K=r"^Hippocampus_APPS_Con", note="ibuprofen arms not used")
for gse in ("GSE74437", "GSE74438"):
    R(gse, 1, W=r"tissue: frontal cortex", C=r"^(?=.*genotype: WT)(?=.*treatment: PBS)", K=r"^(?=.*genotype: APPPS1)(?=.*treatment: PBS)", note="ASO arms not used")
    R(gse, 2, W=r"tissue: hippocampus", C=r"^(?=.*genotype: WT)(?=.*treatment: PBS)", K=r"^(?=.*genotype: APPPS1)(?=.*treatment: PBS)")
R("GSE77574", 1, C=r"genotype: WT_WT", K=r"genotype: WT_5xfAD", note="Rag2-KO arms not used")
R("GSE89979", 1, C=r"^Mouse WT \(PS19\)", K=r"^Mouse Tau Tg \(PS19\)", note="3/6/9/12 mo; age covariate")
for k, t in ((1, "hippocampus"), (2, "cortex"), (3, "cerebellum"), (4, "stem")):
    R("GSE90693", k, W=rf"tissue: {t}", C=r"transgenic: Wt", K=r"transgenic: Tg", note="FVB/B6/DBA F1 (strain covariate); 3 & 6 mo")
R("GSE93678", 1, C=r"Hippocampus, WT, vehicle", K=r"Hippocampus, AD, vehicle", CC=r"^tags/WT_\d \(", KC=r"^tags/AD_\d \(",
  note="HOMER table: per-sample tag-count columns; CAD-31 arms (_031_) not used")
R("GSE104775", 1, C=r"genotype: WT", K=r"genotype: 5xFAD( \|\||$)", note="BAC-TREM2 arms not used; age and sex covariates")
R("GSE106643", 1, C=r"^OB_WT_", K=r"^OB_TG", note="2 & 6 mo")
R("GSE109226", 1, C=r"genotype[^:]*: wildtype", K=r"genotype[^:]*: P301S mouse", note="TIA1-het arms not used")
for k, (t, case, ctl, lib) in enumerate([(t, c, ctl, lib) for lib in ("mRNA", "miRNA") for c, ctl in (("Nic", "TA"), ("NAWD", "TA"), ("NLWD", "TAL"))
                                         for t in ("MHb", "IPN", "NAc")], 1):
    R("GSE117069", k, fastq=True, C=rf"^{t}_{lib}_{ctl}\d", K=rf"^{t}_{lib}_{case}\d",
      note="GEO holds DE tables only -> counts from FASTQ" if k == 1 else "")
R("GSE118523", 1, fastq=True, C=r"genotype: non-transgenic", K=r"genotype: transgenic \(TAU58/2\)", note="3 & 10 mo; GEO holds FPKM only -> counts from FASTQ")
R("GSE118628", 1, C=r"^FS\d+_TREM2\+/\+", K=r"^FS\d+_P301S\+ TREM2\+/\+", note="TREM2+/- and -/- arms not used")
R("GSE119756", 1, C=r"^(?=.*genotype[^:]*: wild type)(?=.*treatment: untreated)", K=r"^(?=.*genotype[^:]*: transgenic)(?=.*treatment: untreated)", note="DO1 arms not used")
R("GSE121264", 1, C=r"^Cortex-Non-Veh", K=r"^Cortex-rTg\d+-Veh", note="doxycycline arms not used")
R("GSE125957", 1, W=r"mouse_model: J20", C=r"genotype[^:]*: Wild Type", K=r"genotype[^:]*: J20", colkey=r"^([A-Z]\d+)_", note="6-12 mo; age covariate")
R("GSE125957", 2, W=r"mouse_model: rTg4510", C=r"genotype[^:]*: Wild Type", K=r"genotype[^:]*: rTg4510", colkey=r"^([A-Z]\d+)_", note="2-8 mo")
R("GSE129586", 1, C=r"genotype: wild type", K=r"genotype: 5xFAD", CC=r"^Normal\d+$", KC=r"^FAD\d+$", note="'processed_data': check in C4 that it holds raw counts")
R("GSE132177", 1, fastq=True, C=r"^lncRNA and mRNA WT\d", K=r"^lncRNA and mRNA (?!WT)", note="6 & 9 mo; circRNA libraries not used")
R("GSE132177", 2, fastq=True, C=r"^miRNA WT\d", K=r"^miRNA (?!WT)")
R("GSE140286", 1, C=r"^WT_\d+mo", K=r"^5XFAD_\d+mo", note="3/6/12 mo")
R("GSE146400", 1, C=r"^G1\.\d+: Sham group", K=r"^G2\.\d+: A\S* group", note="Abeta + YW arm not used")
R("GSE149248", 1, C=r"^(?=.*non-transgenic)(?=.*non-treated)", K=r"^(?=.*APP/PS1 \+/\+)(?=.*treatment: non-treated)",
  CC=r"^NTG\.\d+_GeneCount$", KC=r"^AD\.\d+_GeneCount$", note="CP2 arm not used")
for k, src in ((1, "ventral tegmental area"), (2, "nucleus accumbens core"), (3, "nucleus accumbens shell")):
    R("GSE157726", k, W=src, C=r"treatment: saline", K=r"treatment: nicotine", note="F1 reciprocal crosses; sex and prep-batch covariates")
R("GSE161904", 1, C=r"_Cortex_WT", K=r"_Cortex_3xTgAD", note="2/7/8/11/14 mo")
R("GSE171095", 1, drop=True, C=r"^WTV_", K=r"^TGV_", note="10x single-cell libraries (per sample three runs of 8, 28 and 91 bp: index, barcode+UMI, cDNA; 5-12 % mapped as bulk): not bulk RNA-seq, not in the DE meta-analysis (2026-11-16)")
R("GSE171095", 2, drop=True, C=r"^WV[FM]", K=r"^dV[FM]", note="10x single-cell libraries (per sample three runs of 8, 28 and 91 bp: index, barcode+UMI, cDNA; 5-12 % mapped as bulk): not bulk RNA-seq, not in the DE meta-analysis (2026-11-16)")
R("GSE181547", 1, C=r"^(C57BL/6J|DBA/2J) chronic saline", K=r"^(C57BL/6J|DBA/2J) chronic nicotine", note="strain covariate")
R("GSE181547", 2, C=r"withdrawal (saline|slaine)", K=r"withdrawal nicotine", note="'slaine' = saline (typo in GEO)")
R("GSE185407", 1, C=r"^Male_NonTg_Vehicle", K=r"^Male_Tg_Vehicle", note="NovaSeq (GPL24247) male subset; antibiotic arms not used")
R("GSE198013", 1, W=r"cell type: na", C=r"genotype: ikbkb\+/\+$", K=r"genotype: ikbkb\+/\+;P301S\+$", note="Ikbkb-KO and CA arms not used")
R("GSE198013", 2, fastq=True, C=r"^(?=.*adult microglia)(?=.*genotype: (WT|NTG))", K=r"^(?=.*adult microglia)(?=.*genotype: P301S\+$)")
R("GSE198667", 1, fastq=True, C=r"genotype: nontransgenic", K=r"genotype: By line of tau SPAM", note="2/4/6 mo; GEO holds DE tables only -> counts from FASTQ")
# ---- records that need their own handling ----
R("GSE219384", 1, special=True, note="ENCODE (Wold lab): 5xFAD/CAST here, B6CASTF1/J controls in GSE219551; 8-10 mo, 2F+2M per group; built by C4c from the ENCODE gene quantifications (2026-11-15)")
R("GSE220012", 1, special=True, note="ENCODE (Wold lab): 5xFAD/CAST, B6CASTF1/J controls in GSE219462; 8-10 mo, 2F+2M per group; built by C4c from the ENCODE gene quantifications (2026-11-15)")
R("GSE35210", 1, special=True, note="two-colour slides (sample v sample, dye swaps, animals on several slides): separate channels averaged per animal, built by C4h (2026-11-15); female; 3 & 12 mo (age covariate)")
# ---- remaining records ----
R("GSE59927", 1, C=r"^Brain_S\d+-\d+_WATER_(3|5) d", K=r"^Brain_S\d+-\d+_NICOTINE_75 mg/kg_WATER_(3|5) d",
  note="DrugMatrix: 3 & 5 d nicotine v time-matched water gavage (0.25 d and 1 d acute arms not used); BATCH (D-28)")
R("GSE203554", 1, C=r"^WT hippocampal dentate gyrus control", K=r"^APP/PS1 hippocampal dentate gyrus control", note="BCI-838 and exercise arms not used")
R("GSE216081", 1, C=r"genotype: WT", K=r"^AP_\d", CC=r"^WT_\d_readcount$", KC=r"^AP_\d_readcount$", note="Sirt3-KO arms not used")
R("GSE223417", 1, fastq=True, note="GEO count matrix has no gene IDs (rows unlabelled) -> counts from FASTQ", C=r"wild-type, 11-month", K=r"Tg\d+,\s+11-month", colkey=r"(r_\d+)$")
R("GSE223840", 1, C=r"injection: eGFP", K=r"injection: hTauP301L", colkey=r"_(\d{4})$", note="B6 + CAST/PWK/WSB (strain covariate); columns end in the animal number")
R("GSE226053", 1, C=r"genotype: WT", K=r"genotype: FAD( \|\||$)", note="Tet1+/- arms not used")
R("GSE236683", 1, C=r"^(?=.*genotype: WT)(?=.*treatment: NO)", K=r"^(?=.*genotype: 5xFAD)(?=.*treatment: NO)", note="standard libraries (5CG); A-tailing/RNase R (5AT) not used")
for k, ct in ((1, "Bulk"), (2, "Astrocyte"), (3, "Microglia")):
    R("GSE261698", k, W=rf"cell type: {ct}", C=r"genotype: WT", K=r"genotype: APP", note="12 circadian time points (time covariate); aged arm not used")
R("GSE270100", 1, C=r"wild type control", K=r"disease model control", note="vestitol/salviolone arms not used; background mismatch B6C3 v B6J (flag)")
R("GSE272662", 1, C=r"^Wild-type; Cortex", K=r"^5xFAD; Cortex", note="Dp16 arms not used")
R("GSE272690", 1, C=r"\|\| Wild-type; sample", K=r"\|\| 5xFAD; sample", note="Dp16 arms not used")
R("GSE272693", 1, C=r"^CX_WT_Sham", K=r"^CX_5xFAD_Sham", note="tofacitinib and Dp16 arms not used")
R("GSE280272", 1, C=r"C57BL/6, saline", K=r"C57BL/6, nicotine", note="caffeine and arecoline arms not used; animal mapping pending (Screen 3)")
R("GSE292277", 1, C=r"^(?=.*genotype: NTG)(?=.*treatment: sham)", K=r"^(?=.*genotype: TG)(?=.*treatment: sham)", exclude=["GSM8855398"], expect="12v11",
  note="sepsis arms not used; 7 d + 3 mo (time covariate); GSM8855398 (Tg sham) left out: GEO gives it the library name of an NTg sepsis sample")
R("GSE31372", 1, C=r"^Control_Day", K=r"^TgCRND8_Day", note="70/80/150 d; age covariate")
R("GSE314950", 1, C=r"^(?=.*Pre-IP)(?=.*treatment: EYFP)", K=r"^(?=.*Pre-IP)(?=.*treatment: Tau)", note="total brainstem (pre-IP)")
R("GSE314950", 2, C=r"^(?=.*Immunoprecipitate)(?=.*treatment: EYFP)", K=r"^(?=.*Immunoprecipitate)(?=.*treatment: Tau)", note="LC TRAP (IP)")
R("GSE316829", 1, C=r"treatment: Control", K=r"treatment: FAD5x", CC=r"^CNT_\d", KC=r"^AD_\d")
R("GSE317499", 1, C=r"5xFAD negative", K=r"5xFAD positive", CC=r"_5xFAD-\d+$", KC=r"_5xFAD\+\d+$", note="3 & 7 mo")
R("GSE318217", 1, C=r"genotype: NTg", K=r"genotype: Tg( \|\||$)")
R("GSE324992", 1, C=r"genotype: wild-type", K=r"genotype: 5xFAD$", CC=r"^HC\d$", KC=r"^AD\d$", note="Cd5l-tg arm (ABAD) not used")
R("GSE348644", 1, C=r"genotype: Wild type", K=r"genotype: 5xFAD\+/-( \|\||$)", colkey=r"(7m-\d+-\d+)$", note="TREM2-R47H arms not used; 'ProcessedData': check in C4 that it holds raw counts")
R("GSE63943", 1, C=r"^CA1_Wtveh", K=r"^CA1_APPveh", note="SAHA arms, old/young WT and liver not used")
R("GSE74995", 1, C=r"genotype: WT", K=r"genotype: PS2APP", note="3/7/13 mo")
R("GSE75357", 1, C=r"Non-Tg SAM", K=r"PS2APP SAM", note="7 & 13 mo")
R("GSE77373", 1, C=r"^WT, biological", K=r"^APP-PBS treatment", note="amylin arm not used")
R("GSE87550", 1, C=r"wild type mouse cortex", K=r"APP/PS1 mouse cortex", CC=r"^WT-\d-12m_Read count$", KC=r"^APP-\d-12m_Read count$")
R("GSE92926", 1, C=r"genotype: non-Tg", K=r"genotype: 3xTg-AD-H Homo")
R("GSE92926", 2, C=r"genotype: App\+/\+", K=r"genotype: AppNL-G-F/NL-G-F Homo")

# ---- added 2026-11-11: AD-model cells in tissues that pair with nicotine data but had no usable GEO count table ----
R("GSE211162", 1, fastq=True, C=r"genotype: rTg4510-$", K=r"genotype: rTg4510\+$",
  note="rTg4510 frontal cortex, 8 mo; oligodendrocyte TRAP and miR-142 samples not used; GEO holds RPKM only -> counts from FASTQ")
R("GSE237258", 1, fastq=True, C=r"Wildtype, homogenate", K=r"APP/PSEN1, homogenate", note="bulk homogenate; GEO holds salmon files per sample -> counts from FASTQ")
R("GSE237258", 2, fastq=True, C=r"Wildtype, synaptosome", K=r"APP/PSEN1, synaptosome", note="synaptosome RNA of the same mice (secondary)")
R("GSE327752", 1, fastq=True, C=r"^Wildtype_PBS_\d+_HPC", K=r"^5xFAD_PBS_\d+_HPC", note="PBS arms; HM-EV arm not used; GEO holds FPKM only -> counts from FASTQ")
R("GSE327752", 2, fastq=True, C=r"^Wildtype_PBS_\d+_PFC", K=r"^5xFAD_PBS_\d+_PFC", note="PBS arms; HM-EV arm not used; GEO holds FPKM only -> counts from FASTQ")
R("GSE293440", 1, extra=True, C=r", Control, WT", K=r", APP-PSEN1-Mapt, Het",
  note="APP-PSEN1-Mapt knock-in (het) v WT; 6 & 12 mo (age covariate); B6 and three F1 backgrounds (background covariate); reads are not in "
       "ENA: the GEO FPKM table is used as processed values (cell built by C4c)")

# ---- batch 3 (2026-11-15): the primary AD-model cells that were still unanalysed; GEO holds no per-sample raw counts in a form
# the pipeline reads, so counts come from FASTQ. Groups follow the inventory (Screen3_Cells); other arms are left out by the regexes.
FQ = dict(fastq=True)
R("GSE176504", 1, **FQ, C=r"group: WtAnesthesia", K=r"group: 5xFADAnesthesia", note="anaesthesia (sham) arms; CLP arms not used")
R("GSE176505", 1, **FQ, C=r"group: WT_Unop", K=r"group: 5xFAD_Unop", note="unoperated arms; CLP and anaesthesia arms not used")
R("GSE271154", 1, **FQ, C=r"_WT_vehicle_6M", K=r"_AppNLGF_vehicle_", note="vehicle arms, 6 mo; CDDO-2P-Im arms not used")
R("GSE271154", 2, **FQ, C=r"_WT_vehicle_11M", K=r"^APP/TAU mice.*Vehicle-treated", note="vehicle arms, 11 mo")
R("GSE276471", 1, **FQ, C=r"WT_V_[FM]", K=r"AD_V_[FM]", note="vehicle arms; lactate arms not used")
R("GSE101144", 1, **FQ, C=r"genotype: Ntg", K=r"genotype: 5XFAD", note="6 & 14 mo (age covariate); BXD F1 backgrounds")
R("GSE116199", 1, **FQ, C=r"genotype: Wildtype", K=r"genotype: hAbKI", note="2 & 22 mo (age covariate)")
for k, t in ((1, "Cortex"), (2, "Hippocampus"), (3, "Thalamus")):
    R("GSE134151", k, **FQ, W=rf"tissue region: {t}", C=r"^(?=.*genotype: Wild-Type)(?=.*treatment: Vehicle)", K=r"^(?=.*genotype: 5xFAD)(?=.*treatment: Vehicle)",
      note="vehicle arms; PLX5622 arms not used")
R("GSE137313", 1, **FQ, C=r"genotype: WILD", K=r"genotype: HET_TASTPM", note="2-18 mo (age covariate); heterozygous TASTPM; HO, TAS10 and TPM lines not used; WT shared with cell 2")
R("GSE137313", 2, **FQ, C=r"genotype: WILD", K=r"genotype: TAU( \|\||$)", note="2-18 mo (age covariate); WT shared with cell 1")
R("GSE168429", 1, **FQ, C=r"condition: WT", K=r"condition: AppNL-G-F_Not\.treated", note="not-treated arms; drug arms not used")
R("GSE168430", 1, **FQ, C=r"genotype: WT", K=r"genotype: App-NL-G-F", note="3-18 mo (age covariate); App-NL-G-F v WT; the App-NL-F line is not used")
R("GSE296886", 1, extra=True, C=r"^WT, Veh", K=r"^AD, Veh",
  note="vehicle arms; reads are not in ENA: the GEO FPKM table is used as processed values (cell built by C4c; changed from fastq on 2026-11-15)")
R("GSE303458", 1, **FQ, C=r"^(?=.*non-carrier)(?=.*treatment: control)", K=r"^(?=.*genotype: APP/PS1)(?=.*treatment: control)", note="control arms, 4 mo; nanoligomer arms and the ageing C57BL/6 samples not used")
R("GSE223593", 1, **FQ, W=r"tissue: Hippocampus", C=r"genotype: WT", K=r"genotype: Heterozygous Tg2576", note="hippocampus, naive arms; retina and antibody arms not used")
R("GSE253510", 1, **FQ, C=r"^nTg_\d", K=r"^Tg_\d", note="vehicle arms; JW-65 arm not used")
R("GSE269222", 1, **FQ, C=r"^control\d", K=r"^Sham\d", note="WT v sham-exposed APP/PS1; field-exposed arm not used")
R("GSE346759", 1, **FQ, C=r"sample group: WT\+Veh", K=r"sample group: APP/PS1\+Veh", note="vehicle arms")
R("GSE185622", 1, **FQ, C=r"strain: C57BL/6, Apoe\(fl/fl\)( \|\||$)", K=r"strain: C57BL/6, Apoe\(fl/fl\), 5xFAD( \|\||$)", note="Cre-negative arms; 4 & 12 mo (age covariate)")
R("GSE227193", 1, **FQ, C=r"genotype: WT", K=r"genotype: 5xFAD( \|\||$)", note="C4-KO arms not used")
R("GSE314159", 1, **FQ, C=r"^WT_cortex, CTRL", K=r"^APP_cortex, CTRL", note="water arms; trazodone arm not used")
R("GSE118473", 1, **FQ, C=r"^WT\d+M_rep", K=r"^TG\d+M_rep", note="3 & 10 mo (age covariate)")
R("GSE186140", 1, **FQ, C=r"genotype: non-transgenic", K=r"genotype: rTg4510", note="3/6/9 mo (age covariate)")
R("GSE326626", 1, **FQ, C=r"^Untreated Age-matched control", K=r"^Untreated PS", note="untreated arms; BCG arm not used")
R("GSE306753", 1, **FQ, C=r"^WT,\d+month", K=r"^PS\d+,\d+month", note="Zbp1 arm not used")
R("GSE306761", 1, **FQ, C=r"^WT,\d+month", K=r"^PS\d+,\d+month", note="Zbp1 arm not used")
R("GSE168428", 1, **FQ, C=r"genotype: WT", K=r"genotype: 3xTg", note="3, 8, 15 mo (age covariate)")
R("GSE305112", 1, **FQ, C=r"genotype: WT", K=r"genotype: 3xTG")
R("GSE164461", 1, **FQ, C=r"^[FM]WT\d", K=r"^[FM]AD\d", note="standard-feed arms; both sexes")
R("GSE164618", 1, **FQ, C=r"^[FM]WT\(", K=r"^[FM]AD\(", note="standard-feed arms; both sexes")
R("GSE236731", 1, **FQ, C=r"^WT_ALF_", K=r"^TG_ALF_", note="ad-libitum arms; time of day as covariate")

# ---- batch 4 (2026-11-15): primary AD-model cells whose reads are not in ENA; built by C4c from the processed GEO table ----
R("GSE283155", 1, extra=True, C=r"tissue, wildtype, \d+#", K=r"tissue, 5xFAD transgenic, \d+#",
  note="locus coeruleus punches; reads are not in ENA: the GEO TPM table (WT_vs_FAD_TPM.csv) is used as processed values (cell built by C4c)")
