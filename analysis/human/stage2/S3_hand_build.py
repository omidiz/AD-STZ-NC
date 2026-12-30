"""Builds stage2/S2_screen3_hand.tsv: the Screen 3 decisions (hand overrides below) on top of the Screen 2 hand decisions."""
import csv, collections, sys
D = sys.argv[1].rstrip("/") + "/"
s2 = [r for r in csv.DictReader(open(D + "S2_screen2_hand.tsv"), delimiter="\t")]
pap = collections.defaultdict(list)
for r in csv.DictReader(open(D + "S3_papers.tsv"), delimiter="\t"):
    pap[r["record"]].append(r)
mc = collections.defaultdict(list)
for r in csv.DictReader(open(D + "S3_mined_candidates.tsv"), delimiter="\t"):
    mc[r["record"]].append(r)
tob = {r["record"] for r in csv.DictReader(open(D + "S3_tobacco.tsv"), delimiter="\t")}

# Hand overrides: (id, cell or '*') -> fields. 'cell_new' renames the cell; 'add_flags' / 'drop_flags' edit the flags.
O = {
 # ---- smoking: definitions found in the papers or supplementary tables
 ("GSE18723", "*"): dict(cell_new="SMK-CN", donors_A="39", donors_B="39", drop_flags="", ss="nurse-administered questionnaire",
     sd="current smokers 1.0 pack/day, 14-48 years; non-smokers: 39 never smokers and 1 former smoker (Nsm-52, quit at 29), who is dropped",
     note="Screen 3: non-smokers are never smokers except one former smoker; cell SMK-CN 39 v 39 after dropping Nsm-52."),
 ("GSE47415", "*"): dict(cell_new="SMK-CN", ss="recruitment interview (not stated further)", sd="smokers >= 1 pack/day v never smokers, 12 + 12 per sex",
     note="Screen 3: the paper defines the non-smokers as never smokers: cell SMK-CN."),
 ("GSE220113", "*"): dict(cell_new="SMK-CN", add_flags="RELATED", ss="self-report, serum nicotine and cotinine (HPLC-MS)",
     sd="nonsmokers: < 100 cigarettes in lifetime", note="Screen 3: never-smoker definition found: cell SMK-CN. Same NIEHS Clinical Research Unit protocol (10-E-0063) as GSE138974: one independence group (NIEHS-CRU) until donor IDs are compared in P3."),
 ("GSE138974", "*"): dict(add_flags="RELATED CODES", ss="self-report, serum nicotine and cotinine (HPLC-MS)",
     sd="supplementary Table S1 codes smoking as NS / SM / EC / EF without a legend in the open text; donors matched on age, sex and ethnicity",
     note="Screen 3: probably SMK-CN (NS = nonsmoker, the NIEHS protocol uses < 100 cigarettes lifetime, see GSE220113), kept SMK-CNC until the legend is confirmed. Independence group NIEHS-CRU with GSE220113."),
 ("GSE105449", "*"): dict(cell_new="SMK-CNC", sd="smokers: currently smoking; non-smokers: never smoked or quit > 5 years ago; former: quit < 5 years ago",
     ss="not stated in the open text", note="Screen 3: 'non-smokers' include people who quit more than 5 years ago, so the contrast is current v non-current (SMK-CNC), not SMK-CN."),
 ("GSE158699", "*"): dict(drop_flags="CHECK-DEF", add_flags="COPDGENE", ss="self-report; plasma cotinine (metabolomics) available",
     sd="current = yes to 'Do you smoke cigarettes now (as of one month ago)?'; all participants >= 10 pack-years (current v former)",
     note="Screen 3: definition found (COPDGene). Independence group COPDGene (with GSE324136, GSE171730, GSE42057)."),
 ("GSE324136", "*"): dict(decision="UNC", add_flags="COPDGENE BANK", sd="COPDGene: current v former smokers (>= 10 pack-years)", ss="self-report (COPDGene)",
     note="Screen 3: COPDGene whole-blood RNA-seq, the same cohort and compartment as GSE158699; the donors very probably overlap. One independence group; not a separate D cohort until P3 shows the donors differ."),
 ("GSE42057", "*"): dict(add_flags="COPDGENE", ss="self-report (COPDGene)", sd="current v former smokers, >= 10 pack-years",
     note="Screen 3: COPDGene PBMC: same cohort as GSE158699 but another compartment (separate cell); donors may overlap across compartments."),
 ("GSE71220", "*"): dict(ss="self-report and exhaled CO (Obeidat 2016, Nicotine Tob Res)", sd="current smoking defined by self-report, eCO, or both; current v ex-smokers with COPD",
     note="Screen 3: the companion paper shows the result depends on the definition; the self-report AND eCO definition is preferred in P3."),
 ("E-MTAB-5278", "*"): dict(ss="study records (clinical study QASMC)", sd="smokers >= 10 pack-years; former smokers quit >= 1 year; never smokers; S and NS matched by age and sex",
     tobacco="PMI R&D (Philip Morris Products S.A.): authors, funding, data contact", note="Screen 3: definitions found; TOBACCO confirmed (D-25): the data come from PMI clinical studies; kept, with a sensitivity analysis without TOBACCO records."),
 ("E-MTAB-5279", "*"): dict(ss="study records (PMI clinical studies)", sd="smokers >= 10 cigarettes/day for >= 3 years; former smokers quit >= 2 years; never smokers",
     tobacco="PMI R&D (Philip Morris Products S.A.)", note="Screen 3: definitions found; TOBACCO confirmed (D-25)."),
 ("E-MTAB-12751", "*"): dict(cell_new="SMK-CN", ss="study records; biomarkers of exposure (nicotine, cotinine, CO, NNAL)",
     sd="CS >= 10 cigarettes/day for >= 3 years; FS quit >= 2 years; EV former smokers using only e-vapor >= 6 months; NS never smokers (205 subjects)",
     tobacco="PMI R&D (Philip Morris Products S.A.): authors, funding, data contact",
     donors_A="66", donors_B="50",
     note="Screen 3: a never-smoker group exists, so the primary cell is SMK-CN (CS 66 v NS 50 donors); SMK-CF (CS 66 v FS 34) is a stratum; the EV group (36) is not used. Screen 2 had counted the former smokers as current ('former cigarette smoker' read as current; rule fixed in H0). TOBACCO confirmed."),
 ("E-TABM-305", "*"): dict(ss="structured interview (self-report); serum cotinine for 981 of 1240", sd="current smoker v non-smoker; no data on former smoking",
     note="Screen 3: SMK-CNC confirmed. San Antonio Family Heart Study: related donors (RELATED), needs a kinship-aware model."),
 ("GSE253155", "*"): dict(ss="cotinine or nicotine toxicology and next-of-kin report", sd="current smoker v not (LIBD)",
     note="Screen 3: source and definition found: SMK-CNC confirmed."),
 ("GSE171936", "*"): dict(ss="not in the open text (paper not open)", sd="50 current cigarette smokers v 171 nonsmokers (record text); same decedents as the NAc DNA methylation study",
     note="Screen 3: SMK-CNC kept; source of the status still to read in the closed paper (CHECK-DEF kept)."),
 ("GSE30272", "*"): dict(ss="not stated in the paper (BrainCloud: toxicology and next-of-kin are the usual sources)", sd="GEO field values never / current (former 2)",
     note="Screen 3: no smoking definition in the paper; CHECK-DEF kept."),
 ("GSE161986", "*"): dict(cell_new="SMK-CN", drop_flags="CODES", donors_A="20", donors_B="6", within_controls="8 v 3",
     ss="not stated (NSW Brain Tissue Resource Centre records)", sd="supplementary Table S3 legend: 0 = No, 1 = Yes, 2 = Ex-smoker, 9 = Unknown",
     note="Screen 3: the codes are resolved (Yes v No = SMK-CN; Ex-smoker 4 is the former stratum). Within controls 8 v 3: too small for D; alcohol cases 12 v 3."),
 ("GSE174409", "*"): dict(ss="ATOD history (supplementary Table S2)", sd="tobacco Y / N / U per case",
     note="Screen 3: tobacco is Y in 17 of 20 OUD cases with data and in 3 of 20 controls: CONFOUNDED confirmed (tobacco nearly coincides with OUD)."),
 ("GSE180081", "*"): dict(sd="current smoking = active smoking within 3 months of presentation", note="Screen 3: SMK-CNC confirmed (coronary artery disease cohort)."),
 ("GSE221911", "*"): dict(sd="current smoking = active smoking within the most recent 3 months", note="Screen 3: definition found; the GEO values are never 102 / former 62 / current 13, so SMK-CN 13 v 102 stands (coronary artery disease cohort)."),
 ("GSE274848", "*"): dict(ss="self-report confirmed by breath CO", sd="smokers >= 5 cigarettes/day >= 1 year; non-smokers: never (< 100 lifetime) or quit (< 5 pack-years, none in the last year)",
     note="Screen 3: SMK-CNC confirmed (people with HIV)."),
 ("GSE27272", "*"): dict(ss="questionnaire, confirmed by plasma cotinine", sd="smokers v non-smokers; passive smokers excluded", note="Screen 3: definition found."),
 ("GSE69960", "*"): dict(ss="not stated", sd="current male smokers (half to one pack/day) v 40 male never smokers aged 21-30",
     note="Screen 3: never-smoker controls confirmed; smokers' plasma was taken after a 56-day follow-up with set cigarette use (not an intervention on expression)."),
 ("GSE55962", "*"): dict(add_flags="REPEAT", sd="healthy smokers v non-smoking controls; smokers abstained >= 8 h before the baseline sample, then smoked 2 cigarettes",
     note="Screen 3: acute smoking test with samples before and after: baseline (pre-exposure) samples only."),
 ("GSE119533", "*"): dict(sd="'Current smoking' yes / no (supplementary table)", note="Screen 3: SMK-CNC confirmed (benzene exposure study)."),
 ("GSE15289", "*"): dict(drop_flags="CHECK-DEF", ss="questionnaire (NOWAC)", sd="smoking in the past week, yes / no",
     note="Screen 3: definition found: current v non-current (SMK-CNC)."),
 ("GSE20686", "*"): dict(ss="self-report; plasma cotinine in 180 PREDICT subjects", sd="GEO values never / current / former", note="Screen 3: SMK-CN confirmed."),
 ("GSE108375", "*"): dict(sd="mainly current and former smokers > 20 pack-years; a few never smokers", note="Screen 3: same study and paper as GSE135304 (lung nodules): one independence group."),
 ("GSE135304", "*"): dict(sd="mainly current and former smokers > 20 pack-years; a few never smokers", note="Screen 3: same study and paper as GSE108375: one independence group."),
 ("E-MTAB-11279", "*"): dict(sd="Smoker / Non-Smoker (supplementary Table S1)", note="Screen 3: SMK-CNC confirmed; normal donors 10 v 6."),
 ("GSE87650", "*"): dict(ss="not stated in the open text", sd="GEO values current / former / never", note="Screen 3: no change."),
 ("GSE20189", "*"): dict(sd="cases and controls matched on never / former / current smoking", note="Screen 3: SMK-CN confirmed."),
 # ---- AD: criteria found
 ("E-MTAB-11103", "*"): dict(cell_new="AD-MCI", donors_A="20", donors_B="20", dc="NIA-AA: MCI due to AD (19-20) and preclinical AD (8); controls 19-20",
     note="Screen 3: the GEO 'Alzheimer disease' group is MCI due to AD plus preclinical AD, with no AD dementia: moved to AD-MCI (MCI 20 v 20); preclinical AD is a separate stratum."),
 ("GSE63060", "*"): dict(add_flags="POSSIBLE-AD", dc="NINCDS-ADRDA and DSM-IV, possible or probable AD; MCI by Petersen criteria",
     note="Screen 3: the AD group includes possible AD, which AD-C excludes; it cannot be separated in the GEO labels: kept, with a sensitivity analysis."),
 ("GSE63061", "*"): dict(add_flags="POSSIBLE-AD", dc="NINCDS-ADRDA and DSM-IV, possible or probable AD; MCI by Petersen criteria", note="Screen 3: as GSE63060."),
 ("GSE120584", "*"): dict(dc="NIA-AA probable AD (the papers use probable AD as the AD group); DLB, VaD by their consensus criteria", note="Screen 3: criteria found."),
 ("GSE125583", "*"): dict(dc="clinical AD in life, CERAD frequent and Braak V-VI; controls CERAD zero or sparse, Braak 0-III", note="Screen 3: criteria found (Banner)."),
 ("GSE95587", "*"): dict(dc="Banner Brain and Body Donation Program criteria (paper not open; same bank as GSE125583)", note="Screen 3: paper not open."),
 ("GSE125050", "*"): dict(dc="as GSE125583; one control Braak IV, one with argyrophilic grain disease", note="Screen 3: criteria found."),
 ("GSE48350", "*"): dict(dc="clinical (MMSE < 24, CDR 2-3) and neuropathological; controls CDR 0; alcoholism and psychiatric illness excluded", note="Screen 3: criteria found."),
 ("GSE29378", "*"): dict(dc="NINCDS-ADRDA by consensus conference; Braak and plaque scores", note="Screen 3: criteria found."),
 ("GSE36980", "*"): dict(dc="CERAD and Braak (Hisayama study)", note="Screen 3: criteria found."),
 ("GSE138261", "*"): dict(dc="IWG-2 clinical and neuropathological criteria; typical AD only", note="Screen 3: criteria found."),
 ("GSE109887", "*"): dict(dc="NIH AD Center consensus criteria and Braak; other dementias, MCI and infarcts excluded", note="Screen 3: criteria found."),
 ("GSE113524", "*"): dict(dc="NIA-AA high AD neuropathologic change; controls Braak I-IV", note="Screen 3: controls include Braak III-IV (tau pathology): flag for a sensitivity analysis.", add_flags="CTRL-PATH"),
 ("GSE226901", "*"): dict(dc="clinical probable AD and definite AD (CERAD moderate or frequent, Braak); controls cognitively normal, Braak 0-III, CERAD none or sparse", note="Screen 3: criteria found."),
 ("GSE214979", "*"): dict(dc="clinical AD, CERAD and Braak 4-6", note="Screen 3: criteria found."),
 ("GSE160936", "*"): dict(dc="neuropathological: Braak III-VI v 0-II", note="Screen 3: AD defined by pathology only."),
 ("GSE354056", "*"): dict(dc="NINCDS-ADRDA; AD Braak NFT IV-VI with amyloid C; controls Braak 0-II with amyloid 0 or A (JBBNNR)", note="Screen 3: criteria found."),
 ("GSE153104", "*"): dict(dc="NIA-AA (McKhann 2011) or NINCDS-ADRDA by site", note="Screen 3: criteria found."),
 ("GSE226602", "*"): dict(dc="CDR and consensus; AD = CDR > 0, controls CDR 0", note="Screen 3: AD includes very mild dementia (CDR 0.5)."),
 ("GSE242923", "*"): dict(dc="clinical AD by consensus, CDR >= 0.5 and CSF Abeta42 <= 192 pg/mL", note="Screen 3: biomarker-supported AD."),
 ("GSE248417", "*"): dict(dc="NINCDS-ADRDA; controls MMSE > 28", note="Screen 3: criteria found."),
 ("GSE248422", "*"): dict(dc="NINCDS-ADRDA; controls MMSE > 28", note="Screen 3: criteria found."),
 ("GSE249477", "*"): dict(dc="NIA-AA; MCI due to AD by MMSE and CDR", note="Screen 3: criteria found; smoking status is in the paper's Table 1 (group level only)."),
 ("GSE338073", "*"): dict(dc="NINCDS-ADRDA probable AD; controls MMSE 24-30 and normal memory", note="Screen 3: criteria found."),
 ("GSE305625", "*"): dict(dc="ADNI-2 eligibility criteria", note="Screen 3: criteria found."),
 ("GSE215789", "*"): dict(dc="NIA-AA MCI due to AD and dementia due to AD", note="Screen 3: criteria found."),
 ("GSE46579", "*"): dict(dc="NINCDS-ADRDA probable AD", note="Screen 3: criteria found."),
 ("GSE122438", "*"): dict(dc="NINCDS-ADRDA; MMSE", note="Screen 3: criteria found."),
 ("GSE44768", "*"): dict(dc="diagnosis at intake and by neuropathology (HBTRC)", note="Screen 3: criteria not detailed in the paper."),
 ("GSE44770", "*"): dict(dc="diagnosis at intake and by neuropathology (HBTRC)", note="Screen 3: criteria not detailed in the paper."),
 ("GSE44771", "*"): dict(dc="diagnosis at intake and by neuropathology (HBTRC)", note="Screen 3: criteria not detailed in the paper."),
 ("GSE33000", "*"): dict(dc="neuropathology confirmed AD, HD and controls (HBTRC)", note="Screen 3: criteria not detailed."),
 ("GSE264648", "*"): dict(dc="neuropathological: Braak V-VI v 0-II (cohort 1), III-VI v 0-II (cohort 2)", note="Screen 3: paper found by accession mining (shares GEO authors; deposit sentence)."),
 ("GSE263468", "*"): dict(dc="NIA-AA ABC score; groups include PART (Braak I-III) and resilient donors", note="Screen 3: criteria found."),
 ("GSE131617", "*"): dict(dc="Braak NFT stage groups 0, I-II, III-IV, V-VI", note="Screen 3: criteria found."),
 ("GSE110732", "*"): dict(dc="Braak stage groups 1-2, 3-4, 5-6", note="Screen 3: criteria found."),
 ("GSE261050", "*"): dict(add_flags="CHECK-DEF", dc="donors span all Braak stages; how the GEO 'AD' group was cut is not stated", note="Screen 3: AD group definition to check (Braak cut-off)."),
 ("GSE5281", "*"): dict(dc="not in the open text (original papers not open)", note="Screen 3: criteria not found in open text."),
 ("GSE132903", "*"): dict(dc="not in the open text (paper not open)", note="Screen 3: criteria not found in open text."),
 ("GSE118553", "*"): dict(dc="not in the open text (paper not open)", note="Screen 3: criteria not found in open text."),

 # ---- Screen 3 of the records added on 2026-12-30 (YESNO fix and hand screening; harvest of Kaggle round 5)
 ("GSE63087", "*"): dict(cell_new="SMK-CN", decision="INCL", drop_flags="CODES TOBACCO", tobacco="none: false match (a cited author named Gallaher)", donors_A="47", donors_B="69", within_controls="47 v 69 (all healthy workers)",
     ss="questionnaire on past lifestyle and on the examination days", sd="paper Table 1: never 69, former 4, current 47 participants; with 2 visits per person the GEO codes 1 / 2 / 3 (138 / 8 / 94 samples) are never / former / current",
     note="Screen 3: the code legend follows from the paper's counts: cell SMK-CN, 47 current v 69 never (two visits each). Air-pollution study; smoking is similar in truck drivers and office workers (STUDYFOCUS: adjust for group)."),
 ("GSE50011", "*"): dict(cell_new="SMK-CN", decision="INCL", drop_flags="CODES", add_flags="BANK", donors_A="18", donors_B="21",
     ss="MACS interview (self-report)", sd="paper Table 2: never 21, past 47, current 18, matching the GEO codes 1 / 2 / 3 (21 / 46 / 18)",
     note="Screen 3: codes resolved: SMK-CN, 18 current v 21 never; all donors are HIV-positive men (Multicenter AIDS Cohort Study, Los Angeles). Same cohort and lab as GSE104640 (monocytes): one independence group."),
 ("GSE104640", "*"): dict(cell_new="SMK-EN", add_flags="BANK", ss="MACS interview (self-report)",
     sd="paper Table 1: never 18 / former 49 / current 20 (time point 1, HIV-positive); 'smoke: 1' (150 of 202 samples) matches former + current, so 1 = ever",
     note="Screen 3: 'smoke 1 / 0' is ever v never (SMK-EN), not current. Same MACS Los Angeles cohort as GSE50011: one independence group."),
 ("GSE68526", "*"): dict(cell_new="SMK-EN", decision="INCL", ss="HRS interview (self-report)", sd="smoking history = at least 100 cigarettes in the lifetime (ever v never)",
     note="Screen 3: definition found: ever v never smokers (SMK-EN), 76 v 45, Health and Retirement Study (population sample, aged 73)."),
 ("GSE65403", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text); about 60% 'smokers' in adults aged 50-68: probably ever smoking",
     note="Screen 3: the paper is not open; the record calls the covariate 'smoking history': moved to SMK-EN, definition to confirm. CHASRS: one cohort measured in 5 years (one independence group)."),
 ("GSE65213", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text)", note="Screen 3: as GSE65403 (CHASRS)."),
 ("GSE65298", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text)", note="Screen 3: as GSE65403 (CHASRS)."),
 ("GSE65317", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text)", note="Screen 3: as GSE65403 (CHASRS)."),
 ("GSE65341", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text)", note="Screen 3: as GSE65403 (CHASRS)."),
 ("GSE79092", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'smoking history' (record text)",
     note="Screen 3: the paper is not open; 'smoking history' as in the other Cole studies (ever v never): SMK-EN, to confirm."),
 ("GSE87656", "*"): dict(cell_new="SMK-EN", add_flags="CHECK-DEF", sd="'regular smoking history' (supplementary text)",
     note="Screen 3: healthy young adults with few smokers; 'regular smoking history' reads as ever smoking: SMK-EN, to confirm; repeated samples (11 smoker samples)."),
 ("GSE45330", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the paper is not open; no definition found."),
 ("GSE117064", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the paper is not open; whether 'smoking > 0' is current or ever smoking is not known."),
 ("GSE124326", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the paper is not open; 'tobacco use' not defined."),
 ("GSE132607", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the paper is not open; all donors have idiopathic pulmonary fibrosis."),
 ("GSE182183", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the open paper gives no smoking definition; all donors have COVID-19 ARDS; 11 v 17."),
 ("GSE114043", "*"): dict(add_flags="CODES", ss="SERA questionnaire", sd="pack-years; 65% of the first-degree relatives are never smokers, so the GEO categories 0 / 1 / 2 (20 / 67 / 170 samples) are not never / light / heavy as read at Screen 2",
     note="Screen 3: the pack-year categories do not match the paper's never-smoker share: legend unknown (CODES); kept UNC."),
 ("GSE13850", "*"): dict(add_flags="CHECK-DEF BANK", sd="20 postmenopausal smokers (10 high, 10 low BMD); the other 20 samples carry no smoking label",
     note="Screen 3: no paper; the record has 20 smokers, and the 20 unlabelled samples are probably the non-smokers of GSE7429 (same lab), possibly a reused batch. Kept UNC."),
 ("GSE329249", "*"): dict(cell_new="SMK-INT", decision="INCL", donors_A="15", donors_B="15", ss="study records (randomized switching study)",
     sd="smokers randomized to continue cigarettes (CS, n = 15), switch to a heated tobacco product (DT3.0a or THS, n = 15 each) or stop smoking (SS); blood on day 1 and day 6",
     tobacco="Japan Tobacco Inc.: funding; all authors are employees",
     note="Screen 3: a 5-day cessation trial, not former smokers: cell SMK-INT (continue 15 v stop 15, within-person day 1 v day 6). TOBACCO confirmed (D-25). Same donors as GSE328687."),
 ("GSE328687", "*"): dict(cell_new="SMK-INT", decision="INCL", donors_A="15", donors_B="15", ss="study records (randomized switching study)",
     sd="as GSE329249", tobacco="Japan Tobacco Inc.: funding; all authors are employees",
     note="Screen 3: mRNA of the GSE329249 trial: SMK-INT, TOBACCO confirmed."),
 ("PRJNA949611", "*"): dict(decision="INCL", ss="manual review of the electronic medical record", sd="donors who smoke v do not smoke (current smoking)",
     note="Screen 3: the papers (O'Connell 2023) compare donors who smoke v do not smoke: SMK-CNC confirmed, 39 v 99; chronic-disease cohort (STUDYFOCUS); white-cell counts per donor are available."),
 ("GSE104704", "*"): dict(decision="INCL", dc="neuropathological: AD Braak V-VI and CERAD C; old controls CERAD 0 and no or minimal tangles; other neuropathologies excluded",
     note="Screen 3: criteria found: AD-C lateral temporal lobe, 12 v 10 aged controls (young controls not used)."),
 ("GSE80696", "*"): dict(decision="INCL", dc="NIA-Reagan pathologic AD (Rush Memory and Aging Project / Religious Orders Study)",
     note="Screen 3: criteria found; the paper's analyses control for pathologic AD; NIA-Reagan per donor in GEO. AD-PATH in the nucleus accumbens (26 donors). Rush donors may also be in ROSMAP (BANK)."),
 ("GSE90828", "*"): dict(decision="INCL", dc="amnestic MCI (Petersen criteria), NCGG; controls age-matched, MMSE 28.6",
     note="Screen 3: criteria found: MCI 23 v 30 controls."),
 ("GSE45596", "*"): dict(add_flags="CHECK-DEF", note="Screen 3: the paper is not open; donors and diagnostic criteria still unknown (two-colour arrays)."),
 ("PRJNA492904", "*"): dict(decision="INCL", dc="opioid abuse by toxicology and medical examiner records; controls without drug use (Wayne State)",
     note="Screen 3: paper found (Saad 2019, accession mining): opioid users 30 v controls 20, matched for age, race and sex. S1 control."),
 ("GSE67281", "*"): dict(decision="INCL", dc="cocaine abuse by toxicology and medical examiner records; matched controls",
     note="Screen 3: cocaine 11 v controls 11 (paper Table 1). Nicotine was not screened. S1 control."),
 ("GSE182321", "*"): dict(dc="DSM-5 consensus diagnosis (psychological autopsy): opioid use disorder 27 v non-psychiatric controls 14",
     ss="psychological autopsy (next of kin): smoking history recorded", note="Screen 3: groups found (27 v 14), but the per-sample labels are not in the record: kept UNC until they are matched. S1 control (DLPFC)."),
 ("GSE336954", "*"): dict(decision="INCL", dc="DSM-IV consensus diagnoses: AUD v controls; tobacco use per donor in Supplementary Data 1",
     note="Screen 3: labels in the sample titles; tobacco use per donor is in the supplement (to read in P3). S1 control, single-nucleus."),
 ("GSE15222", "*"): dict(dc="confirmed pathologic diagnosis of late-onset AD; controls neuropathologically normal (abstract; full text not reachable on 2026-12-30)",
     note="Screen 3: paper found (Webster 2009, PMC2667989), 176 AD v 188 controls; the AD samples have no region in GEO while the controls are mostly temporal (138) and frontal (40) cortex: kept UNC until the regions are read (REGION-MIX). Controls include the Myers 2007 normal-brain series (BANK)."),
}
NEW = [dict(id="GSE62699", cell="SMK-CN", region="nucleus accumbens", decision="UNC", code="", donors_A="42", donors_B="18", within_controls="20 v 7",
            flags="STUDYFOCUS BANK SUPP-LABELS", ss="not stated (NSW Brain Tissue Resource Centre records)",
            sd="supplementary Table S10: Smoke Yes 42 / No 18 / Ex-smoker 7 / Unknown 15, by alcohol status, with age, sex, PMI, pH and RIN",
            dc="", tobacco="", note="Screen 3 (new smoking record): per-donor smoking is only in the supplementary table; to be linked to the 72 GEO samples by age, sex, PMI, pH and RIN in P3. Same bank and lab as GSE161986 (NAc): probable donor overlap, one independence group.")]

def paper_text(rec):
    out, flags = [], set()
    L = [p for p in pap.get(rec, []) if p["link"] != "none" and p["pmid_or_id"]]
    for p in L[:3]:
        tag = "" if p["link"] == "linked" else (" mined, deposit sentence" if p["deposited"] == "yes" else " mined")
        out.append(f'{p["pmid_or_id"]} ({p["year"]}{tag}; {"open" if p["full_text"] == "yes" else "not open"})')
    shared = {m["id"] for m in mc.get(rec, []) if m.get("shares_geo_contributor") == "yes"}
    primary = [p for p in L if p["link"] == "linked" or p["deposited"] == "yes" or p["pmid_or_id"] in shared]
    if rec not in pap:
        flags.add("S3-PENDING")  # no Screen 3 harvest yet (records added after round 3)
    elif not primary:
        flags.add("NO-PAPER")
    elif all(p["full_text"] != "yes" for p in primary):
        flags.add("NOT-OPEN")
    if any(p["retracted"] == "yes" for p in primary):
        flags.add("RETRACTED")
    if rec in tob:
        flags.add("TOBACCO")
    return "; ".join(out) or "none found", flags

cols = ["id", "cell", "region", "decision", "code", "donors_A", "donors_B", "within_controls", "flags", "smoking_source", "smoking_definition",
        "diagnosis_criteria", "papers", "tobacco", "note"]
rows = []
for r in s2:
    if r["decision"] not in ("INCL", "UNC"):
        continue
    o = dict(O.get((r["id"], r["cell"]), O.get((r["id"], "*"), {})))
    fl = set(r["flags"].split())
    pt, pf = paper_text(r["id"])
    fl |= pf
    fl |= set(o.get("add_flags", "").split()); fl -= set(o.get("drop_flags", "").split())
    if o.get("cell_new") and not (o["cell_new"].startswith("AD") ^ r["cell"].startswith("AD")):
        cell = o["cell_new"]
    else:
        cell = r["cell"]
    note = o.get("note", "Screen 3: no finding that changes the Screen 2 decision.")
    if "S3-PENDING" in pf:
        note = "Screen 3 pending: no paper harvest yet (record added at Screen 2 on 2026-12-30; Kaggle round 5)."
    if "NO-PAPER" in pf:
        note += " No primary paper found (GEO / BioStudies link or accession mining): the definitions rest on the record only."
    rows.append({"id": r["id"], "cell": cell, "region": r["region"], "decision": o.get("decision", r["decision"]), "code": r["code"],
                 "donors_A": o.get("donors_A", r["donors_A"]), "donors_B": o.get("donors_B", r["donors_B"]),
                 "within_controls": o.get("within_controls", r["within_controls"]), "flags": " ".join(sorted(fl)),
                 "smoking_source": o.get("ss", ""), "smoking_definition": o.get("sd", ""), "diagnosis_criteria": o.get("dc", ""),
                 "papers": pt, "tobacco": o.get("tobacco", "PMI (see S3_tobacco.tsv)" if r["id"] in tob else ""), "note": note,
                 "_s2note": r["note"]})
for n in NEW:
    pt, pf = paper_text(n["id"])
    rows.append({"id": n["id"], "cell": n["cell"], "region": n["region"], "decision": n["decision"], "code": "", "donors_A": n["donors_A"],
                 "donors_B": n["donors_B"], "within_controls": n["within_controls"], "flags": " ".join(sorted(set(n["flags"].split()) | pf)),
                 "smoking_source": n["ss"], "smoking_definition": n["sd"], "diagnosis_criteria": n["dc"], "papers": pt, "tobacco": "", "note": n["note"]})
used = {k[0] for k in O}
excluded = {r["id"] for r in s2 if r["decision"] not in ("INCL", "UNC")}  # overrides of records excluded later at Screen 2 are kept, unused
missing = used - {r["id"] for r in rows} - excluded
assert not missing, missing
w = csv.DictWriter(open(D + "S2_screen3_hand.tsv", "w", newline=""), fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
w.writeheader(); w.writerows(rows)
c = collections.Counter((r["cell"].split("-")[0], r["decision"]) for r in rows)
print(len(rows), "rows;", dict(c))
fc = collections.Counter(f for r in rows for f in r["flags"].split())
print({k: fc[k] for k in ("S3-PENDING", "NO-PAPER", "NOT-OPEN", "TOBACCO", "RETRACTED", "CHECK-DEF", "POSSIBLE-AD", "COPDGENE")})
