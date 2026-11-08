# Screen 3 (paper and files) — group 1: the 33 rodent records with a nicotine or smoke cell after Screen 2
# (31 eligible + 2 unclear). Read 2026-10-29: Europe PMC full text where open, otherwise PubMed abstract, PMC page,
# GEO/GSA/BioProject metadata and the v19 audit notes. No expression values were opened (no DE before OSF registration).
#
# D3[Record_ID] = dict(
#   dec    INCL (passes Screen 3 -> data stage after OSF) | UNC (open issue -> second reviewer) | PEND (author reply) | EXCL (+code) | LINK
#   role   P | S | E | M (best role of the record after Screen 3)
#   tier   ND_tier (protocol 4.1): R-1 dependence evidence in the same cohort | R-2 >= 7 d at least daily | R-3 acute, < 7 d, < daily or CPP only
#   cells  None = keep the Screen 2 cells; otherwise the corrected cell list (same format as Screen 2; n = independent animals or pools)
#   paper, source (what was read), design (strain/sex/age; regimen; last dose -> tissue), units, files, quality (RNA quality; randomisation,
#   blinding), funding, coi, tobacco (tobacco-industry affiliation or funding, protocol 7), flags (codes, see FLAGS), note)
FLAGS = {"TOB": "Tobacco-industry affiliation or funding", "ACUTE": "Tissue taken <= 2 h after a nicotine dose (acute / IEG component)",
         "SALT": "Dose given as nicotine salt, not free base", "POOL": "Units are non-overlapping RNA pools", "SEX": "Both sexes; sex as covariate",
         "PREG": "Pregnancy / postpartum state mixed", "BEHAV": "Animals had behavioural testing before tissue collection",
         "SEIZ": "Seizure-inducing nicotine dose", "PROC": "Processed scale only (no counts or raw reads)", "FPKM": "Repository matrix is FPKM/TPM: reprocess raw reads",
         "BATCH": "Possible group-batch confounding", "ABS": "Full text not accessible: abstract and repository metadata only",
         "NOPAPER": "No linked publication found", "QCN": "Authors removed samples at QC: our own QC at P3 (protocol 8.2)",
         "NREPORT": "Last-dose-to-tissue interval not reported", "BORDER": "Tier borderline (5 d/wk, or 3-6 d of daily nicotine per D-26)",
         "PDF": "Sample-level counts only in a PDF table", "FOOD": "Food restriction during the experiment"}
RAT = "Rattus norvegicus"
NIH = "NIH (USA)"
NONE = "None declared"

def R(dec, role, tier, paper, source, design, units, files, quality, funding, coi, tobacco, flags, note="", cells=None, code=""):
    return dict(dec=dec, code=code, role=role, tier=tier, cells=cells, paper=paper, source=source, design=design, units=units, files=files,
                quality=quality, funding=funding, coi=coi, tobacco=tobacco, flags=flags, note=note)

D3 = {
"PRJCA024389": R("UNC", "P", "R-2 (presumed; verify)", "PMID 40086613 (probable: same group, chronic nicotine by slow-release pump, PVN oxytocin; RNA-seq not named in the abstract)",
    "Abstract + GSA project and sample metadata", "Male rats, 7 wk; 'chronic nicotine administration' vs saline; dose, duration and last-dose interval not documented",
    "6 v 6 animals (S1-S6, N1-N6)", "FASTQ on GSA (CRA015565)", "Not reported", "Not in abstract", "Paper: no competing interests declared",
    "Y: sample provider CTQTC (China National Tobacco Quality Supervision & Test Center); probable paper by the CTQTC / Beijing Life Science Academy group",
    ["TOB", "ABS", "NREPORT"], "Ask in the C-05 thread (same group): linked paper, regimen, last-dose interval.",
    cells=[f"P:PVN|Nic-repeated:chronic nicotine (presumed s.c. slow-release pump; dose and duration unverified)|saline|6|6|male 7 wk; PVN punches; GSA CRA015565|{RAT}"]),
"PRJCA018156": R("PEND", "S", "R-1", "PMID 39244085 (probable; J Genet Genomics 2024, VTA snRNA across self-administration phases)",
    "Abstract + GSA sample metadata", "Male mice 6-8 wk; nicotine i.v. self-administration; VTA at pre-addiction, addicting and post-addiction phases",
    "25 libraries (Pre / Addicting / Post); no nicotine-naive or saline arm described", "snRNA FASTQ on GSA (CRA012216)", "Not reported",
    "Not in abstract", "Paper: no competing interests declared",
    "Y: sample provider China National Tobacco Quality Supervision & Test Center; authors at Beijing Life Science Academy / Key Laboratory of Tobacco Biological Effects",
    ["TOB", "ABS"], "Asked in C-05 (2026-10-29): is PRJCA018156 this paper's data, which samples are controls, how phases are defined. Without a drug-naive arm -> X11."),
"GSE107962": R("INCL", "M", "Smoke class (D-20); no ND tier", "PMID 29721069 (Theranostics 2018)", "Europe PMC full text",
    "Mice (10 F + 10 M per 8-wk group); whole-body mainstream smoke from 2R4F reference cigarettes for 8 wk vs filtered air (sham)",
    "2 v 2 arrays; replicate 1 female, replicate 2 male (sex-specific RNA pools)", "Series raw intensity matrix (miRCURY LNA arrays)", "Not reported",
    "US National Cancer Institute contract HHSN261201200015", "No competing interests", "N", ["POOL", "SEX"],
    "Brain showed 0 smoke-altered miRNAs in the paper; replicate = sex.",
    cells=["M:WB|Smoke:whole-body mainstream cigarette smoke (2R4F), 8 wk|filtered air (sham)|2|2|miRNA arrays; one female and one male pool per group|Mus musculus"]),
"GSE59927": R("INCL", "E", "R-3", "None (DrugMatrix toxicogenomics resource)", "GEO series and sample metadata",
    "Male Sprague-Dawley rats; nicotine 75 mg/kg/d oral gavage for 0.25, 1, 3 and 5 d vs time-matched water-gavage vehicle; brain",
    "10 nicotine v 7 vehicle arrays (individual animals per DrugMatrix design)", "CodeLink raw files per sample (GPL5425)", "Not reported",
    "DrugMatrix (originally Iconix Pharmaceuticals; NIEHS / National Toxicology Program)", "Not applicable", "N", ["NOPAPER"],
    "High toxicology dose; use only the brain SubSeries on GPL5425."),
"GSE47474": R("INCL", "P", "R-2", "PMID 23874651 (nicotine) and 23536882 (strain contrast), PLoS One 2013", "Europe PMC full text",
    "Adult male F344 rats (Harlan); nicotine 0.25 mg/kg s.c. twice daily (07:00, 16:00) for 17 d vs saline; dorsal HIP, PFC, dorsal STR punches (3 mm)",
    "12 v 12 animals per region; regions from the same animals", "FASTQ (SRA SRP023266); GEO has transcript FPKM only", "Bioanalyzer checked (RIN not reported); randomisation and blinding not reported",
    "NIH NIDA DA-013783, DA-016149, DA-026356", "No competing interests", "N", ["BEHAV", "NREPORT", "FPKM"],
    "All animals had been used in an earlier behavioural study (paper ref. 43).",
    cells=["P:HIP|Nic-repeated:nicotine 0.25 mg/kg s.c. twice daily, 17 d|saline|12|12|adult male F344; dorsal HIP punches; FASTQ SRP023266",
           "P:PFC|Nic-repeated:nicotine 0.25 mg/kg s.c. twice daily, 17 d|saline|12|12|adult male F344; same animals",
           "P:STR|Nic-repeated:nicotine 0.25 mg/kg s.c. twice daily, 17 d|saline|12|12|adult male F344; dorsal striatum; same animals"]),
"PMID:39289039": R("INCL", "P", "R-2 (18 d) / R-3 (3 d)", "PMID 39289039 (J Neurochem 2025)", "Europe PMC full text",
    "C57BL/6JJcl (CLEA) 8-10 wk, males and females; nicotine hydrogen tartrate 0.5 mg/kg (salt) i.p. daily for 3 or 18 d vs saline; mPFC punch 65 min after the last dose",
    "3 F + 3 M per group and duration (individual animals); tissue cohort separate from the behaviour cohort", "FASTQ and gene count tables (DDBJ PRJDB17923)",
    "Not reported; dose allocation by stratified randomisation (behaviour); blinding not reported", "JSPS KAKENHI, AMED, JST and foundations (Japan)",
    "No competing interests", "N", ["ACUTE", "SALT", "SEX"], "Dose as salt (about 0.18 mg/kg free base).",
    cells=["P:mPFC|Nic-repeated:nicotine tartrate 0.5 mg/kg i.p. daily x 18 d; mPFC 65 min after the last dose|saline|6|6|C57BL/6JJcl 9-11 wk; 3F+3M; PRJDB17923",
           "E:mPFC|Nic-repeated:nicotine tartrate 0.5 mg/kg i.p. daily x 3 d (R-3); mPFC 65 min after the last dose|saline|6|6|same study; 3F+3M"]),
"PMID:39574597": R("INCL", "P", "R-2 (5 d/wk; borderline)", "PMID 39574597 (bioRxiv 2024; smokingMouse)", "Europe PMC full text (preprint)",
    "Adult female C57BL/6J (dams and non-pregnant females); nicotine 1.5 mg/kg free base s.c. twice daily, 5 d/wk, from the pre-pairing week to E17; smoke arm: chronic cigarette smoke vs air",
    "Deposited adult frontal cortex: nicotine 12 v vehicle 11; smoke 12 v air 12 (individual animals)", "FASTQ (PRJNA1175674) + smokingMouse Bioconductor package",
    "RNA QC by SPEAQeasy; randomisation and blinding not reported", "NIH R01EY033765, R01EY031594, R01EY035805, R01DA042090, R01MH105592; Lieber Institute",
    "One author now employed by Neumora Therapeutics (unrelated); no other competing interests", "N", ["PREG", "QCN", "NREPORT", "BORDER"],
    "Use deposited n (authors' QC kept fewer adult brains); pregnancy status as covariate (check balance in smokingMouse colData at P3).",
    cells=["P:FCX|Nic-repeated:nicotine 1.5 mg/kg s.c. twice daily, 5 d/wk (pre-pairing to E17)|vehicle|11|12|adult females (dams and non-pregnant); pregnancy covariate; PRJNA1175674",
           "S:FCX|Smoke:chronic cigarette smoke (adult females, pregnant and non-pregnant)|air control|12|12|D-20 class; pregnancy covariate"]),
"GSE181547": R("INCL", "P", "R-2", "PMID 36781202 (Genes Brain Behav 2023)", "Europe PMC full text",
    "Male C57BL/6J and DBA/2J (JAX), 9 wk at start; nicotine 24 mg/kg/d free base by s.c. minipump for 14 d; chronic: NAc at the end of day 15 on pump; withdrawal: pump removed, NAc 24 h later",
    "Individual NAc per array: chronic 12 v 11, withdrawal 12 v 11 (B6 + D2)", "Affymetrix MTA 1.0 CEL files", "RIN > 8 (all samples); randomisation and blinding not reported",
    "NIH NIDA R01DA032246", NONE, "N", [], "Withdrawal signs were measured in separate BXD cohorts, so the array cohort is R-2. Strain as covariate.",
    cells=["P:NAc|Nic-repeated:nicotine 24 mg/kg/d s.c. minipump, 14 d (on pump at sacrifice)|saline minipump|12|11|male; B6 (6 v 5) + D2 (6 v 6); strain covariate; MTA 1.0 CEL",
           "P:NAc|Nic-withdrawal:24-h spontaneous withdrawal (pump removed after 14 d)|saline minipump removed|12|11|male; B6 (6 v 6) + D2 (6 v 5)"]),
"GSE211983": R("INCL", "P", "R-2", "PMID 39936411 (Curr Alzheimer Res 2024)", "Abstract + GEO metadata",
    "WT mice (PS1/PS2 cDKO littermate line); nicotine 100 µg/mL drinking water for 3 mo from 8 mo of age; PFC at 11 mo; fear conditioning and nest building before sacrifice",
    "4 v 4 animals (WT arms only)", "Per-sample count text files + FASTQ (SRA)", "Not reported", "Not listed in PubMed", "Not listed",
    "Y: authors at the Joint Institute of Tobacco and Health, Yunnan Academy of Tobacco Agricultural Science", ["TOB", "BEHAV", "ABS", "NREPORT"],
    "Only primary nicotine study in mouse PFC (overlap cell with 6 AD studies).",
    cells=["P:PFC|Nic-repeated:nicotine 100 µg/mL drinking water, 3 mo (8 to 11 mo of age)|water|4|4|WT; 11 mo at sacrifice; behaviour-tested; DKO arms not used"]),
"PRJNA910147": R("INCL", "P", "R-2", "PMID 36797299 (Nat Commun 2023)", "Europe PMC full text + author reply (C-08)",
    "Male C57BL/6J aged mice; nicotine in drinking water for 6 mo; whole brain at about 13 mo", "3 v 3 animals (C1-C3, N1-N3; confirmed by the author)",
    "FASTQ only (SRA)", "Not reported", "Shenzhen Science and Technology Program; CAS and Guangdong key laboratories", "No competing interests", "N", ["NREPORT"],
    "Methods text says 'four samples'; the author confirmed six (3 v 3). Low oral dose (2 µg/mL per v19 note)."),
"GSE115188": R("INCL", "P", "R-2", "PMID 29912970 (PLoS One 2018)", "Europe PMC full text",
    "Female C57BL/6J from PND 28; nicotine 200 µg/mL free base 22 h/day for 10 d (PND 35-45); last nicotine access about 4 h before sacrifice",
    "4 v 4 animals (water-water v nicotine-water; ethanol arms not used)", "Gene counts + FPKM (GEO) + FASTQ (SRA)", "Randomly assigned; blinding not reported",
    "NIH NIAAA AA019447; NIDA P50 DA039838", "No competing interests", "N", [],
    "Upgraded from exploratory: nicotine access continued through days 7-10, so 10 d daily exposure (R-2).",
    cells=["P:WB|Nic-repeated:nicotine 200 µg/mL drinking water 22 h/day, 10 d (PND 35-45)|water|4|4|adolescent female C57BL/6J; whole brain incl. cerebellum; ethanol arms not used"]),
"GSE117069": R("INCL", "P", "R-2", "PMID 31965003 (Sci Rep 2020)", "Europe PMC full text",
    "Male C57BL/6J (JAX) from 6 wk; nicotine tartrate 200 µg/mL base + saccharin 3 g/L in drinking water for 6 wk vs tartaric acid + saccharin; withdrawal 48 h or 4 wk",
    "4-5 libraries per group and region, each from RNA pooled from 4 mice; MHb, IPN, NAc from the same mice", "TPM / RPM xlsx (GEO) + FASTQ (SRA SRP153360)",
    "Not reported", "NIH NIDA F30DA036312, R21DA033543, R21DA031952; NHGRI U24HG009446", "No competing interests", "N",
    ["POOL", "FPKM"], "Behaviour was tested in separate mice. The chronic and 48-h withdrawal contrasts share one control group."),
"CRA007157": R("INCL", "P", "R-1", "PMID 35832393 (Front Mol Neurosci 2022)", "Europe PMC full text",
    "Male Sprague-Dawley 7 wk; nicotine i.v. self-administration 30 µg/kg/infusion, FR1-FR3, 27 daily 1-h sessions vs saline self-administration; food restricted; NAc within 2 h of the last session",
    "7 v 7 animals", "FASTQ (GSA PRJCA009953)", "Not reported (sequenced at BGI)", "State Tobacco Monopoly Bureau key projects; Young Elite Scientist Sponsorship Program",
    "No competing interests declared", "Y: all authors at China National Tobacco Quality Supervision & Test Center; funded by the State Tobacco Monopoly Bureau",
    ["TOB", "ACUTE", "FOOD"], "Only R-1 primary cell in group 1. Harmane arms not used.",
    cells=[f"P:NAc|Nic-SA:nicotine i.v. self-administration 30 µg/kg/infusion, 27 d; NAc within 2 h of the last session|saline self-administration|7|7|male SD 7 wk; GSA PRJCA009953|{RAT}"]),
"GSE86828": R("INCL", "S", "R-2", "PMID 31399937 (J Mol Neurosci 2019)", "Abstract + GEO metadata",
    "APP/PS1 mice at 7 and 18 mo; nicotine by s.c. minipump for 14 d vs saline (v19 audit)", "3 v 3 per age (6 v 6)", "RPKM table (GEO) + FASTQ (SRA SRP089721)",
    "Not reported", "NSFC 81171197, 81220108010", "Not listed", "N", ["ABS", "FPKM", "NREPORT"], "Nicotine within an AD model only (D-22): no WT arm."),
"PRJCA074229": R("INCL", "S", "R-2", "Front Aging Neurosci 2026 (doi 10.3389/fnagi.2026.1947643; not yet in PubMed)", "Full text checked in the v19 audit (2026-10-22) + GSA metadata",
    "Sprague-Dawley rats; nicotine 0.5 mg/kg/d i.p. with D-galactose 180 mg/kg/d for 49 d vs D-galactose alone; hippocampus", "12 v 12 animals (6 F + 6 M)",
    "FASTQ (GSA CRA050070) + author DE tables", "Not reported", "Beijing Life Science Academy grants", "No commercial conflicts declared",
    "Y: authors at China National Tobacco Quality Supervision & Test Center / Beijing Life Science Academy", ["TOB", "SEX"], "Nicotine only within the D-galactose background (D-22)."),
"GSE47474:HIV1Tg": R("INCL", "S", "R-2", "PMID 23874651 (PLoS One 2013)", "Europe PMC full text", "As GSE47474, in HIV-1 transgenic F344 rats",
    "12 v 12 per region", "FASTQ (SRA SRP023266)", "As GSE47474", "NIH NIDA", "No competing interests", "N", ["BEHAV", "NREPORT", "FPKM"], "D-22 background."),
"GSE303257": R("UNC", "S", "Unknown", "None found (GEO title: 'Nicotine alleviates Parkinson's disease by restoring BDNF-AMPK-mediated lipid metabolism homeostasis')",
    "GEO series and sample metadata", "Rats with 6-OHDA lesion; nicotine vs no nicotine; caudate-putamen and substantia nigra; dose, route, duration not documented",
    "6 v 6 per region (a blank-control arm also exists)", "Gene count table + FASTQ (SRA)", "Not reported", "Not documented", "Not documented",
    "Y: GEO contact at China National Tobacco Quality Supervision & Test Center", ["TOB", "NOPAPER", "NREPORT"],
    "Regimen unknown, so no ND tier; await the paper (GEO updated 2026-10-01)."),
"CRA016632": R("UNC", "S", "R-3 (CPP only)", "PMID 40082601 (Commun Biol 2025) and PMID 41395251 (Research 2025)", "Europe PMC full text (both)",
    "Male C57BL/6J WT (and Arvcf-KO, not used); nicotine 0.5 mg/kg/d s.c. in a 7-day CPP regimen vs saline; VTA dissected within 2 h after a final s.c. injection",
    "3 v 3 animals (snRNA, pseudobulk per animal)", "snRNA FASTQ (GSA CRA016632)", "Not reported",
    "NSFC 82271560; China Precision Medicine Initiative; Joint Research Institute of Tobacco and Health of China (2021JC06)", "No competing interests",
    "Y: funding from the Joint Research Institute of Tobacco and Health of China", ["TOB", "ACUTE", "BATCH"],
    "Paper: injections and VTA dissection done 'in a batch-wise manner' by group, so group may be fully confounded with processing batch (protocol 6.1).",
    cells=["S:VTA|Nic-CPP:nicotine 0.5 mg/kg/d s.c., 7-d CPP; VTA within 2 h of a final injection|saline|3|3|snRNA; male; pseudobulk per animal; dissection batch-wise by group"]),
"GSE89899": R("INCL", "S", "R-2", "PMID 28219337 (BMC Genomics 2017)", "Europe PMC full text",
    "Male GIN (FVB background) and YFPH (B6) mice 5-7 wk; nicotine hydrogen tartrate 48 mg/kg/d (salt) by s.c. minipump for 14 d vs saline; FACS-sorted cortical Sst interneurons and Thy1 pyramidal neurons",
    "3 v 3 per cell type (individual animals)", "Fragment table (GEO) + FASTQ (SRA)", "Low-input SMARTer libraries; RIN not reported",
    "NSFC 81171197, 81220108010", "No competing interests", "N", ["SALT", "NREPORT", "FPKM"], "Dose as salt (about 17 mg/kg/d free base)."),
"GSE137175": R("INCL", "S", "R-2", "PMID 29158387 (PNAS 2017)", "PMC web page (full text)",
    "ChAT-TRAP (DW167) mice, B6J background; nicotine 500 mg/L in 0.2% saccharin drinking water for 6 wk vs saccharin; MHb TRAP",
    "2 v 2 IP pools (4 mice each)", "Per-sample counts (GEO) + FASTQ (SRA)", "Not reported", "NIH P30 DA035756; DFG fellowship", "Not stated", "N", ["POOL"],
    "IPN α5-Amigo1 / Epyc nicotine TRAP arms (paper datasets S6-S9) are not mappable from GEO labels; not counted."),
"GSE142400": R("INCL", "S", "R-2 (5 d/wk; borderline)", "PMID 32243899 (Brain Behav Immun 2020)", "Abstract + GEO metadata",
    "C57BL/6 mice; e-cigarette vapour (18 mg/mL nicotine e-liquid) vs nicotine-free vapour, and cigarette smoke vs room air; 2 h/day, 5 d/wk, 8 wk (v19); cerebral microvessels",
    "e-cig 4 v 3; smoke 4 v 4", "Per-sample gene counts (GEO) + FASTQ (SRA)", "Not reported", "NIH NIDA, NCI", "No competing financial interests", "N",
    ["ABS", "BORDER"], ""),
"GSE319475": R("INCL", "S", "R-2 (R-1 if the sequenced mice had withdrawal testing)", "PMID 41903536 (Neuron 2026): same authors; Pum1 / calcium-channel finding in both",
    "GEO metadata + PubMed abstract", "WT mice; nicotine ditartrate 4 mg/kg i.p. twice daily for 14 d, then saline (days 15-17); MHb on day 17; cholinergic neurons by FACS",
    "4 control (saline 17 d) v 6 withdrawal", "FPKM matrix (GEO) + FASTQ (SRA)", "Not reported", "Not in abstract", "Not stated", "N", ["SALT", "FPKM", "ABS"],
    "This is the data of PMID 41903536 (pending record from Screen 2, contact C-18): record that one as LINK.",
    cells=["S:MHb-ChAT neurons|Nic-withdrawal:nicotine ditartrate 4 mg/kg i.p. twice daily x 14 d, then saline to day 17 (spontaneous withdrawal)|saline 17 d|4|6|FACS cholinergic neurons; data of PMID 41903536"]),
"PRJNA1521358": R("PEND", "E", "R-3 (assumed; verify)", "None found (C-05 asked for it)", "BioProject and SRA metadata",
    "Mice; nicotine (CPP per sample labels) vs saline; VTA and NAc; regimen unverified", "5 v 5 per region", "FASTQ only (SRA)", "Not reported", "Not documented",
    "Not documented", "Y: submitter Beijing Life Science Academy (tobacco-industry research institute)", ["TOB", "NOPAPER", "NREPORT"],
    "Awaiting C-05 (regimen, linked paper, animal overlap with PRJNA1533848)."),
"PRJNA1533848": R("PEND", "E", "R-3 (assumed; verify)", "None found (C-05 asked for it)", "BioProject and SRA metadata",
    "Mice; 'chronic nicotine exposure and withdrawal' (BioProject title); HIP, PFC, SN, STR, NAc, VTA; regimen unverified", "5 v 5 per region; withdrawal 6 v 5",
    "FASTQ only (SRA)", "Not reported", "Not documented", "Not documented", "Y: submitter Beijing Life Science Academy", ["TOB", "NOPAPER", "NREPORT"],
    "Awaiting C-05."),
"GSE15774": R("INCL", "E", "R-3", "PMID 20459597 (Genome Biol 2010); PMID 24010892 (BMC Genomics 2013)", "Europe PMC full text",
    "Male C57BL/6J 8-10 wk; single nicotine 1 mg/kg i.p.; striatum 1, 2, 4 or 8 h later vs saline", "12 v 12 arrays (2 mice pooled per array)",
    "Raw and normalised matrices (GEO; Illumina arrays)", "Not reported", "EU FP6/FP7 grants; Polish MSHE", "Not stated", "N", ["POOL", "ACUTE"], "Acute class."),
"GSE291083": R("INCL", "E", "R-3", "PMID 40663491 (Glia 2025); preprint PMID 38854016", "Europe PMC full text (preprint)",
    "WT C57BL/6J mice 2-6 mo; single nicotine 0.2 mg/kg i.p. vs saline; hippocampus 24 h later", "6 v 6 animals", "Gene counts (GEO) + FASTQ (SRA)", "Not reported",
    "NIH NIDA, NIA, NINDS, NIMH; Linda Crnic Institute", "Not stated", "N", [], "Sex of the nicotine cohort not stated.",
    cells=["E:HIP|Nic-acute:nicotine 0.2 mg/kg i.p., single dose; hippocampus 24 h later|saline|6|6|WT C57BL/6J 2-6 mo; counts (batch 2)"]),
"GSE6388": R("INCL", "E", "R-3", "PMID 17997037 (Neurosci Lett 2007)", "Abstract + GEO metadata",
    "Juvenile male C57BL/6N; nicotine 10 mg/kg i.p. three times (seizure-inducing); hippocampus and neocortex 1 wk later", "6 v 6 arrays per region (animal per array not stated)",
    "Affymetrix CEL files (MG-U74Av2)", "Not reported", "Not listed", "Not listed", "N", ["SEIZ", "ABS"], "Kainate arms not used."),
"GSE6614": R("INCL", "E", "R-3", "PMID 17456735 (Physiol Genomics 2007)", "Abstract + GEO metadata",
    "WT C57BL/6J mice 6-9 wk, mixed sex; seizure-inducing nicotine i.p.; whole brain 1 h after the seizure vs untreated (no injection)",
    "6 v 3 arrays", "Affymetrix CEL files (U74Av2)", "Not reported", "Not listed", "Not listed", "N", ["SEIZ", "ACUTE", "ABS"],
    "Control is untreated, not vehicle-injected. nAChR-mutant arms not used."),
"SUPP:eLife24771-HIP": R("INCL", "E", "R-3", "PMID 28196335 (eLife 2017)", "Europe PMC full text",
    "Male F1 offspring of control (tartaric acid) fathers, 7 wk; nicotine 200 µg/mL free base in drinking water for 6 d, then about 19 h without nicotine; hippocampus (0.5 mm punches) vs nicotine-naive",
    "7 chronic v 8 naive animals", "Per-animal ppm table (eLife supplementary file 1); no raw reads", "Not reported", "NIH NIDA, NICHD", "No competing interests", "N",
    ["PROC"], "Offspring of nicotine-exposed fathers and the 'chronic + stimulation' arm not used."),
"GSE280272": R("INCL", "E", "R-3", "PMID 39761763 (Genomics 2025)", "Abstract + GEO metadata",
    "Male C57BL/6 mice; nicotine for 4 d (dose and route not documented in the abstract); NAc; open-field and CPP tests in the study",
    "4 v 4", "FPKM xlsx (GEO) + FASTQ (SRA)", "Not reported", "Not listed", "No competing interests", "N", ["ABS", "FPKM", "NREPORT"],
    "Arecoline and caffeine arms not used."),
"GSE157726": R("INCL", "E", "R-3", "PMID 34007041 (Neuropsychopharmacology 2021)", "Europe PMC full text",
    "Reciprocal F1 (F344 x BN) rats, 8 M + 8 F per group; nicotine 0.4 mg/kg daily for 4 d vs saline; VTA, NAc core and NAc shell 2 wk later",
    "16 v 16 animals per region; regions from the same animals", "Raw counts (GEO) + FASTQ (SRA)", "Randomly assigned (behaviour cohorts); blinding not reported",
    "NIH DA041600", "No conflicts of interest", "N", ["SEX"], "Parental origin of the F1 cross as covariate.",
    cells=[f"E:VTA|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d; tissue 2 wk later|saline|16|16|F1 F344 x BN (reciprocal); 8M+8F|{RAT}",
           f"E:NAc-core|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d; tissue 2 wk later|saline|16|16|same animals|{RAT}",
           f"E:NAc-shell|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d; tissue 2 wk later|saline|16|16|same animals|{RAT}"]),
"PMID:30504847": R("INCL", "M", "R-1", "PMID 30504847 (Sci Rep 2018)", "Europe PMC full text + supplement (sample codes only)",
    "Sprague-Dawley rats, both sexes; nicotine i.v. self-administration 0.03 mg/kg/infusion, VR3, 22 daily 1-h sessions vs yoked saline; PFC",
    "12 yoked saline (MS1-7, FS1-5) v 12 nicotine (MN1-6, FN1-6) from the supplement sample codes", "Per-sample miRNA counts only in a PDF table (supplement); raw reads not deposited",
    "RIN > 7 for library construction; randomisation and blinding not reported", "State of Nebraska LB506 Cancer and Smoking grant; NIH DA014241 (author support)",
    "No competing interests", "N", ["PDF", "SEX"],
    "Methods list 7 nicotine / 6 saline males; the supplement codes show 6 / 7. Use the codes. PDF table needs a validated extraction (check against Table S1) or the authors' file.",
    cells=[f"M:PFC|Nic-SA:nicotine i.v. self-administration 0.03 mg/kg/infusion, 22 d|yoked saline|12|12|7M+5F saline, 6M+6F nicotine; counts in supplement PDF|{RAT}"]),
"GSE280738": R("INCL", "M", "R-3 (3 d; precipitated withdrawal)", "PMID 39616277 (Commun Biol 2024)", "Europe PMC full text",
    "Male C57BL/6N 7 wk; nicotine ditartrate 0.5 mg/kg i.p. for 3 d, mecamylamine 3 mg/kg on day 4 (precipitated withdrawal); dorsal striatum in the protracted phase (1-7 d after)",
    "3 v 3 animals", "FASTQ (SRA) + DESeq2 table (GEO)", "Not reported", "National Research Foundation of Korea; Korean Ministry of Food and Drug Safety",
    "No competing interests", "N", ["SALT", "BORDER"],
    "Tier conflict: withdrawal precipitated (R-1 element) but exposure only 3 d (R-3). Conservative R-3 until the researcher sets a rule."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJCA024389'].update(dec='PEND', code='')
D3['PRJCA024389']["note"] += ' Researcher 2026-10-29: pending the C-05 reply (paper, regimen, last-dose interval).'
D3['GSE303257'].update(dec='PEND', code='')
D3['GSE303257']["note"] += ' Researcher 2026-10-29: pending the paper (regimen undocumented).'
D3['CRA016632'].update(dec='EXCL', code='X11')
D3['CRA016632']["note"] += ' Researcher 2026-10-29: excluded: group fully confounded with processing batch (protocol 6.1).'

# D-26 (researcher, 2026-10-29): 3-6 d of daily (repeated) nicotine = R-2 with the BORDER flag; acute exposure (a single dose or a few
# doses within a day or two) = excluded (X14). The 5 d/wk schedules stay R-2 (borderline).
B26 = "R-2 (3-6 d daily; borderline, D-26)"
for k in ["GSE15774", "GSE291083", "GSE6614", "GSE6388"]:
    D3[k].update(dec="EXCL", code="X14", role="E")
    D3[k]["note"] += " D-26: acute exposure only (single or few doses), excluded."
D3["GSE59927"].update(role="P", tier=B26, flags=D3["GSE59927"]["flags"] + ["BORDER", "BATCH"], cells=[
    f"P:WB|Nic-repeated:nicotine 75 mg/kg/d oral gavage x 3 or 5 d (R-2 borderline, D-26)|time-matched water-gavage vehicle|6|5|DrugMatrix brain, CodeLink GPL5425; 0.25-d and 1-d arms (acute) not used; vehicle arrays extracted on another date than the nicotine arrays (batch)|{RAT}"])
D3["GSE59927"]["note"] += (" D-26: 3-d and 5-d arms only (nicotine 2 + 3 v water 3 + 3). All water-vehicle arrays were extracted on 2002-03-29 and all"
                           " nicotine arrays on 2002-04-16/17, so group may be confounded with processing batch (protocol 6.1; as in CRA016632).")
D3["PMID:39289039"].update(tier="R-2 (18 d) / R-2 borderline (3 d, D-26)", flags=D3["PMID:39289039"]["flags"] + ["BORDER"], cells=[
    "P:mPFC|Nic-repeated:nicotine tartrate 0.5 mg/kg i.p. daily x 18 d; mPFC 65 min after the last dose|saline|6|6|C57BL/6JJcl 9-11 wk; 3F+3M; PRJDB17923",
    "S:mPFC|Nic-repeated:nicotine tartrate 0.5 mg/kg i.p. daily x 3 d (R-2 borderline, D-26); mPFC 65 min after the last dose|saline|6|6|same study as the 18-d primary arm (not a second study); 3F+3M"])
D3["GSE280272"].update(role="P", tier=B26, flags=D3["GSE280272"]["flags"] + ["BORDER"], cells=[
    "P:NAc|Nic-repeated:nicotine, 4-day exposure (dose per paper; R-2 borderline, D-26)|saline|4|4|C57BL/6 male; animal mapping pending"])
D3["GSE157726"].update(role="P", tier=B26, flags=D3["GSE157726"]["flags"] + ["BORDER"], cells=[
    f"P:VTA|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d (R-2 borderline, D-26); tissue 2 wk later|saline|16|16|F1 F344 x BN (reciprocal); 8M+8F|{RAT}",
    f"P:NAc-core|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d (R-2 borderline, D-26); tissue 2 wk later|saline|16|16|same animals|{RAT}",
    f"P:NAc-shell|Nic-repeated:nicotine 0.4 mg/kg daily x 4 d (R-2 borderline, D-26); tissue 2 wk later|saline|16|16|same animals|{RAT}"])
D3["SUPP:eLife24771-HIP"].update(role="P", tier=B26, flags=D3["SUPP:eLife24771-HIP"]["flags"] + ["BORDER"], cells=[
    "P:HIP|Nic-withdrawal:oral nicotine 6 d (R-2 borderline, D-26) + about 19 h withdrawal|naive|8|7|per-animal ppm (eLife supplementary file 1); male offspring of control (TA) fathers"])
D3["GSE280738"].update(tier="R-2 (3 d daily + precipitated withdrawal; borderline, D-26)")
D3["GSE280738"]["note"] += " D-26: R-2 borderline."
for k in ["GSE59927", "GSE280272", "GSE157726", "SUPP:eLife24771-HIP"]:
    D3[k]["note"] += " D-26: role exploratory -> primary-eligible (R-2 borderline)."

# D-28 (researcher, 2026-10-29): nicotine records whose groups may be confounded with processing batch are kept, flagged BATCH
# (CRA016632, GSE59927); an exception to protocol 6.1 to be written into protocol v1.6.
D3["CRA016632"].update(dec="INCL", code="")
D3["CRA016632"]["note"] += " D-28: reinstated by the researcher (kept with the BATCH flag); tier stays R-3 (CPP only), secondary cell."
D3["GSE59927"]["note"] += " D-28: kept by the researcher with the BATCH flag."

# D-30 (researcher, 2026-11-08): a nicotine record whose regimen details (dose, route, schedule, withdrawal length) are not reported, and
# whose authors have not replied, is included instead of kept pending when the depositors' own description rules out acute exposure.
# Class and ND_tier take the most conservative reading of the documented design, the flag NOREG is set, and the result is named by that
# tier; the pre-specified sensitivity analysis restricted to R-1/R-2 (protocol 4.1) removes these cells. Contact C-05 is no longer needed
# for inclusion. GSE303257 stays pending: its description ('nicotine vs no nicotine') does not rule out acute exposure.
FLAGS["NOREG"] = "Dose, route, schedule or withdrawal length not reported: conservative class and tier, removed by the R-1/R-2 sensitivity analysis (D-30)"
Z30 = "cohort=Zhengzhou nicotine CPP (PRJNA1521358, PRJNA1533848)"
T30 = "R-3 (CPP paradigm; dose, route, schedule and withdrawal length not reported; D-30)"
CPP30 = "chronic nicotine in a CPP paradigm, tissue after CPP completion (dose, route and schedule not reported)"
WD30 = "withdrawal after chronic nicotine in a CPP paradigm (withdrawal length not reported)"
D3["PRJNA1533848"].update(dec="INCL", role="P", tier=T30, flags=D3["PRJNA1533848"]["flags"] + ["NOREG"],
    design="C57BL/6 mice (sex and age not reported); chronic nicotine exposure in a conditioned place preference (CPP) paradigm vs saline, tissue after "
           "CPP completion (N v S: HIP, PFC, SN, CPU; the VTA and NAc of the same animals are PRJNA1521358); withdrawal groups after CPP (NW v SW, six "
           "regions); samples collected 2021-04-06 at CTQTC Zhengzhou; dose, route, schedule and withdrawal length not reported (BioProject descriptions)",
    units="N v S 5 v 5 per region; NW v SW 5 v 6 per region; same animals across regions (one region per cell)",
    note="D-30: included without the C-05 reply (BioProject: chronic nicotine in a CPP paradigm, with withdrawal groups, so not acute); conservative "
         "class (Nic-CPP; Nic-withdrawal) and tier R-3; flag NOREG. Hippocampus: check the choroid-plexus panel (pilot run N1_HIP: Ttr 2,408 CPM).",
    cells=[f"P:HIP|Nic-CPP:{CPP30}|saline|5|5|{Z30}", f"P:PFC|Nic-CPP:{CPP30}|saline|5|5|{Z30}", f"P:SN|Nic-CPP:{CPP30}|saline|5|5|{Z30}",
           f"P:STR|Nic-CPP:{CPP30}|saline|5|5|caudate-putamen; {Z30}"]
          + [f"P:{t}|Nic-withdrawal:{WD30}|saline withdrawal|6|5|{'caudate-putamen; ' if t == 'STR' else ''}{Z30}" for t in ("HIP", "PFC", "SN", "STR", "NAc", "VTA")])
D3["PRJNA1521358"].update(dec="INCL", role="P", tier=T30, flags=D3["PRJNA1521358"]["flags"] + ["NOREG"],
    design="Same experiment as PRJNA1533848 (animals N1-N5 and S1-S5, collected 2021-04-06): VTA and NAc after completion of a CPP paradigm with chronic "
           "nicotine vs saline; dose, route and schedule not reported (BioProject description)",
    note="D-30: included without the C-05 reply; companion of PRJNA1533848 (same animals, other regions); conservative class Nic-CPP and tier R-3; flag NOREG.",
    cells=[f"P:VTA|Nic-CPP:{CPP30}|saline|5|5|{Z30}", f"P:NAc|Nic-CPP:{CPP30}|saline|5|5|{Z30}"])
D3["PRJCA024389"].update(dec="INCL", tier="R-3 (chronic per the depositors; dose, route and duration not reported; D-30)",
                         flags=D3["PRJCA024389"]["flags"] + ["NOREG"])
D3["PRJCA024389"]["note"] += " D-30 (2026-11-08): included without the C-05 reply; conservative tier R-3; flag NOREG."
