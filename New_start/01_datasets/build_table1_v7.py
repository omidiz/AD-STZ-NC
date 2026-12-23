"""Version 7 (v6 in English). Version 6 (v5 with Persian text right-to-left, right-aligned and larger). Version 5 (v4 + a details row under each project). Version 4 (mouse only; no exposure shorter than 7 days; hippocampus and prefrontal cortex only, no acute exposure). Build the rodent nicotine dataset table (Word) in the layout of table 1 of the supervisor's RNA_SEQ file.
Inputs: ENA run tables + BioSample attributes (scratchpad/ena/*.attr.tsv, *.exp.tsv), repository sample sheets (C3_samples.tsv,
F1_fastq_runs.tsv), GEO sample metadata (search/screen2/geo_samples.tsv.gz).
Outputs: <out>.docx and <out>.tsv (one row per sample: project, section, group, sample name, accession)."""
import csv, gzip, os, re, sys
import pandas as pd
import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Twips

ENA, REPO, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
# Run from the repository root:
#   python New_start/01_datasets/build_table1_v7.py New_start/01_datasets/sources_ENA_2026-11-18 . New_start/01_datasets/Table1_v7_Mouse_Nicotine_HIP_PFC_details_EN
R = REPO + "/analysis/rodent/"

# ---------------------------------------------------------------- data access
def attr(p):
    return list(csv.DictReader(open(f"{ENA}/{p}.attr.tsv"), delimiter="\t"))

def byname(p, key="name"):
    return {r[key]: r for r in attr(p)}

c3 = pd.read_csv(R + "C3_samples.tsv", sep="\t", dtype=str)
f1 = pd.read_csv(R + "F1_fastq_runs.tsv", sep="\t", dtype=str)
geo = pd.read_csv(REPO + "/search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str)

def gsm2run(p):
    rows = list(csv.DictReader(open(f"{ENA}/{p}.exp.tsv"), delimiter="\t"))
    d = {}
    for r in rows:
        d.setdefault(r["sample_alias"], []).append(r["run_accession"])
    return {k: ", ".join(sorted(v)) for k, v in d.items()}

def nkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]

# ---------------------------------------------------------------- table model
# block = dict(species, treat, project, link, platform, sections=[...])
# section = dict(head=(h1, h2) or None, pairs=1|2|'mi', rows=[(n1, a1, n2, a2) or None for a blank row])
BLOCKS, FLAT = [], []

def S(rows, head=None, pairs=2):
    return dict(head=head, rows=rows, pairs=pairs)

def zip2(left, right):
    """left/right: lists of (name, acc); padded with empty cells."""
    n = max(len(left), len(right))
    left = left + [("", "")] * (n - len(left)); right = right + [("", "")] * (n - len(right))
    return [(a[0], a[1], b[0], b[1]) for a, b in zip(left, right)]

def one(lst):
    return [(n, a, "", "") for n, a in lst]

def B(species, treat, project, link, platform, sections, note=None):
    BLOCKS.append(dict(species=species, treat=treat, project=project, link=link, platform=platform, sections=sections))
    for s in sections:
        for r in s["rows"]:
            if r is None: continue
            pairs = [(r[0] + " (mRNA)", r[1]), (r[0] + " (miRNA)", r[2])] if s["pairs"] == "mi" else [(r[0], r[1]), (r[2], r[3])]
            for i, (n, a) in enumerate(pairs):
                if a or (n and not n.endswith("RNA)")):
                    col = (s["head"][0] if s["pairs"] == "mi" else s["head"][i]) if s["head"] else ""
                    FLAT.append(dict(Species=species, Project=project, Section=col, Sample=n, Accession=a, Platform=platform))

def bp(p): return f"https://www.ncbi.nlm.nih.gov/bioproject/{p}"

MM, RN = "Mus musculus", "Rattus norvegicus"

# 1. PRJNA1533848: CPP (N v S, 4 regions) and withdrawal after CPP (NW v SW, 6 regions)
d = byname("PRJNA1533848")
def g(prefix, tissue, ids):
    return [(f"{prefix}{i}_{tissue}", d[f"{prefix}{i}_{tissue}"]["run"]) for i in ids if f"{prefix}{i}_{tissue}" in d]
secs = []
for t1, t2 in [("HIP", "PFC")]:
    secs.append(S(zip2(g("N", t1, range(1, 6)), g("N", t2, range(1, 6))) + [None] + zip2(g("S", t1, range(1, 6)), g("S", t2, range(1, 6))),
                  head=(f"CPP – {t1}", f"CPP – {t2}")))
for t1, t2 in [("HIP", "PFC")]:
    secs.append(S(zip2(g("NW", t1, range(1, 7)), g("NW", t2, range(1, 7))) + [None] + zip2(g("SW", t1, range(1, 7)), g("SW", t2, range(1, 7))),
                  head=(f"Withdrawal – {t1}", f"Withdrawal – {t2}")))
B(MM, "Nicotine\n(CPP)\n&\nWithdrawal\nHIP, PFC", "PRJNA1533848", bp("PRJNA1533848"), "Illumina NovaSeq 6000", secs)

# 2. PRJNA1521358: NAc and VTA of the same CPP animals
d = byname("PRJNA1521358")
B(MM, "Nicotine\n(CPP)", "PRJNA1521358", bp("PRJNA1521358"), "Illumina NovaSeq 6000",
  [S(zip2(g("N", "NAc", range(1, 6)), g("N", "VTA", range(1, 6))) + [None] + zip2(g("S", "NAc", range(1, 6)), g("S", "VTA", range(1, 6))),
     head=("NAc", "VTA"))])

# 3. PRJDB17923 (PMID 39289039): mPFC, nicotine 3 d and 18 d, both sexes
d = attr("PRJDB17923")
def dd(days, grp):
    return sorted([(r["title"], r["run"]) for r in d if f"_{days}days_{grp}" in r["title"]], key=lambda x: nkey(x[0]))
B(MM, "Nicotine\n(18 days)\nmPFC", "PRJDB17923", "https://ddbj.nig.ac.jp/resource/bioproject/PRJDB17923", "Illumina NovaSeq 6000",
  [S(one(dd(18, "Nicotine")) + [None] + one(dd(18, "Saline")), head=("18 days", ""), pairs=1)])  # v4: 3-day arm removed (short exposure)

# 4. PRJNA1175674 (smokingMouse): adult female frontal cortex, nicotine and smoking experiments
d = attr("PRJNA1175674")
def sm(expt, grp):
    out = [(r["name"].replace("Sample_", ""), r["run"]) for r in d
           if f"isolate={expt}-exposure {grp} group" in r["attrs"] and "dev_stage=Adult" in r["attrs"] and "tissue=Brain" in r["attrs"]]
    return sorted(out, key=lambda x: nkey(x[0]))
B(MM, "Nicotine\nand\nSmoking\nFrontal Cortex", "PRJNA1175674", bp("PRJNA1175674"), "Illumina NovaSeq 6000",
  [S(zip2(sm("Nicotine", "experimental"), sm("Smoking", "experimental")) + [None] + zip2(sm("Nicotine", "control"), sm("Smoking", "control")),
     head=("Nicotine-exposure", "Smoking-exposure"))])

# 5. PRJNA1177499 (GSE280272): NAc, nicotine 4 d
d = attr("PRJNA1177499")
def tt(p, rx):
    return sorted([(r["title"].replace("C57BL/6, ", ""), r["run"]) for r in attr(p) if re.search(rx, r["title"])], key=lambda x: nkey(x[0]))
B(MM, "Nicotine\nNAc", "PRJNA1177499", bp("PRJNA1177499"), "Illumina NovaSeq 6000",
  [S(one(tt("PRJNA1177499", "nicotine")) + [None] + one(tt("PRJNA1177499", "saline")), pairs=1)])

# 6. PRJNA910147: whole brain, nicotine in drinking water 6 mo
d = byname("PRJNA910147")
B(MM, "Nicotine\nWhole brain", "PRJNA910147", bp("PRJNA910147"), "MGISEQ-2000RS",
  [S(one([(f"N{i}", d[f"N{i}"]["run"]) for i in (1, 2, 3)]) + [None] + one([(f"C{i}", d[f"C{i}"]["run"]) for i in (1, 2, 3)]), pairs=1)])

# 7. PRJNA474041 (GSE115188): whole brain, adolescent nicotine (NW) v water (WW); ethanol arms not used
run = {r["sample"]: r for r in attr("PRJNA474041")}
d = attr("PRJNA474041")
def grp(rx):
    return sorted([(f"{re.search(r'group=(\w+)', r['attrs']).group(1)} – {r['title']}", r["run"]) for r in d if re.search(rx, r["attrs"])],
                  key=lambda x: nkey(x[0]))
B(MM, "Nicotine\nWhole brain", "PRJNA474041", bp("PRJNA474041"), "Illumina HiSeq 2500",
  [S(one(grp(r"group=NW;")) + [None] + one(grp(r"group=WW;")), pairs=1)])

# 8. PRJNA480998 (GSE117069): IPN, MHb, NAc; mRNA and miRNA of the same animals; chronic, 48-h and 4-wk withdrawal
d = attr("PRJNA480998")
idx = {}
for r in d:
    m = re.match(r"(IPN|MHb|NAc)_(mRNA|miRNA)_([A-Za-z]+?)(\d+)$", r["name"] or r["title"])
    if m:
        idx[(m.group(1), m.group(2), m.group(3).upper(), int(m.group(4)))] = r["run"]
label = {"NIC": "Chronic nicotine", "NAWD": "Withdrawal 48 h", "TA": "Chronic tartaric acid control",
         "NLWD": "Withdrawal 4 wk", "TAL": "Long tartaric acid control"}
secs = []
for t in ("IPN", "MHb", "NAc"):
    rows = []
    for k, grpname in enumerate(("NIC", "NAWD", "TA", "NLWD", "TAL")):
        if k: rows.append(None)
        nums = sorted({n for (tt_, mol, gg, n) in idx if tt_ == t and gg == grpname})
        for n in nums:
            rows.append((f"{label[grpname]} {n}", idx.get((t, "mRNA", grpname, n), ""), idx.get((t, "miRNA", grpname, n), ""), None))
    secs.append(S(rows, head=(t, ""), pairs="mi"))
B(MM, "nicotine\nIPN, MHb, NAc", "PRJNA480998", bp("PRJNA480998"), "ILLUMINA", secs)

# 9. PRJNA342656 (GSE86828): APP/PS1 hippocampus, nicotine minipump 14 d v saline, 7 and 18 months (labels from SRA)
d = attr("PRJNA342656")
def ap(rx):
    return sorted([(r["title"], r["run"]) for r in d if re.fullmatch(rx, r["title"])], key=lambda x: nkey(x[0]))
B(MM, "AD-model mice\n(APP/PS1 Transgenic)\n+ Nicotine\nHippocampus", "PRJNA342656", bp("PRJNA342656"), "Illumina HiSeq 2000",
  [S(zip2(ap(r"7M\+Nic-\d"), ap(r"18M\+Nic-\d")) + [None] + zip2(ap(r"7M-\d"), ap(r"18M-\d")), head=("Early-stage AD (7 mo)", "Late-stage AD (18 mo)"))])

# 10. PRJNA873087 (GSE211983): PFC, nicotine in drinking water 3 mo; WT and PS1/PS2 cDKO
d = attr("PRJNA873087")
def dk(rx):
    return sorted([(r["title"], r["run"]) for r in d if re.fullmatch(rx, r["title"])], key=lambda x: nkey(x[0]))
B(MM, "Genetic AD model\n(PS1/2 DKO)\n+ Nicotine\nPFC", "PRJNA873087", bp("PRJNA873087"), "Illumina NovaSeq 6000",
  [S(zip2(dk(r"WT-N-\d"), dk(r"DKO-N-\d")) + [None] + zip2(dk(r"WT-B-\d"), dk(r"DKO-B-\d")),
     head=("Wild type (N = nicotine, B = water)", "PS1/PS2 DKO (N = nicotine, B = water)"))])

# 11. GSE181547: NAc arrays (Affymetrix MTA 1.0), C57BL/6J and DBA/2J, chronic and 24-h withdrawal
x = geo[geo.GSE == "GSE181547"]
def ga(rx):
    y = x[x.title.str.contains(rx, regex=True)]
    return sorted([(t.replace(" mouse ", " "), s) for t, s in zip(y.title, y.GSM)], key=lambda z: nkey(z[0]))
secs = []
for phase in ("chronic", "withdrawal"):
    secs.append(S(zip2(ga(f"C57BL/6J {phase} nicotine"), ga(f"DBA/2J {phase} nicotine")) + [None] +
                  zip2(ga(f"C57BL/6J {phase} sa?l?a?ine"), ga(f"DBA/2J {phase} sa?l?a?ine")),
                  head=(f"C57BL/6J – {phase}", f"DBA/2J – {phase}")))
B(MM, "Nicotine\n&\nWithdrawal\nNAc", "GSE181547", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181547",
  "Affymetrix MTA 1.0 (array)", secs)

# 12. eLife 24771 supplementary table (hippocampus): no raw data, per-animal values only
B(MM, "Nicotine\nWithdrawal\nHippocampus", "eLife 24771", "https://elifesciences.org/articles/24771", "جدول ppm ضمیمهٔ مقاله",
  [S([("8 nicotine animals", "Supplementary file 1", "", ""), None, ("7 control animals", "Supplementary file 1", "", "")], pairs=1)])

# 13. PRJNA354278 (GSE89899): FACS-sorted cortical neurons, nicotine minipump 14 d
d = attr("PRJNA354278")
def tt2(rx):
    return sorted([(r["title"], r["run"]) for r in d if re.fullmatch(rx, r["title"])], key=lambda x: nkey(x[0]))
B(MM, "Nicotine\nCortex, sorted neurons", "PRJNA354278", bp("PRJNA354278"), "Illumina HiSeq 2000",
  [S(zip2(tt2(r"SST-Nic-\d"), tt2(r"Thy1-Nic-\d")) + [None] + zip2(tt2(r"SST-\d"), tt2(r"Thy1-\d")), head=("Sst interneurons", "Thy1 pyramidal neurons"))])

# 14. PRJNA564744 (GSE137175): MHb ChAT-TRAP, nicotine 6 wk in drinking water v saccharin
g2r = {r["experiment_title"].split(": ")[2].replace(" Mus musculus RIP-Seq", ""): r["run_accession"]
       for r in csv.DictReader(open(f"{ENA}/PRJNA564744.exp.tsv"), delimiter="\t")}
B(MM, "Nicotine\nMHb (ChAT-TRAP)", "PRJNA564744", bp("PRJNA564744"), "Illumina HiSeq 2500",
  [S(one([(k, g2r[k]) for k in ("Chat-TRAP-MHb-Nicotine", "Chat-TRAP-MHb-Nicotine_2")]) + [None] +
     one([(k, g2r[k]) for k in ("Chat-TRAP-MHb-Sacchain", "Chat-TRAP-MHb-Sacchain_2")]), pairs=1)])

# 15. PRJNA596914 (GSE142400): cerebral microvessels; e-cigarette vapour and cigarette smoke, 8 wk
d = attr("PRJNA596914")
B(MM, "Nicotine vapour\n&\nSmoking\nBrain microvessels", "PRJNA596914", bp("PRJNA596914"), "Illumina HiSeq 2000",
  [S(zip2(tt2(r"Nic_rep\d"), tt2(r"smoke_rep\d")) + [None] + zip2(tt2(r"Nic-free_rep\d"), tt2(r"air_rep\d")) + [None] + zip2(tt2(r"Room-air_rep\d"), []),
     head=("E-cigarette (nicotine v nicotine-free vapour; room air)", "Smoke (smoke v air)"))])

# 16. PRJNA1423509 (GSE319475): MHb cholinergic neurons (FACS), nicotine 14 d then withdrawal
B(MM, "Nicotine\nWithdrawal\nMHb (ChAT neurons)", "PRJNA1423509", bp("PRJNA1423509"), "Illumina NovaSeq 6000",
  [S(one(tt("PRJNA1423509", "nicotine_withdrawal")) + [None] + one(tt("PRJNA1423509", "^control")), pairs=1)])

# 17-18. GSA single-nucleus records: sample lists only on the GSA site (it blocks automatic access)
B(MM, "Nicotine (CPP)\nVTA, snRNA-seq", "CRA016632", "https://ngdc.cncb.ac.cn/gsa/browse/CRA016632", "GSA (CNCB)",
  [S([("3 nicotine v 3 saline", "فهرست نمونه‌ها: دانلود از GSA", "", "")], pairs=1)])
B(MM, "Nicotine (self-administration)\nVTA, snRNA-seq", "PRJCA018156", "https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA018156", "GSA (CNCB)",
  [S([("منتظر پاسخ نویسنده (گروه بدون نیکوتین؟)", "CRA012216", "", "")], pairs=1)])

# 19. PRJNA1180203 (GSE280738): miRNA, dorsal striatum, precipitated withdrawal
B(MM, "Nicotine\nWithdrawal\nStriatum (miRNA)", "PRJNA1180203", bp("PRJNA1180203"), "Illumina HiSeq 4000 (miRNA-Seq)",
  [S(one(tt("PRJNA1180203", "withdrawal")) + [None] + one(tt("PRJNA1180203", "Control")), pairs=1)])

# 20. GSE107962: miRNA arrays, brain, mainstream cigarette smoke 8 wk v sham
x = geo[(geo.GSE == "GSE107962") & geo.title.str.startswith("Brain")]
B(MM, "Smoking\nBrain (miRNA)", "GSE107962", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107962", "miRCURY LNA (array)",
  [S(one([(t, s) for t, s in zip(x.title, x.GSM) if "MCS" in t]) + [None] + one([(t, s) for t, s in zip(x.title, x.GSM) if "Sham" in t]), pairs=1)])

# ---------------- rat
# 21. PRJNA205832 (GSE47474): F344 and HIV-1Tg rats, nicotine 17 d v saline; HIP, PFC, STR
d = attr("PRJNA205832")
def rt(strain, tis, trt):
    out = [(r["title"].replace(f"{strain}_", "").replace(f"{tis}_", ""), r["run"]) for r in d if r["title"].startswith(f"{strain}_{tis}_{trt} ")]
    return sorted(out, key=lambda x: nkey(x[0]))
secs = []
for strain in ("F344", "HIV-1Tg"):
    secs.append(S(zip2(rt(strain, "HIP", "Nicotine"), rt(strain, "PFC", "Nicotine")) + [None] + zip2(rt(strain, "HIP", "Saline"), rt(strain, "PFC", "Saline")),
                  head=(f"{strain} – HIP", f"{strain} – PFC")))
B(RN, "Nicotine\nHIP, PFC\n(+ HIV-1Tg)", "PRJNA205832", bp("PRJNA205832"), "Illumina HiSeq 2000", secs)

# 22. PRJNA662573 (GSE157726): VTA, NAc core, NAc shell; nicotine 4 d v saline (sample sheet of the repository: C3)
m = gsm2run("PRJNA662573")
x = c3[c3.Record == "GSE157726"]
def cs(cell, group):
    y = x[(x.Cell == cell) & (x.Group == group)]
    return sorted([(t, m.get(s, s)) for t, s in zip(y.Title, y.GSM)], key=lambda z: nkey(z[0]))
B(RN, "Nicotine\nVTA, NAc core, NAc shell", "PRJNA662573", bp("PRJNA662573"), "Illumina NovaSeq 6000",
  [S(zip2(cs("1", "case"), cs("2", "case")) + [None] + zip2(cs("1", "control"), cs("2", "control")), head=("VTA", "NAc core")),
   S(zip2(cs("3", "case"), []) + [None] + zip2(cs("3", "control"), []), head=("NAc shell", ""))])

# 23. GSE59927 (DrugMatrix, CodeLink arrays): whole brain, nicotine 75 mg/kg/d gavage 3 and 5 d
x = c3[c3.Record == "GSE59927"]
B(RN, "Nicotine\nWhole brain", "GSE59927", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59927", "CodeLink (array)",
  [S(one([(t.replace("Brain_", "").replace(" mg/kg", ""), s) for t, s in zip(x[x.Group == "case"].Title, x[x.Group == "case"].GSM)]) + [None] +
     one([(t.replace("Brain_", ""), s) for t, s in zip(x[x.Group == "control"].Title, x[x.Group == "control"].GSM)]), pairs=1)])

# 24-26. GSA records with FASTQ (sample sheets downloaded earlier: analysis/rodent/extra_sources/)
def fa(rec, group):
    y = f1[(f1.Record == rec) & (f1.Group == group)].drop_duplicates("Sample")
    return sorted([(s, r) for s, r in zip(y.Sample, y.Run)], key=lambda z: nkey(z[0]))
B(RN, "Nicotine\n(self-administration)\nNAc", "CRA007157", "https://ngdc.cncb.ac.cn/gsa/browse/CRA007157", "BGISEQ-500",
  [S(one(fa("CRA007157", "case")) + [None] + one(fa("CRA007157", "control")), pairs=1)])
B(RN, "Nicotine\nPVN", "PRJCA024389", "https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA024389", "Illumina NovaSeq 6000",
  [S(one(fa("PRJCA024389", "case")) + [None] + one(fa("PRJCA024389", "control")), pairs=1)])
B(RN, "D-galactose\n+ Nicotine\nHippocampus", "PRJCA074229", "https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA074229", "DNBSEQ-T7",
  [S(one(fa("PRJCA074229", "case")) + [None] + one(fa("PRJCA074229", "control")), pairs=1)])

# 27. PRJNA1294624 (GSE303257): 6-OHDA rats, nicotine; caudate-putamen and substantia nigra
d = attr("PRJNA1294624")
def oh(tis, rx):
    out = [(f"{'6-OHDA + NIC' if 'NIC' in r['title'] else ('6-OHDA' if '6-OHDA' in r['title'] else 'Blank control')} {re.search(r'repl(\d+)', r['title']).group(1)}", r["run"])
           for r in d if f"{tis} Region" in r["title"] and re.search(rx, r["title"])]
    return sorted(out, key=lambda x: nkey(x[0]))
B(RN, "6-OHDA\n+ Nicotine\n(Parkinson model)", "PRJNA1294624", bp("PRJNA1294624"), "Illumina NovaSeq 6000",
  [S(zip2(oh("CPU", r"\+ NIC"), oh("SN", r"\+ NIC")) + [None] + zip2(oh("CPU", r"6-OHDA Model"), oh("SN", r"6-OHDA Model")) + [None] +
     zip2(oh("CPU", "Blank"), oh("SN", "Blank")), head=("CPU (caudate-putamen)", "SN (substantia nigra)"))])

# 28. PMID 30504847: rat PFC miRNA after self-administration; counts only in a PDF table
B(RN, "Nicotine\n(self-administration)\nPFC (miRNA)", "PMID 30504847", "https://pubmed.ncbi.nlm.nih.gov/30504847/", "جدول PDF ضمیمهٔ مقاله",
  [S([("12 nicotine v 12 yoked saline", "داده خام منتشر نشده", "", "")], pairs=1)])

# ---------------------------------------------------------------- version 2 (2026-11-18, researcher's decision): hippocampus and
# prefrontal cortex (all its subregions, with the frontal cortex) only; no acute exposure (none of the kept records is acute)
KEEP = ["PRJNA1533848", "PRJDB17923", "PRJNA1175674", "PRJNA873087", "PRJNA342656"]  # v3: mouse only; v4: eLife 24771 and the 3-day arm of PRJDB17923 removed (2026-11-18)
BLOCKS = sorted([b for b in BLOCKS if b["project"] in KEEP], key=lambda b: KEEP.index(b["project"]))
FLAT = [f for f in FLAT if f["Project"] in KEEP]

# ---------------------------------------------------------------- Word output, in the layout of the supervisor's table 1
FONT, CS_FONT = "Times New RomanS", "B Nazanin"
FILLS = ["FFE599", "C5E0B3", "B4C6E7", "FBD5EE"]
GRID = [903, 1005, 1315, 1044, 1601, 1288, 1580, 1159]
PERSIAN = re.compile(r"[؀-ۿ]")

doc = docx.Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Twips(12240), Twips(15840)
for side in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, side, Twips(1440))

def run_fmt(r, bold=False, size=8, cs_size=10, rtl=False):
    rpr = r._r.get_or_add_rPr()
    f = OxmlElement("w:rFonts")
    for k, v in (("w:ascii", FONT), ("w:hAnsi", FONT), ("w:cs", CS_FONT)):
        f.set(qn(k), v)
    rpr.insert(0, f)
    if bold:
        r.bold = True
        rpr.append(OxmlElement("w:bCs"))
    r.font.size = Pt(size)
    szcs = OxmlElement("w:szCs"); szcs.set(qn("w:val"), str(cs_size * 2)); rpr.append(szcs)
    if rtl:  # v6: Persian runs are marked right-to-left, so Word orders and shapes them as Persian
        rpr.append(OxmlElement("w:rtl"))

def para_rtl(p):
    ppr = p._p.get_or_add_pPr()
    b = OxmlElement("w:bidi"); ppr.insert(0, b)

def add_text(cell, text, bold=False, link=None):
    p = cell.paragraphs[0]
    lines = text.split("\n") if text else [""]
    for i, line in enumerate(lines):
        if i:
            p = cell.add_paragraph()
        fa = bool(PERSIAN.search(line))
        if fa:
            para_rtl(p); p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        if link and line:
            rid = doc.part.relate_to(link, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
            h = OxmlElement("w:hyperlink"); h.set(qn("r:id"), rid); h.set(qn("w:history"), "1")
            r = OxmlElement("w:r"); rpr = OxmlElement("w:rPr")
            st = OxmlElement("w:rStyle"); st.set(qn("w:val"), "Hyperlink"); rpr.append(st)
            f = OxmlElement("w:rFonts")
            for k, v in (("w:ascii", FONT), ("w:hAnsi", FONT), ("w:cs", CS_FONT)):
                f.set(qn(k), v)
            rpr.append(f)
            c = OxmlElement("w:color"); c.set(qn("w:val"), "auto"); rpr.append(c)
            sz = OxmlElement("w:sz"); sz.set(qn("w:val"), "16"); rpr.append(sz)
            szc = OxmlElement("w:szCs"); szc.set(qn("w:val"), "20"); rpr.append(szc)
            u = OxmlElement("w:u"); u.set(qn("w:val"), "none"); rpr.append(u)
            r.append(rpr); t = OxmlElement("w:t"); t.text = line; t.set(qn("xml:space"), "preserve"); r.append(t)
            h.append(r); p._p.append(h)
        else:
            run_fmt(p.add_run(line), bold=bold, rtl=fa)

def shade(cell, fill):
    tcpr = cell._tc.get_or_add_tcPr()
    s = OxmlElement("w:shd"); s.set(qn("w:val"), "clear"); s.set(qn("w:color"), "auto"); s.set(qn("w:fill"), fill)
    tcpr.append(s)

def acc_link(a):
    if re.fullmatch(r"[SED]RR\d+", a): return f"https://trace.ncbi.nlm.nih.gov/Traces/sra?run={a}" if a.startswith("SRR") else f"https://www.ebi.ac.uk/ena/browser/view/{a}"
    if re.fullmatch(r"GSM\d+", a): return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}"
    if re.fullmatch(r"CRR\d+", a): return f"https://ngdc.cncb.ac.cn/gsa/browse/{a}"
    return None

# heading paragraphs (English, v7)
for txt, b, size in [("Table 1 (version 7). Nicotine and smoking datasets in mice: hippocampus and prefrontal cortex only (with the frontal cortex), "
                      "no acute or short-term exposure", True, 12),
                     ("Each colour is one project. In each project the treated group comes first and, after one empty row, the control group. "
                      "The sample name is the one the depositors used in the repository; the code next to it is the sequencing run accession "
                      "(SRR/DRR). The codes are links. Under each project its details are given (tissue, animals, nicotine, groups and notes).", False, 10)]:
    p = doc.add_paragraph()
    r = p.add_run(txt); run_fmt(r, bold=b, size=size, cs_size=size)

tbl = doc.add_table(rows=0, cols=8)
tbl.style = doc.styles["Table Grid"]
tblpr = tbl._tbl.tblPr
ind = OxmlElement("w:tblInd"); ind.set(qn("w:w"), "-545"); ind.set(qn("w:type"), "dxa"); tblpr.append(ind)
for i, gc in enumerate(tbl._tbl.tblGrid.findall(qn("w:gridCol"))):
    gc.set(qn("w:w"), str(GRID[i]))

def new_row():
    row = tbl.add_row()
    for i, c in enumerate(row.cells):
        c.width = Twips(GRID[i])
    return row

def cut_right(row, n=2):
    """Drop the last n cells of a row (they stay outside the table, as w:gridAfter in the original)."""
    tr = row._tr
    for tc in tr.findall(qn("w:tc"))[-n:]:
        tr.remove(tc)
    trpr = tr.get_or_add_trPr()
    ga = OxmlElement("w:gridAfter"); ga.set(qn("w:val"), str(n)); trpr.append(ga)

# v5 (2026-11-18): a details row under every project (text approved by the researcher)
DETAILS = {
    "PRJNA1533848": [("Tissue", "HIP and PFC"), ("Animals", "C57BL/6; sex and age not reported"),
                     ("Nicotine", "within a CPP paradigm; dose, route and duration not reported (described as chronic by the depositors)"),
                     ("Groups", "CPP: 5 v 5; withdrawal: 5 v 6"),
                     ("Notes", "no paper; laboratory linked to the Chinese tobacco industry; the authors did not answer our emails. "
                               "The only hippocampus data of wild-type mice")],
    "PRJDB17923": [("Tissue", "mPFC"), ("Animals", "C57BL/6, 8-10 weeks, males and females"),
                   ("Nicotine", "0.5 mg/kg i.p., daily, 18 days"), ("Groups", "6 v 6 (3 males and 3 females per group)"),
                   ("Notes", "tissue taken 65 min after the last injection")],
    "PRJNA1175674": [("Tissue", "frontal cortex"), ("Animals", "adult female C57BL/6J; some pregnant"),
                     ("Nicotine", "1.5 mg/kg s.c., twice a day, 5 days a week, several weeks"),
                     ("Groups", "nicotine 12 v 11; smoking 12 v 12"),
                     ("Notes", "the only project with cigarette smoke. Pregnancy must be taken into account in the analysis")],
    "PRJNA873087": [("Tissue", "PFC"), ("Animals", "11-month-old mice"),
                    ("Nicotine", "in drinking water (100 µg/mL), 3 months"), ("Groups", "WT: 4 v 4; PS1/2 DKO: 3 v 4"),
                    ("Notes", "serious problem: in the WT part all nicotine mice are female and all controls male, so the nicotine effect "
                              "is confounded with sex. Laboratory linked to the tobacco industry")],
    "PRJNA342656": [("Tissue", "HIP"), ("Animals", "APP/PS1 only, 7 and 18 months"),
                    ("Nicotine", "s.c. minipump, 14 days"), ("Groups", "3 v 3 at each age"),
                    ("Notes", "no wild-type group, so it shows only the nicotine effect within AD-model mice. "
                              "Two labels of the 18-month samples were swapped in the supervisor's table and were corrected from SRA")],
}

def details_row(items, fill):
    row = new_row()
    cell = row.cells[1].merge(row.cells[7])
    for p in cell.paragraphs[1:]:
        p._p.getparent().remove(p._p)
    for i, (label, text) in enumerate(items):
        p = cell.paragraphs[0] if i == 0 else cell.add_paragraph()
        p.paragraph_format.space_after = Pt(2); p.paragraph_format.line_spacing = 1.15
        run_fmt(p.add_run(label + ": "), bold=True, size=9)
        # a right-to-left mark after Latin text before Persian punctuation keeps the word order in right-to-left lines
        run_fmt(p.add_run(text), size=9)
    shade(cell, fill)
    return row

species_runs = []  # (species, first row index, last row index)
all_rows = []
for bi, b in enumerate(BLOCKS):
    fill = FILLS[bi % len(FILLS)]
    first = len(tbl.rows)
    for s in b["sections"]:
        short = s["pairs"] == 1
        if s["head"] and any(s["head"]):
            row = new_row()
            if s["pairs"] == "mi":
                add_text(row.cells[4], s["head"][0], bold=True); add_text(row.cells[5], "mRNA", bold=True); add_text(row.cells[6], "miRNA", bold=True)
            else:
                add_text(row.cells[4], s["head"][0], bold=True)
                if s["head"][1]:
                    add_text(row.cells[6], s["head"][1], bold=True)
            all_rows.append((row, fill, 1 if s["pairs"] == "mi" else (2 if short else 0)))
        for r in s["rows"]:
            row = new_row()
            if r is not None:
                if s["pairs"] == "mi":
                    add_text(row.cells[4], r[0]); add_text(row.cells[5], r[1], link=acc_link(r[1])); add_text(row.cells[6], r[2], link=acc_link(r[2]))
                else:
                    add_text(row.cells[4], r[0]); add_text(row.cells[5], r[1], link=acc_link(r[1]))
                    if r[2] or r[3]:
                        add_text(row.cells[6], r[2]); add_text(row.cells[7], r[3], link=acc_link(r[3]))
            all_rows.append((row, fill, 1 if s["pairs"] == "mi" else (2 if short else 0)))
    last = len(tbl.rows) - 1
    # block cells: treatment, project, platform (merged down the block)
    for ci in (1, 2, 3):
        top = tbl.rows[first].cells[ci]
        if last > first:
            top = top.merge(tbl.rows[last].cells[ci])
        for p in top.paragraphs[1:]:
            p._p.getparent().remove(p._p)
    add_text(tbl.rows[first].cells[1], b["treat"])
    add_text(tbl.rows[first].cells[2], b["project"], link=b["link"])
    add_text(tbl.rows[first].cells[3], b["platform"])
    if b["project"] in DETAILS:
        details_row(DETAILS[b["project"]], fill)
        last = len(tbl.rows) - 1
    if species_runs and species_runs[-1][0] == b["species"]:
        species_runs[-1][2] = last
    else:
        species_runs.append([b["species"], first, last])

# shading of all block cells, then narrow rows
for row, fill, short in all_rows:
    for c in row.cells[1:]:
        shade(c, fill)
for sp, a, z in species_runs:
    top = tbl.rows[a].cells[0].merge(tbl.rows[z].cells[0])
    for p in top.paragraphs[1:]:
        p._p.getparent().remove(p._p)
    add_text(tbl.rows[a].cells[0], sp, bold=True)
# rows of one-pair sections end after column 6 (w:gridAfter 2, as in the original); mRNA/miRNA rows after column 7
for row, fill, cut in all_rows:
    if cut:
        cut_right(row, cut)

doc.save(OUT + ".docx")
pd.DataFrame(FLAT).to_csv(OUT + ".tsv", sep="\t", index=False)
print("blocks", len(BLOCKS), "rows", len(tbl.rows), "samples", len(FLAT))
for b in BLOCKS:
    n = sum(1 for f in FLAT if f["Project"] == b["project"])
    print(f"  {b['species'][:5]} {b['project']:<14} {n:>4} sample entries  {b['treat'].replace(chr(10), ' ')}")
