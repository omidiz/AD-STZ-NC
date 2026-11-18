"""Table 2 of the new start: mouse AD-model datasets of the hippocampus and the prefrontal cortex (2026-11-18).

Scope (researcher's decisions of 2026-11-18): mouse only; all AD-model classes; whole-tissue (bulk) comparisons and the miRNA stream;
hippocampus (HIP, DG, CA1-3, dorsal / ventral HIP) and prefrontal cortex with all its subregions (PFC, mPFC, ACC, OFC, frontal cortex);
cells labelled only 'cortex' (region not stated) and 'cortex + hippocampus' are listed apart, flagged, for a later decision.
Source of the list: the rodent inventory, Screen 3 (inventory/ND-AD_Inventory_v1.xlsx), records with decision 'Include'.
Samples: the sample sheets of the repository (C3_samples.tsv, F1_fastq_runs.tsv, extra_sources/); run accessions of GEO samples from ENA.

Run from the repository root:   python New_start/02_AD_models/build_table2.py
Outputs (New_start/02_AD_models/): Table2_AD_Mouse_HIP_PFC.xlsx (guide, projects, samples) and Table2_AD_Mouse_HIP_PFC.docx (summary)."""
import csv, os, re, time, urllib.request
import pandas as pd
import docx
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Twips

OUT = "New_start/02_AD_models/"
ENA_DIR = OUT + "sources_ENA_2026-11-18/"
R = "analysis/rodent/"
INV = "inventory/ND-AD_Inventory_v1.xlsx"
os.makedirs(ENA_DIR, exist_ok=True)

# ---------------------------------------------------------------- cells in scope
cells = pd.read_excel(INV, sheet_name="Screen3_Cells")
cells["k"] = cells.groupby("Record_ID").cumcount() + 1          # cell number used by C3 / F1 (order inside the record)
recs = pd.read_excel(INV, sheet_name="Screen3_Rodent").set_index("Record_ID")

def family(t):
    t = str(t)
    if re.fullmatch(r"HIP|DG|CA\d|HIP-dorsal|HIP-ventral", t): return "HIP"
    if re.fullmatch(r"PFC|mPFC|FCX|ACC|OFC", t): return "PFC"
    if t == "CTX": return "CTX"
    if t in ("CTX+HIP", "HIP+CTX"): return "CTX+HIP"
    return None

cells["Family"] = cells.Tissue_code.map(family)
x = cells[cells.Species.astype(str).str.contains("Mus") & ~cells.Class.astype(str).str.contains("Nic|Smoke")
          & cells.Screen3_decision.astype(str).str.startswith("Include") & cells.Family.notna()
          & cells.Cell_role.isin(["Primary-eligible", "miRNA stream"])].copy()
x["Cell_id"] = x.Record_ID.str.replace(":", "_") + "__c" + x.k.astype(str)
FAM_ORDER = {"HIP": 0, "PFC": 1, "CTX": 2, "CTX+HIP": 3}
CLASS_ORDER = {"Amyloid": 0, "Tau": 1, "Combined": 2, "ICV-STZ": 3, "Abeta-inj": 4, "Tau-seed": 5}
x["o1"] = x.Family.map(FAM_ORDER); x["o2"] = x.Class.map(CLASS_ORDER).fillna(9); x["o3"] = x.Cell_role.map({"Primary-eligible": 0, "miRNA stream": 1})
x = x.sort_values(["o1", "o3", "o2", "Record_ID", "k"]).reset_index(drop=True)

# ---------------------------------------------------------------- status of each cell (later checks of the earlier work)
check = pd.read_csv(R + "C3_check.tsv", sep="\t", dtype=str)
check["k"] = check.Cell.astype(int)
check = check.set_index(["Record", "k"])
remain = pd.read_csv(R + "remaining_primary_cells_2026-11-15.tsv", sep="\t", dtype=str).set_index("Cell_id")
plan = pd.read_csv(R + "C2a_file_plan.tsv", sep="\t", dtype=str).set_index("Record")
NOT_USABLE = re.compile(r"single-cell|5 reads|NanoString|PANEL|SOLiD|small-RNA library|0\.2 %|left out by the researcher", re.I)

def status(r):
    """(usable, note) from the checks of the earlier work."""
    if r.Cell_id in remain.index:
        s = remain.loc[r.Cell_id, "Status_2026_11_15"]
        if NOT_USABLE.search(s):
            return False, s
    key = (r.Record_ID, r.k)
    if key in check.index:
        c = check.loc[key]
        if c.Status == "DROPPED":
            return False, f"dropped at the sample-sheet stage: {c.Note}"
    return True, ""

# ---------------------------------------------------------------- samples
c3 = pd.read_csv(R + "C3_samples.tsv", sep="\t", dtype=str).fillna(""); c3["k"] = c3.Cell.astype(int)
f1 = pd.read_csv(R + "F1_fastq_runs.tsv", sep="\t", dtype=str).fillna("")
ae = pd.read_csv(R + "extra_sources/arrayexpress/AE_samples.tsv", sep="\t", dtype=str).fillna("")
sl = pd.read_csv(R + "extra_sources/sample_lists/sample_lists.tsv", sep="\t", dtype=str).fillna(""); sl["k"] = sl.Cell.astype(int)
enc = pd.read_csv(R + "extra_sources/encode/ENCODE_5xFAD_CAST_8-10mo.tsv", sep="\t", dtype=str).fillna("")
g35 = pd.read_csv(R + "extra_sources/GSE35210/GSE35210_channels.tsv", sep="\t", dtype=str)
f1_gsm = f1[f1.GSM.astype(str).str.startswith("GSM")].groupby("GSM").Run.apply(lambda s: ", ".join(sorted(set(s))))

def samples(r):
    """list of dicts (Group, Sample, Sample_acc, Runs, Source) for a cell."""
    out = []
    y = c3[(c3.Record == r.Record_ID) & (c3.k == r.k)]
    if len(y):
        # C3 holds one row per GEO sample and, for count tables whose columns could not be linked to a GEO sample, one row per
        # data column: the GEO rows are used when they exist, else the data columns
        z = y[y.GSM != ""] if (y.GSM != "").any() else y
        for _, s in z.iterrows():
            name = s.Title if s.GSM else s.Data_column.split("::")[-1]
            out.append(dict(Group=s.Group, Sample=name, Sample_acc=s.GSM, Runs=f1_gsm.get(s.GSM, ""), Source="C3_samples.tsv"))
        return out
    y = f1[f1.Cell_id == r.Cell_id].drop_duplicates(["Sample", "Run"])
    if len(y):
        for (grp, smp), z in y.groupby(["Group", "Sample"], sort=False):
            acc = z.GSM.iloc[0]
            out.append(dict(Group=grp, Sample=smp, Sample_acc=acc, Runs=", ".join(sorted(set(z.Run))), Source="F1_fastq_runs.tsv"))
        return out
    y = ae[ae.Cell_id == r.Cell_id]
    if len(y):
        return [dict(Group=s.Group, Sample=s.Sample, Sample_acc="", Runs=s.File, Source="ArrayExpress SDRF") for _, s in y.iterrows()]
    y = sl[(sl.Record == r.Record_ID) & (sl.k == r.k)]
    if len(y):
        return [dict(Group=s.Group, Sample=s.Sample, Sample_acc="", Runs="", Source=s.Source) for _, s in y.iterrows()]
    y = enc[enc.Cell_id == r.Cell_id]
    if len(y):
        return [dict(Group=s.Group, Sample=s.Sample, Sample_acc=s.Experiment, Runs=s.File, Source="ENCODE") for _, s in y.iterrows()]
    if r.Record_ID == "GSE35210":
        ani = {}
        for _, s in g35.iterrows():
            for lab in (s.Cy5_label, s.Cy3_label):
                ani.setdefault(lab, []).append(s.GSM)
        return [dict(Group="control" if a.startswith("WT") else "case", Sample=a, Sample_acc=", ".join(sorted(set(v))), Runs="", Source="GenePix channel table")
                for a, v in sorted(ani.items())]
    return out

# run accessions of GEO samples (ENA run tables per BioProject, cached)
series = pd.read_csv("search/screen2/geo_series.tsv", sep="\t", dtype=str).set_index("GSE")

def ena_runs(bioproject):
    path = ENA_DIR + bioproject + ".tsv"
    if not os.path.exists(path):
        url = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bioproject}&result=read_run"
               "&fields=run_accession,sample_alias,experiment_alias,instrument_model,library_strategy&format=tsv")
        for t in range(4):
            try:
                data = urllib.request.urlopen(url, timeout=90).read().decode(); break
            except Exception:
                data = ""; time.sleep(3 * (t + 1))
        open(path, "w").write(data)
        time.sleep(0.3)
    m = {}
    for row in csv.DictReader(open(path), delimiter="\t"):
        for key in (row.get("sample_alias", ""), row.get("experiment_alias", "")):
            g = re.match(r"GSM\d+", key or "")       # aliases may carry a suffix (e.g. GSM7503668_r1)
            if g:
                m.setdefault(g.group(0), set()).add(row["run_accession"])
    return {k: ", ".join(sorted(v)) for k, v in m.items()}

gsm_series = pd.read_csv("search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str, usecols=["GSE", "GSM"]).drop_duplicates("GSM").set_index("GSM").GSE

def runs_for(gsm):
    """Run accessions of a GEO sample through the BioProject of the series that holds it (controls may sit in another series)."""
    gse = gsm_series.get(gsm)
    bp = series.loc[gse, "bioproject"] if gse in series.index else None
    return ena_runs(bp).get(gsm, "") if isinstance(bp, str) and bp.startswith("PRJ") else ""

proj_rows, samp_rows = [], []
for i, r in x.iterrows():
    usable, note = status(r)
    ss = samples(r)
    gse = r.Record_ID if r.Record_ID.startswith("GSE") else None
    bp = series.loc[gse, "bioproject"] if gse and gse in series.index else ""
    if gse and isinstance(bp, str) and bp.startswith("PRJ") and any(s["Sample_acc"].startswith("GSM") and not s["Runs"] for s in ss):
        if str(plan.loc[gse, "Assay"] if gse in plan.index else "").lower().find("array") < 0:
            for s in ss:
                if not s["Runs"] and s["Sample_acc"].startswith("GSM"):
                    s["Runs"] = runs_for(s["Sample_acc"])
    rec = recs.loc[r.Record_ID] if r.Record_ID in recs.index else None
    pl = plan.loc[r.Record_ID] if r.Record_ID in plan.index else None
    n_ctrl = sum(s["Group"] == "control" for s in ss); n_case = sum(s["Group"] == "case" for s in ss)
    proj_rows.append({
        "No": len(proj_rows) + 1, "Family": r.Family, "Cell_id": r.Cell_id, "Record": r.Record_ID, "BioProject": bp if isinstance(bp, str) else "",
        "Tissue_code": r.Tissue_code, "Tissue": r.Tissue, "Data": "miRNA" if r.Cell_role == "miRNA stream" else "mRNA (bulk)",
        "Class": r.Class, "Model": r["Model / regimen"], "Control": r.Control,
        "n_control": int(r.n_control) if pd.notna(r.n_control) else "", "n_case": int(r.n_case) if pd.notna(r.n_case) else "",
        "Details": r.Details if pd.notna(r.Details) else "", "Flags": r.Flags if pd.notna(r.Flags) else "",
        "Files": (rec["Files"] if rec is not None and pd.notna(rec["Files"]) else ""),
        "Plan": (pl["Plan"] if pl is not None and pd.notna(pl["Plan"]) else ""),
        "Platform": (pl["Assay"] if pl is not None and pd.notna(pl["Assay"]) else ""),
        "Paper": (rec["Paper"] if rec is not None and pd.notna(rec["Paper"]) else ""),
        "Usable": "yes" if usable else "no", "Status_note": note,
        "Samples_listed": f"{n_ctrl}v{n_case}" if ss else "", "Sample_source": ss[0]["Source"] if ss else "not built yet"})
    for s in ss:
        samp_rows.append(dict(Cell_id=r.Cell_id, Record=r.Record_ID, Family=r.Family, Tissue_code=r.Tissue_code, Class=r.Class,
                              Model=r["Model / regimen"], Group=s["Group"], Sample=s["Sample"], Sample_accession=s["Sample_acc"],
                              Runs_or_files=s["Runs"], Source=s["Source"]))

P = pd.DataFrame(proj_rows); S = pd.DataFrame(samp_rows)
S["o"] = S.Group.map({"case": 0, "control": 1}).fillna(2)
S = S.sort_values(["Cell_id", "o"], kind="stable").drop(columns="o")
S["Cell_id"] = pd.Categorical(S.Cell_id, categories=list(P.Cell_id), ordered=True)
S = S.sort_values("Cell_id", kind="stable"); S["Cell_id"] = S.Cell_id.astype(str)

# ---------------------------------------------------------------- Excel
guide = pd.DataFrame({"راهنما": [
    "جدول ۲: داده‌های مدل آلزایمر در موش، فقط هیپوکامپ و قشر پیش‌پیشانی (۱۸ نوامبر ۲۰۲۶).",
    "برگهٔ Projects: یک ردیف برای هر مقایسه (مدل در برابر کنترل در یک بافت). برگهٔ Samples: نام و کد هر نمونه.",
    "Family: HIP = هیپوکامپ و زیربخش‌ها؛ PFC = قشر پیش‌پیشانی و زیربخش‌ها (PFC، mPFC، ACC، قشر پیشانی FCX)؛ "
    "CTX = قشر با ناحیهٔ نامشخص (جدا علامت خورده، برای تصمیم بعدی)؛ CTX+HIP = قشر و هیپوکامپ با هم.",
    "Data: mRNA (bulk) = بافت کامل؛ miRNA = داده‌های miRNA.",
    "Class: Amyloid = آمیلوئید، Tau = تاو، Combined = آمیلوئید و تاو با هم، ICV-STZ = تزریق استرپتوزوتوسین در بطن مغز، "
    "Abeta-inj = تزریق بتا-آمیلوئید، Tau-seed = تزریق تاو.",
    "Group: case = مدل آلزایمر، control = کنترل. Usable = no یعنی در بررسی‌های قبلی معلوم شد داده قابل استفاده نیست (دلیل در Status_note).",
    "Sample_accession: کد نمونه (GSM در GEO). Runs_or_files: کد اجرای توالی‌یابی (SRR/ERR/DRR/CRR) یا نام فایل آرایه.",
    "Flags: برچسب‌های غربال ۳ (معنی در برگهٔ Codes فایل inventory/ND-AD_Rodent_Arm.xlsx).",
]})
with pd.ExcelWriter(OUT + "Table2_AD_Mouse_HIP_PFC.xlsx") as w:
    guide.to_excel(w, sheet_name="Guide", index=False)
    P.to_excel(w, sheet_name="Projects", index=False)
    S.to_excel(w, sheet_name="Samples", index=False)

# ---------------------------------------------------------------- Word summary
FONT, CS_FONT = "Times New RomanS", "B Nazanin"
FILLS = {"Amyloid": "FFE599", "Tau": "C5E0B3", "Combined": "B4C6E7", "ICV-STZ": "FBD5EE", "Abeta-inj": "FBD5EE", "Tau-seed": "FBD5EE"}
PERSIAN = re.compile(r"[\u0600-\u06FF]")
CLASS_FA = {"Amyloid": "آمیلوئید", "Tau": "تاو", "Combined": "ترکیبی", "ICV-STZ": "ICV-STZ", "Abeta-inj": "تزریق Aβ", "Tau-seed": "تزریق تاو"}
PLAN_FA = {"GEO counts": "جدول شمارش", "FASTQ": "FASTQ", "GEO CEL": "آرایه، فایل CEL", "series matrix": "آرایه، ماتریس GEO",
           "other repo": "پایگاه دیگر", "manual": "جدول", "GEO sc-matrix": "تک‌سلولی"}

doc = docx.Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Twips(15840), Twips(12240)
for side in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, side, Twips(720))

def run_fmt(r, bold=False, size=8, cs_size=10, rtl=False):
    rpr = r._r.get_or_add_rPr()
    f = OxmlElement("w:rFonts")
    for k, v in (("w:ascii", FONT), ("w:hAnsi", FONT), ("w:cs", CS_FONT)):
        f.set(qn(k), v)
    rpr.insert(0, f)
    if bold:
        r.bold = True; rpr.append(OxmlElement("w:bCs"))
    r.font.size = Pt(size)
    s = OxmlElement("w:szCs"); s.set(qn("w:val"), str(cs_size * 2)); rpr.append(s)
    if rtl:
        rpr.append(OxmlElement("w:rtl"))

def fix_bidi(t):
    t = re.sub(r"([A-Za-z0-9/.)])([،؛])", "\\1\u200f\\2", t)
    return re.sub(r"([A-Za-z0-9)])(:)", "\\1\\2\u200f", t)

def para(text, bold=False, size=10, right=True, cell=None, first=True, space=2):
    p = (cell.paragraphs[0] if first else cell.add_paragraph()) if cell is not None else doc.add_paragraph()
    fa = bool(PERSIAN.search(text))
    if fa:
        ppr = p._p.get_or_add_pPr(); ppr.insert(0, OxmlElement("w:bidi"))
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT if right else WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(space)
    run_fmt(p.add_run(fix_bidi(text) if fa else text), bold=bold, size=size if not fa else max(size, 8), cs_size=size + 2, rtl=fa)
    return p

def shade(cell, fill):
    tcpr = cell._tc.get_or_add_tcPr()
    s = OxmlElement("w:shd"); s.set(qn("w:val"), "clear"); s.set(qn("w:color"), "auto"); s.set(qn("w:fill"), fill); tcpr.append(s)

def link(cell, text, url):
    p = cell.paragraphs[0]
    rid = doc.part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
    h = OxmlElement("w:hyperlink"); h.set(qn("r:id"), rid)
    r = OxmlElement("w:r"); rpr = OxmlElement("w:rPr")
    st = OxmlElement("w:rStyle"); st.set(qn("w:val"), "Hyperlink"); rpr.append(st)
    f = OxmlElement("w:rFonts")
    for k, v in (("w:ascii", FONT), ("w:hAnsi", FONT), ("w:cs", CS_FONT)):
        f.set(qn(k), v)
    rpr.append(f)
    c = OxmlElement("w:color"); c.set(qn("w:val"), "auto"); rpr.append(c)
    sz = OxmlElement("w:sz"); sz.set(qn("w:val"), "16"); rpr.append(sz)
    u = OxmlElement("w:u"); u.set(qn("w:val"), "none"); rpr.append(u)
    r.append(rpr); t = OxmlElement("w:t"); t.text = text; r.append(t); h.append(r); p._p.append(h)

def rec_url(rec):
    if rec.startswith("GSE"): return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={rec}"
    if rec.startswith("E-MTAB"): return f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{rec}"
    if rec.startswith("PRJ"): return f"https://www.ncbi.nlm.nih.gov/bioproject/{rec}" if rec.startswith(("PRJNA", "PRJDB", "PRJEB")) else f"https://ngdc.cncb.ac.cn/bioproject/browse/{rec}"
    if rec.startswith("CNP"): return f"https://db.cngb.org/search/project/{rec}/"
    return None

n_all = len(P); n_use = (P.Usable == "yes").sum()
para("جدول ۲. داده‌های مدل آلزایمر در موش: هیپوکامپ و قشر پیش‌پیشانی", bold=True, size=12)
para("هر ردیف یک «مقایسه» است: مدل آلزایمر در برابر کنترل، در یک بافت از یک پروژه. رنگ ردیف کلاس مدل را نشان می‌دهد "
     "(زرد = آمیلوئید، سبز = تاو، آبی = ترکیبی، صورتی = مدل‌های تزریقی). نام و کد تک‌تک نمونه‌ها در فایل اکسل همراه "
     "(Table2_AD_Mouse_HIP_PFC.xlsx، برگهٔ Samples) آمده است. ستون «تعداد» به‌صورت کنترل در برابر مدل است.", size=10)
summ = P.groupby(["Family", "Data"]).size()
para("خلاصه: " + "؛ ".join(f"{ {'HIP': 'هیپوکامپ', 'PFC': 'قشر پیش‌پیشانی', 'CTX': 'قشر نامشخص', 'CTX+HIP': 'قشر و هیپوکامپ با هم'}[f] }، { 'بافت کامل' if d.startswith('mRNA') else 'miRNA' }: {n} مقایسه"
                             for (f, d), n in summ.items()) + f". در مجموع {n_all} مقایسه؛ {n_all - n_use} مقایسه در بررسی‌های قبلی غیرقابل‌استفاده شناخته شده‌اند (ستون نکته).", size=10)

HEAD = ["#", "پروژه", "بافت", "کلاس", "مدل", "کنترل", "تعداد", "جزئیات", "نوع داده", "نکته"]
WID = [500, 1350, 800, 950, 1800, 1400, 800, 2900, 1100, 2800]
STATUS_FA = [(r"GSA / CNGB", "پایگاه چینی CNGB؛ در کار قبلی با تصمیم تو (۱۵ نوامبر) کنار گذاشته شد"),
             (r"NanoString", "پنل NanoString، نه کل ژنوم"),
             (r"5 reads", "فایل‌های mRNA در SRA فقط ۵ خوانش دارند (فقط circRNA و miRNA منتشر شده)"),
             (r"small-RNA library", "در واقع کتابخانهٔ RNA کوچک است (فقط ۰٫۲٪ خوانش‌ها نگاشت شدند)"),
             (r"SOLiD", "فقط خوانش‌های SOLiD دارد که salmon نمی‌خواند"),
             (r"single-cell", "در واقع تک‌سلولی 10x است، نه بافت کامل")]
FLAG_FA = {"ABS": "متن کامل مقاله در دسترس نبود؛ فقط چکیده و اطلاعات پایگاه", "AGE": "چند سن با هم (سن در مدل آماری می‌آید)",
           "BATCH": "احتمال قاطی شدن گروه با دستهٔ آزمایش", "BEHAV": "حیوان‌ها پیش از بافت‌برداری آزمون رفتاری داده‌اند",
           "BGMIS": "زمینهٔ ژنتیکی مدل و کنترل یکی نیست", "FPKM": "جدول پایگاه FPKM یا TPM است؛ باید از دادهٔ خام دوباره پردازش شود",
           "INDUSTRY": "انجام یا تأمین مالی توسط شرکت دارویی یا زیستی", "LABEL": "برچسب نمونه‌ها در پایگاه ناقص یا ناسازگار است",
           "NONLIT": "کنترل‌ها هم‌بستر (littermate) مدل نیستند", "NOPAPER": "مقاله‌ای برای داده پیدا نشد",
           "OVERLAP": "ممکن است حیوان‌ها با رکورد دیگری مشترک باشند", "PANEL": "پنل هدفمند، نه کل ژنوم",
           "PROC": "فقط دادهٔ پردازش‌شده (بدون شمارش یا دادهٔ خام)", "RECODE": "بافت در غربال ۳ از روی مقاله دقیق‌تر شد",
           "REGION": "ناحیهٔ دقیق مغز گفته نشده", "SEX": "هر دو جنس (جنس در مدل آماری می‌آید)", "SMALLN": "کمتر از ۳ حیوان در یک گروه"}

def status_fa(s):
    for rx, fa in STATUS_FA:
        if re.search(rx, s):
            return fa
    return s
FAM_FA = {"HIP": "هیپوکامپ (HIP و زیربخش‌ها)", "PFC": "قشر پیش‌پیشانی (PFC، mPFC، ACC و قشر پیشانی)",
          "CTX": "قشر با ناحیهٔ نامشخص (جدا علامت خورده؛ برای تصمیم بعدی)", "CTX+HIP": "قشر و هیپوکامپ با هم (جدا علامت خورده؛ برای تصمیم بعدی)"}
for fam_code in ["HIP", "PFC", "CTX", "CTX+HIP"]:
    for data in ["mRNA (bulk)", "miRNA"]:
        part = P[(P.Family == fam_code) & (P.Data == data)]
        if not len(part):
            continue
        para(f"{FAM_FA[fam_code]} — {'بافت کامل (mRNA)' if data.startswith('mRNA') else 'miRNA'}: {len(part)} مقایسه", bold=True, size=11, space=4)
        t = doc.add_table(rows=1, cols=len(HEAD)); t.style = doc.styles["Table Grid"]
        t._tbl.tblPr.append(OxmlElement("w:bidiVisual"))   # right-to-left table: the first column is on the right
        for j, gc in enumerate(t._tbl.tblGrid.findall(qn("w:gridCol"))):
            gc.set(qn("w:w"), str(WID[j]))
        hdr = t.rows[0]
        trpr = hdr._tr.get_or_add_trPr(); th = OxmlElement("w:tblHeader"); trpr.append(th)   # header repeats on every page
        for j, h in enumerate(HEAD):
            hdr.cells[j].width = Twips(WID[j]); para(h, bold=True, size=8, right=False, cell=hdr.cells[j]); shade(hdr.cells[j], "D9D9D9")
        for _, p_ in part.iterrows():
            row = t.add_row()
            for j in range(len(HEAD)):
                row.cells[j].width = Twips(WID[j])
            vals = [str(p_.No), None, p_.Tissue_code, CLASS_FA.get(p_.Class, p_.Class), str(p_.Model), str(p_.Control),
                    f"{p_.n_control} v {p_.n_case}", str(p_.Details), PLAN_FA.get(p_.Plan, p_.Plan or str(p_.Files)[:40]), ""]
            note = []
            if p_.Usable == "no":
                note.append("غیرقابل‌استفاده: " + status_fa(p_.Status_note))
            if p_.Flags:
                note.append("برچسب: " + p_.Flags)
            if p_.Sample_source == "not built yet":
                note.append("فهرست نمونه هنوز ساخته نشده")
            vals[9] = " | ".join(note)
            for j, v in enumerate(vals):
                if j == 1:
                    u = rec_url(p_.Record)
                    if u: link(row.cells[1], p_.Record, u)
                    else: para(p_.Record, size=8, cell=row.cells[1])
                else:
                    para(v, size=8, cell=row.cells[j], right=True)
                shade(row.cells[j], "F2F2F2" if p_.Usable == "no" else FILLS.get(p_.Class, "FFFFFF"))
        doc.add_paragraph()

used = sorted({f.strip() for s in P.Flags for f in str(s).split(",") if f.strip()})
para("معنی برچسب‌ها (ستون نکته)", bold=True, size=11, space=4)
lt = doc.add_table(rows=0, cols=2); lt.style = doc.styles["Table Grid"]; lt._tbl.tblPr.append(OxmlElement("w:bidiVisual"))
for j, gc in enumerate(lt._tbl.tblGrid.findall(qn("w:gridCol"))):
    gc.set(qn("w:w"), str([1300, 8000][j]))
for f in used:
    row = lt.add_row(); row.cells[0].width = Twips(1300); row.cells[1].width = Twips(8000)
    para(f, bold=True, size=8, cell=row.cells[0]); para(FLAG_FA.get(f, f), size=8, cell=row.cells[1])
doc.save(OUT + "Table2_AD_Mouse_HIP_PFC.docx")
P["Status_note_fa"] = P.Status_note.map(lambda s: status_fa(s) if s else "")
fl = pd.DataFrame({"Flag": used, "Meaning": [FLAG_FA.get(f, f) for f in used]})
with pd.ExcelWriter(OUT + "Table2_AD_Mouse_HIP_PFC.xlsx") as w:
    guide.to_excel(w, sheet_name="Guide", index=False)
    P.to_excel(w, sheet_name="Projects", index=False)
    S.to_excel(w, sheet_name="Samples", index=False)
    fl.to_excel(w, sheet_name="Flags", index=False)

print("cells", len(P), "usable", n_use, "records", P.Record.nunique(), "samples listed", len(S))
print(P.groupby(["Family", "Data"]).size().to_string())
print("cells without a sample list:", (P.Sample_source == "not built yet").sum(), list(P[P.Sample_source == "not built yet"].Cell_id))
miss = S[S.Runs_or_files.astype(str).eq("") & S.Sample_accession.astype(str).str.startswith("GSM")]
print("GSM samples without a run accession:", len(miss), "in", miss.Record.nunique(), "records")
diff = P[(P.Samples_listed != "") & (P.Samples_listed != P.n_control.astype(str) + "v" + P.n_case.astype(str))]
print("cells whose listed samples differ from the inventory n:", len(diff))
print(diff[["Cell_id", "n_control", "n_case", "Samples_listed", "Sample_source", "Usable"]].to_string())
