"""Simple, tidy workbook of the rodent arm -> inventory/ND-AD_Rodent_Arm.xlsx (built from ND-AD_Inventory_v1.xlsx and the decision files).
Sheets: Guide (Persian), Summary, Records, Cells, Feasibility, Contacts, Decisions, Codes. Counts in Summary and Feasibility are formulas
over Records / Cells; the search-flow numbers come from the inventory's Screen1_Summary / Screen2 sheets (source noted in the sheet)."""
import importlib.util, os, re, sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table, TableStyleInfo

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
INV = HERE + "ND-AD_Inventory_v1.xlsx"
OUT = HERE + "ND-AD_Rodent_Arm.xlsx"
DATE = "2026-10-29"

# ---------------- data ----------------
xl = pd.ExcelFile(INV)
R3 = pd.read_excel(xl, "Screen3_Rodent", dtype=str).fillna("")
C3 = pd.read_excel(xl, "Screen3_Cells", dtype=str).fillna("")
S2 = pd.read_excel(xl, "Screen2_Rodent", dtype=str).fillna("")
DL = pd.read_excel(xl, "Decision_Log", dtype=str).fillna("")
XC = pd.read_excel(xl, "Exclusion_Codes", dtype=str).fillna("")
S1 = pd.read_excel(xl, "Screen1_Summary", dtype=str, header=None).fillna("")
CT = pd.read_csv(HERE + "../contacts/contact_log.tsv", sep="\t", dtype=str).fillna("")
spec = importlib.util.spec_from_file_location("b3", HERE + "../search/screen3/build_screen3.py")
b3 = importlib.util.module_from_spec(spec); sys.path.insert(0, HERE + "../search/screen2"); spec.loader.exec_module(b3)
_, _, FLAGS = b3.load()

DEC = {"Include → data stage (after OSF)": "Include", "Pending (author reply)": "Pending", "Excluded": "Excluded",
       "Linked record (X10)": "Linked (duplicate)", "Unclear → second reviewer": "Unclear"}
ROLE = {"Primary-eligible": "Primary", "Secondary": "Secondary", "miRNA stream": "miRNA", "Exploratory (acute / R-3)": "Exploratory", "": ""}
SP = lambda s: "Rat" if "Rattus" in s else ("Mouse" if "Mus" in s else s)

def link(rid):
    a = rid.split(":")[0] if rid.startswith("GSE") else rid
    if a.startswith("GSE"): return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}"
    if a.startswith(("PRJNA", "PRJEB", "PRJDB")): return f"https://www.ncbi.nlm.nih.gov/bioproject/{a}"
    if a.startswith("PRJCA"): return f"https://ngdc.cncb.ac.cn/bioproject/browse/{a}"
    if a.startswith("CRA"): return f"https://ngdc.cncb.ac.cn/gsa/browse/{a}"
    if a.startswith("CNP"): return f"https://db.cngb.org/search/project/{a}"
    if a.startswith("E-"): return f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{a}"
    if rid.startswith("PMID:"): return f"https://pubmed.ncbi.nlm.nih.gov/{rid[5:]}/"
    return ""

arm = lambda cls: "Nicotine" if re.match(r"(Nic|Smoke)", cls) else "AD model"
cells = C3.copy()
cells["Arm"] = cells.Class.map(arm)
cells["Decision"] = cells.Screen3_decision.map(DEC)
cells = cells[cells.Decision.isin(["Include", "Pending"])]
cells["Role"] = cells.Cell_role.map(ROLE)
cells["Sp"] = cells.Species.map(SP)
cells = cells.sort_values(["Arm", "Sp", "Tissue_code", "Class", "Record_ID"], key=lambda s: s.map({"Nicotine": "0", "AD model": "1"}).fillna(s) if s.name == "Arm" else s)

recs = []
for _, r in R3.iterrows():
    c = C3[C3.Record_ID == r.Record_ID]
    a = "Nicotine / smoke" if r.Group == "s3_g1" else "AD model"
    cls = "; ".join(dict.fromkeys(x for x in c.Class if x)) or ""
    tis = "; ".join(dict.fromkeys(x for x in c.Tissue if x)) or ""
    recs.append({"Record": r.Record_ID, "Arm": a, "Species": SP(r.Species), "Decision": DEC.get(r.Screen3_decision, r.Screen3_decision),
                 "Exclusion code": r.Screen3_code, "Role": ROLE.get(r["Role (Screen 3)"], r["Role (Screen 3)"]), "Class": cls, "Tissue": tis,
                 "ND tier": r.ND_tier, "Cells": len(c), "Tobacco link": "Yes" if r.Tobacco_industry.startswith("Y") else "No",
                 "Paper": r.Paper, "Flags": r.Flags, "Note": r.Screen3_note})
REC = pd.DataFrame(recs)
order = {"Include": 0, "Pending": 1, "Excluded": 2, "Linked (duplicate)": 3}
REC = REC.sort_values(["Arm", "Decision", "Class", "Record"], key=lambda s: s.map(order) if s.name == "Decision" else
                      (s.map({"Nicotine / smoke": 0, "AD model": 1}) if s.name == "Arm" else s)).reset_index(drop=True)

# ---------------- styles ----------------
F = "Arial"
HFILL = PatternFill("solid", fgColor="1F4E6B"); HFONT = Font(name=F, size=10, bold=True, color="FFFFFF")
BODY = Font(name=F, size=10); BOLD = Font(name=F, size=10, bold=True); TITLE = Font(name=F, size=14, bold=True, color="1F4E6B")
SUB = Font(name=F, size=11, bold=True, color="1F4E6B"); NOTE = Font(name=F, size=9, italic=True, color="5F6B76")
LINK = Font(name=F, size=10, color="0563C1", underline="single")
DFILL = {"Include": "E2F0D9", "Pending": "FFF2CC", "Excluded": "EDEDED", "Linked (duplicate)": "DDEBF7", "Unclear": "FCE4D6"}
THIN = Border(bottom=Side(style="thin", color="D9D9D9"))
TOP = Alignment(vertical="top", wrap_text=True); TOPN = Alignment(vertical="top")

wb = Workbook()

def table(ws, df, widths, name, wrap=(), start_row=1):
    ws.append(list(df.columns))
    for c in ws[start_row]: c.font = HFONT; c.fill = HFILL; c.alignment = Alignment(vertical="center", wrap_text=True)
    for row in df.itertuples(index=False):
        ws.append([None if (isinstance(v, float) and pd.isna(v)) else v for v in row])
    for r in ws.iter_rows(min_row=start_row + 1, max_row=ws.max_row):
        for c in r:
            c.font = BODY; c.alignment = TOP if df.columns[c.column - 1] in wrap else TOPN
    for i, w in enumerate(widths, 1): ws.column_dimensions[get_column_letter(i)].width = w
    ws.freeze_panes = ws.cell(start_row + 1, 2)
    ref = f"A{start_row}:{get_column_letter(len(df.columns))}{ws.max_row}"
    t = Table(displayName=name, ref=ref); t.tableStyleInfo = TableStyleInfo(name="TableStyleLight1", showRowStripes=True)
    ws.add_table(t)
    ws.row_dimensions[start_row].height = 30

# ---------------- Guide (Persian) ----------------
g = wb.active; g.title = "Guide"; g.sheet_view.rightToLeft = True
g["A1"] = "بازوی جونده — خلاصهٔ غربال (ND × AD)"; g["A1"].font = TITLE
g["A2"] = f"به‌روز تا {DATE} — ساخته‌شده از فایل اصلی ND-AD_Inventory_v1.xlsx (پروتکل نسخهٔ ۱٫۶). هیچ دادهٔ بیان ژنی هنوز باز نشده است."; g["A2"].font = NOTE
rows = [("برگه", "چه چیزی دارد"),
        ("Summary", "خلاصهٔ اعداد: جست‌وجو، غربال‌ها، و نتیجهٔ غربال سوم به تفکیک بازو (نیکوتین / مدل آلزایمر)."),
        ("Records", "یک ردیف برای هر مطالعه (۵۷۰ رکورد غربال سوم): تصمیم، نقش، کلاس، بافت، مقاله، یادداشت. روی شمارهٔ رکورد کلیک کنید تا صفحهٔ مخزن باز شود."),
        ("Cells", "یک ردیف برای هر «سلول تحلیل» (گونه × بافت × کلاس) از مطالعه‌های پذیرفته‌شده و منتظر، با تعداد حیوان در هر گروه."),
        ("Feasibility", "بافت‌هایی که مطالعهٔ اصلی نیکوتین دارند و تعداد مطالعه‌های اصلی آلزایمر در همان بافت (با فرمول از برگهٔ Cells)."),
        ("Contacts", "ایمیل به نویسنده‌ها: وضعیت هر تماس و موعد پیگیری."),
        ("Decisions", "قواعد و تصمیم‌های ثبت‌شده (D-19 تا D-29 و مراحل)."),
        ("Codes", "معنی کدهای حذف (X1 تا X14) و برچسب‌ها (Flags)."),
        ("", ""),
        ("رنگ ستون تصمیم", "سبز = پذیرفته (Include) · زرد = منتظر پاسخ نویسنده (Pending) · خاکستری = حذف (Excluded) · آبی = تکراری (Linked)"),
        ("نقش (Role)", "Primary = تحلیل اصلی · Secondary = ثانویه (سلول جداشده، تک‌سلولی، زمینهٔ ژنتیکی غیرعادی، تحلیل حساسیت) · miRNA = جریان miRNA · Exploratory = اکتشافی"),
        ("سطح نیکوتین (ND tier)", "R-1 = وابستگی اندازه‌گیری‌شده · R-2 = مصرف مزمن روزانه (مرزی: ۳ تا ۶ روز یا ۵ روز در هفته) · R-3 = فقط CPP یا کمتر از روزانه"),
        ("فیلتر", "در هر برگه با دکمهٔ فیلتر بالای ستون‌ها می‌توانید مثلاً فقط «Include» یا فقط «Hippocampus» را ببینید.")]
for i, (a, b) in enumerate(rows, 4):
    g.cell(i, 1, a).font = BOLD if i == 4 or a else BODY; g.cell(i, 2, b).font = BOLD if i == 4 else BODY
    g.cell(i, 2).alignment = Alignment(wrap_text=True, vertical="top"); g.cell(i, 1).alignment = Alignment(vertical="top")
    if i == 4:
        for c in (g.cell(i, 1), g.cell(i, 2)): c.fill = HFILL; c.font = HFONT
g.column_dimensions["A"].width = 24; g.column_dimensions["B"].width = 110

# ---------------- Records ----------------
ws = wb.create_sheet("Records")
table(ws, REC, [16, 15, 8, 16, 10, 12, 30, 34, 22, 7, 9, 38, 22, 80], "Records", wrap=("Class", "Tissue", "Paper", "Note", "ND tier", "Flags"))
for r in range(2, ws.max_row + 1):
    c = ws.cell(r, 1); u = link(c.value or "")
    if u: c.hyperlink = u; c.font = LINK
    d = ws.cell(r, 4); d.fill = PatternFill("solid", fgColor=DFILL.get(d.value, "FFFFFF"))
nrec = ws.max_row

# ---------------- Cells ----------------
CEL = pd.DataFrame({"Record": cells.Record_ID, "Arm": cells.Arm, "Species": cells.Sp, "Decision": cells.Decision, "Role": cells.Role,
                    "Tissue code": cells.Tissue_code, "Tissue": cells.Tissue, "Class": cells.Class, "Model / regimen": cells["Model / regimen"],
                    "Control": cells.Control, "n control": pd.to_numeric(cells.n_control, errors="coerce"), "n case": pd.to_numeric(cells.n_case, errors="coerce"),
                    "ND tier": cells.ND_tier, "Study": cells.Study, "Details": cells.Details})
cs = wb.create_sheet("Cells")
table(cs, CEL, [16, 10, 8, 10, 11, 14, 26, 13, 40, 22, 9, 8, 18, 16, 60], "Cells", wrap=("Model / regimen", "Details", "Tissue", "Control"))
# helper column P: 1 for the first primary, included cell of a study in a species x tissue x arm (used by Feasibility)
cs.cell(1, 16, "Counts in feasibility").font = HFONT; cs.cell(1, 16).fill = HFILL; cs.cell(1, 16).alignment = Alignment(wrap_text=True)
for r in range(2, cs.max_row + 1):
    cs.cell(r, 16, f'=IF(AND(D{r}="Include",E{r}="Primary"),IF(COUNTIFS($C$2:C{r},C{r},$F$2:F{r},F{r},$B$2:B{r},B{r},$N$2:N{r},N{r},'
                   f'$D$2:D{r},"Include",$E$2:E{r},"Primary")=1,1,0),0)').font = BODY
    d = cs.cell(r, 4); d.fill = PatternFill("solid", fgColor=DFILL.get(d.value, "FFFFFF"))
cs.column_dimensions["P"].width = 12
ncel = cs.max_row

# ---------------- Feasibility ----------------
fe = wb.create_sheet("Feasibility")
fe["A1"] = "Tissues with a primary nicotine study (included records)"; fe["A1"].font = TITLE
fe["A2"] = ("Studies counted once per species × tissue (Cells, column P). AD studies = primary, included AD-model studies in the same tissue. "
            "k rule (protocol 9.2): k=1 single-study signature; k=2 cautious; k≥3 with heterogeneity and leave-one-out."); fe["A2"].font = NOTE
hdr = ["Species", "Tissue code", "Tissue", "Nicotine studies", "AD-model studies", "Nicotine side (k rule)", "Overlap?"]
for j, h in enumerate(hdr, 1):
    c = fe.cell(4, j, h); c.font = HFONT; c.fill = HFILL; c.alignment = Alignment(wrap_text=True, vertical="center")
prim = cells[(cells.Decision == "Include") & (cells.Role == "Primary") & (cells.Arm == "Nicotine")]
keys = prim[["Sp", "Tissue_code", "Tissue"]].drop_duplicates().sort_values(["Sp", "Tissue_code"]).values.tolist()
for i, (sp, tc, tn) in enumerate(keys, 5):
    fe.cell(i, 1, sp); fe.cell(i, 2, tc); fe.cell(i, 3, tn)
    fe.cell(i, 4, f'=SUMIFS(Cells!$P$2:$P${ncel},Cells!$C$2:$C${ncel},A{i},Cells!$F$2:$F${ncel},B{i},Cells!$B$2:$B${ncel},"Nicotine")')
    fe.cell(i, 5, f'=SUMIFS(Cells!$P$2:$P${ncel},Cells!$C$2:$C${ncel},A{i},Cells!$F$2:$F${ncel},B{i},Cells!$B$2:$B${ncel},"AD model")')
    fe.cell(i, 6, f'=IF(D{i}>=3,"k≥3",IF(D{i}=2,"k=2 (cautious)","k=1 (single study)"))')
    fe.cell(i, 7, f'=IF(E{i}>0,"Yes","No AD study")')
    for j in range(1, 8): fe.cell(i, j).font = BODY
last = 4 + len(keys)
for col, w in zip("ABCDEFG", [9, 13, 30, 15, 15, 20, 14]): fe.column_dimensions[col].width = w
fe.freeze_panes = "A5"

# ---------------- Summary ----------------
sm = wb.create_sheet("Summary", 1)
sm["A1"] = "Rodent arm — summary"; sm["A1"].font = TITLE
sm["A2"] = f"Status {DATE}. Protocol v1.6. No expression data opened before OSF registration."; sm["A2"].font = NOTE
def flow(label):
    v = S1[S1[1] == label][2]
    return int(v.iloc[0]) if len(v) else None
s2c = S2.Screen2_decision.value_counts()
s2n = lambda k: int(sum(v for d, v in s2c.items() if d.startswith(k)))
r = 4
def head(text):
    global r
    sm.cell(r, 1, text).font = SUB; r += 1
def line(label, value, note=""):
    global r
    sm.cell(r, 1, label).font = BODY; c = sm.cell(r, 2, value); c.font = BODY; c.number_format = "#,##0"
    if note: sm.cell(r, 3, note).font = NOTE
    r += 1
head("1. Search and Screens 1-2  (numbers copied from ND-AD_Inventory_v1.xlsx)")
line("GEO: unique rodent series identified", flow("GEO: unique rodent series"), "Screen1_Summary; includes the search completion of 2026-10-29")
line("Other repositories: rodent records", flow("Other repositories: rodent records after source filters (see table below)"), "SRA/ENA/DDBJ, BioProject, ArrayExpress, GSA, CNGB, Expression Atlas")
line("Records screened by title/summary (Screen 1)", flow("Records screened (title/summary)"), "Screen1_Summary")
line("Excluded at Screen 1", flow("Excluded at Screen 1"), "Screen1_Summary")
line("Records at Screen 2 (sample metadata)", len(S2), "Screen2_Rodent (fresh search + previous inventory v19)")
line("Excluded at Screen 2", s2n("Excluded"), "Screen2_Rodent")
r += 1
head("2. Screen 3 (paper and files) — formulas over the Records sheet")
for c, h in enumerate(["", "All", "Nicotine / smoke", "AD model"], 1):
    x = sm.cell(r, c, h); x.font = HFONT; x.fill = HFILL
r += 1
top = r
for lab, crit in [("Records", "*"), ("Include", "Include"), ("Pending (author reply)", "Pending"), ("Excluded", "Excluded"), ("Linked (duplicate)", "Linked (duplicate)")]:
    sm.cell(r, 1, lab).font = BODY
    if crit == "*":
        sm.cell(r, 2, f"=COUNTA(Records!$A$2:$A${nrec})")
        sm.cell(r, 3, f'=COUNTIF(Records!$B$2:$B${nrec},"Nicotine / smoke")'); sm.cell(r, 4, f'=COUNTIF(Records!$B$2:$B${nrec},"AD model")')
    else:
        sm.cell(r, 2, f'=COUNTIF(Records!$D$2:$D${nrec},"{crit}")')
        sm.cell(r, 3, f'=COUNTIFS(Records!$D$2:$D${nrec},"{crit}",Records!$B$2:$B${nrec},"Nicotine / smoke")')
        sm.cell(r, 4, f'=COUNTIFS(Records!$D$2:$D${nrec},"{crit}",Records!$B$2:$B${nrec},"AD model")')
    for j in (2, 3, 4): sm.cell(r, j).font = BODY
    r += 1
sm.cell(r, 1, "Check: Include + Pending + Excluded + Linked = Records").font = NOTE
sm.cell(r, 2, f'=IF(SUM(B{top+1}:B{top+4})=B{top},"OK","Mismatch")').font = NOTE
r += 2
head("3. Included records by role")
for c, h in enumerate(["", "All", "Nicotine / smoke", "AD model"], 1):
    x = sm.cell(r, c, h); x.font = HFONT; x.fill = HFILL
r += 1
for lab in ["Primary", "Secondary", "miRNA", "Exploratory"]:
    sm.cell(r, 1, lab).font = BODY
    sm.cell(r, 2, f'=COUNTIFS(Records!$D$2:$D${nrec},"Include",Records!$F$2:$F${nrec},"{lab}")')
    sm.cell(r, 3, f'=COUNTIFS(Records!$D$2:$D${nrec},"Include",Records!$F$2:$F${nrec},"{lab}",Records!$B$2:$B${nrec},"Nicotine / smoke")')
    sm.cell(r, 4, f'=COUNTIFS(Records!$D$2:$D${nrec},"Include",Records!$F$2:$F${nrec},"{lab}",Records!$B$2:$B${nrec},"AD model")')
    for j in (2, 3, 4): sm.cell(r, j).font = BODY
    r += 1
r += 1
head("4. Analysis cells (included and pending records)")
line("Cells", f"=COUNTA(Cells!$A$2:$A${ncel})")
line("Cells of included records", f'=COUNTIF(Cells!$D$2:$D${ncel},"Include")')
line("Animals in included cells (control + case)", f'=SUMIFS(Cells!$K$2:$K${ncel},Cells!$D$2:$D${ncel},"Include")+SUMIFS(Cells!$L$2:$L${ncel},Cells!$D$2:$D${ncel},"Include")',
     "Sum over cells; animals shared between cells of one study are counted more than once")
r += 1
head("5. Tissues where both sides have a primary study — see the Feasibility sheet")
line("Tissues with a primary nicotine study", f"=COUNTA(Feasibility!$A$5:$A${last})")
line("… of which with at least one primary AD-model study", f'=COUNTIF(Feasibility!$G$5:$G${last},"Yes")')
sm.column_dimensions["A"].width = 52; sm.column_dimensions["B"].width = 12; sm.column_dimensions["C"].width = 18; sm.column_dimensions["D"].width = 14

# ---------------- Contacts ----------------
co = wb.create_sheet("Contacts")
CTd = pd.DataFrame({"ID": CT.Contact_ID, "Study": CT["Study (inventory ID)"], "Recipients": CT["Recipient(s)"], "Sent": CT["Date_sent (local time, from Gmail)"],
                    "Reminder": CT.Reminder_sent, "Status": CT.Status, "Reply": CT["Reply summary"], "Follow-up due": CT["Follow-up due"]})
table(co, CTd, [7, 26, 34, 18, 22, 40, 40, 26], "Contacts", wrap=("Study", "Recipients", "Status", "Reply", "Reminder", "Follow-up due", "Sent"))
for rr in range(2, co.max_row + 1):
    s = co.cell(rr, 6).value or ""
    if s.startswith("Answered"): co.cell(rr, 6).fill = PatternFill("solid", fgColor="E2F0D9")
    elif s.startswith("Partly"): co.cell(rr, 6).fill = PatternFill("solid", fgColor="FFF2CC")
    elif s.startswith("Bounced"): co.cell(rr, 6).fill = PatternFill("solid", fgColor="F8CBAD")

# ---------------- Decisions ----------------
de = wb.create_sheet("Decisions")
DLd = DL[DL.Decision.str.match(r"D-\d+") | DL.Decision.isin(["Search completion", "Second reviewer", "Screen 1", "Screen 2", "Screen 3"])]
DLd = pd.DataFrame({"Item": DLd.Decision, "Status": DLd.Status, "Date": DLd.Date, "Text": DLd.Text})
DLd["_k"] = DLd.Item.map(lambda s: (0, int(s[2:])) if re.match(r"D-\d+", s) else (1, 0))
DLd = DLd.sort_values("_k").drop(columns="_k")
table(de, DLd, [18, 34, 11, 120], "Decisions", wrap=("Text", "Status"))

# ---------------- Codes ----------------
cd = wb.create_sheet("Codes")
cd["A1"] = "Exclusion codes"; cd["A1"].font = SUB
X = XC[XC.code.str.match(r"X\d+")][["code", "meaning"]].rename(columns={"code": "Code", "meaning": "Meaning"})
for j, h in enumerate(["Code", "Meaning"], 1):
    c = cd.cell(2, j, h); c.font = HFONT; c.fill = HFILL
for i, rw in enumerate(X.itertuples(index=False), 3):
    cd.cell(i, 1, rw.Code).font = BODY; cd.cell(i, 2, rw.Meaning).font = BODY
fr = i + 2
cd.cell(fr, 1, "Flags (Records and Cells sheets)").font = SUB
for j, h in enumerate(["Flag", "Meaning"], 1):
    c = cd.cell(fr + 1, j, h); c.font = HFONT; c.fill = HFILL
for i, (k, v) in enumerate(sorted(FLAGS.items()), fr + 2):
    cd.cell(i, 1, k).font = BODY; cd.cell(i, 2, v).font = BODY
cd.column_dimensions["A"].width = 12; cd.column_dimensions["B"].width = 110

for w in wb.worksheets:
    w.sheet_properties.tabColor = {"Guide": "1F4E6B", "Summary": "1F4E6B", "Records": "70AD47", "Cells": "70AD47", "Feasibility": "ED7D31"}.get(w.title, "A5A5A5")
wb.save(OUT)
print(OUT, len(REC), "records", len(CEL), "cells", len(keys), "feasibility rows")
