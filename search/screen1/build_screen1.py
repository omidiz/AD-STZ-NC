"""Screen 1 (title/summary) of the fresh rodent GEO search -> sheets in ND-AD_Inventory_v1.xlsx."""
import glob, importlib.util, os, re, pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
S = HERE + "../2026-10-28_scoping/"
OUT = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"

D, BATCH = {}, {}
for f in sorted(glob.glob(HERE + "s1_*.py")):
    s = importlib.util.spec_from_file_location("m", f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    D.update(m.D); BATCH.update({k: os.path.basename(f)[:-3] for k in m.D})
tri = pd.read_csv(S + "rodent_triage.tsv", sep="\t", dtype=str).fillna("")
prior = pd.read_excel(OUT, sheet_name="Prior_v19_Rescreen", dtype=str).fillna("")

# step-1 decisions of v19 records, by GSE and by PMID
P = {}
for _, r in prior.iterrows():
    for k in re.findall(r"GSE\d+", r.Record_ID) + ["PMID:" + p for p in re.findall(r"PMID:(\d+)", r.Record_ID)]:
        P.setdefault(k, []).append(f"{r['Decision_v1.3']}{' ' + r.Code if r.Code else ''}{' — ' + r.Role if r.Role else ''} [{r.Record_ID}]")

LABEL = {"INC": "Include → Screen 2", "UNC": "Unclear → Screen 2", "MIR": "miRNA stream → Screen 2", "SUPP": "Supporting only",
         "LINK": "Linked record (SuperSeries)", "EXCL": "Excluded"}
NEXT = {"INC": "Screen 2: sample metadata (GSM characteristics), independence, files", "UNC": "Screen 2 + second reviewer",
        "MIR": "miRNA stream: Screen 2", "SUPP": "Evidence map only (no DE)", "LINK": "SuperSeries expansion check", "EXCL": "—"}
SEC = r"secondary|sorted|TRAP|snRNA|scRNA|single-cell|spatial|multiome|choroid|pineal|vessel|microglia|astrocyte|oligodendrocyte|neurons|T cells|myeloid|macrophage|immune cells"

def role(dec, cls, tis, tier, note):
    if dec not in ("INC", "UNC", "MIR"): return ""
    if dec == "MIR": return "miRNA stream"
    if "class decision" in cls: return "Pending class decision (D-23)"
    if tier.startswith("R-3") or "acute" in cls.lower(): return "Exploratory (acute / R-3)"
    if cls.startswith("Smoke") or re.search(SEC, tis + " " + note, re.I): return "Secondary"
    return "Primary-eligible"

rows = []
for _, r in tri.iterrows():
    base = {c: r[c] for c in ["GSE", "stream", "title", "taxon", "type", "n_samples", "platform", "pubdate", "pubmed", "summary",
                              "tag_tissue", "tag_model", "tag_nicotine", "tag_flags", "nicotine_record", "old_inventory_v19"]}
    if r.old_inventory_v19:
        keys = [r.GSE] + ["PMID:" + p for p in r.pubmed.split(";") if p]
        hits = sorted({h for k in keys for h in P.get(k, [])})
        base.update({"Screen1_decision": "In v19 — step-1 decision applies", "Screen1_code": "", "Class": "", "Tissue_exact": "", "ND_tier": "",
                     "Role (provisional)": "", "Screen1_note": "; ".join(hits) or "v19 record (see Prior_v19_Rescreen)", "Next_step": "See Prior_Candidates",
                     "Screen1_batch": "step 1", "_dec": "V19"})
    else:
        dec, code, cls, tis, tier, note = D[r.GSE]
        base.update({"Screen1_decision": LABEL[dec], "Screen1_code": code, "Class": cls, "Tissue_exact": tis, "ND_tier": tier,
                     "Role (provisional)": role(dec, cls, tis, tier, note), "Screen1_note": note, "Next_step": NEXT[dec],
                     "Screen1_batch": BATCH[r.GSE], "_dec": dec})
    base.update({k: "" for k in ["Species_verified", "N_control", "N_case", "Data_level", "Screen2_decision", "Screen2_reason", "Reviewer_notes"]})
    rows.append(base)
R = pd.DataFrame(rows)
assert set(D) == set(R.loc[R._dec != "V19", "GSE"]), "decision files and triage table disagree"

# candidates from the new search (INC / MIR / UNC), grouped for reading
C = R[R._dec.isin(["INC", "MIR", "UNC"])].copy()
def group(c):
    if re.match(r"(Nicotine|Smoke)", c): return "1 Nicotine / smoke"
    if "ICV-STZ" in c: return "2 ICV-STZ"
    if "Aβ injection" in c: return "3 Aβ injection (D-21)"
    if "class decision" in c: return "4 Tau seeding (pending D-23)"
    if re.search(r"tau", c, re.I) and not re.search(r"amyloid|combined", c, re.I): return "6 Tau"
    if re.search(r"combined", c, re.I): return "7 Combined"
    if re.search(r"amyloid|APP|5xFAD", c, re.I): return "5 Amyloid"
    return "8 Other / to verify"
C["Group"] = C.Class.map(group)
C["_d"] = C._dec.map({"INC": 0, "MIR": 1, "UNC": 2})
C["_r"] = C["Role (provisional)"].map({"Primary-eligible": 0, "Secondary": 1, "Exploratory (acute / R-3)": 2, "miRNA stream": 3, "Pending class decision (D-23)": 4})
C = C.sort_values(["Group", "_d", "_r", "GSE"])
C.insert(0, "Cand_ID", [f"NC-{k+1:03d}" for k in range(len(C))])
C = C[["Cand_ID", "GSE", "Group", "Screen1_decision", "Role (provisional)", "Class", "Tissue_exact", "ND_tier", "taxon", "type",
       "n_samples", "title", "Screen1_note", "pubmed", "Next_step"]]

# PRISMA-style flow for this search (GEO rodent streams + PubMed-linked GEO)
files = {"E_rodent_AD_models.tsv": "S-06", "E2_rodent_ICV_STZ_broad.tsv": "S-10", "E3_rodent_Abeta_injection.tsv": "S-13",
         "F_rodent_nicotine.tsv": "S-07", "F2_rodent_smoke_vapour.tsv": "S-14", "H2_miRNA_rodent.tsv": "S-09", "PM_rodent_linked.tsv": "S-11/S-12"}
parts = {f: pd.read_csv(S + f, sep="\t", dtype=str).fillna("") for f in files}
allr = pd.concat(parts.values(), ignore_index=True)
uniq = allr.drop_duplicates("GSE")
n_id = len(allr); n_u = len(uniq); n_rod = int(uniq.taxon.str.contains("Mus musculus|Rattus norvegicus").sum())
dec = R._dec.value_counts()
flow = [("Identification", f"Records identified (GEO streams + PubMed-linked GSE): {n_id}", n_id),
        ("Identification", "  of which by stream: " + "; ".join(f"{files[f]} {len(p)}" for f, p in parts.items()), ""),
        ("Identification", "Duplicate GSE across streams removed", n_id - n_u),
        ("Identification", "Non-rodent taxa removed (human-only etc.)", n_u - n_rod),
        ("Identification", "Unique rodent GSE", n_rod),
        ("Identification", "Already in previous inventory v19 (decided at step 1; not re-screened)", int(dec.get("V19", 0))),
        ("Identification", "SuperSeries / linked records (X10)", int(dec.get("LINK", 0))),
        ("Screening", "Records screened (title/summary)", int(len(D) - dec.get("LINK", 0))),
        ("Screening", "Excluded at Screen 1", int(dec.get("EXCL", 0)))]
for code, n in R[R._dec == "EXCL"].Screen1_code.value_counts().sort_index(key=lambda s: s.str[1:].astype(int)).items():
    flow.append(("Screening", f"  {code}", int(n)))
flow += [("Screening", "Supporting only (targeted panels; evidence map, no DE)", int(dec.get("SUPP", 0))),
         ("Eligibility", "To Screen 2 (sample metadata): Include", int(dec.get("INC", 0))),
         ("Eligibility", "To Screen 2: Unclear (+ second reviewer)", int(dec.get("UNC", 0))),
         ("Eligibility", "To Screen 2: miRNA stream", int(dec.get("MIR", 0))),
         ("Eligibility", "Total to Screen 2", int(dec.get("INC", 0) + dec.get("UNC", 0) + dec.get("MIR", 0)))]
F = pd.DataFrame(flow, columns=["Stage", "Item", "n"])
G = C.groupby(["Group", "Screen1_decision"]).size().unstack(fill_value=0).reset_index()
roles = C.groupby(["Role (provisional)", "Screen1_decision"]).size().unstack(fill_value=0).reset_index()

slog_add = []
gc = pd.read_csv(S + "geo_counts.csv", dtype=str)
for sid, stream, purpose in [("S-13", "E3_rodent_Abeta_injection", "rodent: Aβ-injection class (D-21)"),
                             ("S-14", "F2_rodent_smoke_vapour", "rodent: smoke / vapour (D-20)")]:
    g = gc[gc.stream == stream].iloc[0]
    slog_add.append([sid, stream, g.database, g.date_run, g.filters, g["count"], g.query, purpose])

R = R.drop(columns="_dec")
wb = load_workbook(OUT)
for s in ["Rodent_Screening", "New_Candidates", "Screen1_Summary"]:
    if s in wb.sheetnames: del wb[s]
wb.save(OUT)
with pd.ExcelWriter(OUT, engine="openpyxl", mode="a", if_sheet_exists="overlay") as w:
    C.to_excel(w, sheet_name="New_Candidates", index=False)
    F.to_excel(w, sheet_name="Screen1_Summary", index=False)
    G.to_excel(w, sheet_name="Screen1_Summary", index=False, startrow=len(F) + 2)
    roles.to_excel(w, sheet_name="Screen1_Summary", index=False, startrow=len(F) + len(G) + 5)
    R.to_excel(w, sheet_name="Rodent_Screening", index=False)

wb = load_workbook(OUT)
sl = wb["Search_Log"]
have = {sl.cell(r, 1).value for r in range(1, sl.max_row + 1)}
for row in slog_add:
    if row[0] not in have: sl.append(row)
dl = wb["Decision_Log"]
have = {dl.cell(r, 1).value for r in range(1, dl.max_row + 1)}
for row in [("Screen 1", "Done", "2026-10-28", "Fresh rodent GEO search: 1,301 new records screened at title/summary (59 v19 records carry their step-1 decision). Conventions: search/screen1/PROGRESS.md."),
            ("D-23 (proposed)", "Awaiting researcher", "2026-10-28", "Tau-seeding injection (human AD-brain tau / sarkosyl-insoluble extract or synthetic tau fibrils into WT rodents): own AD-model class 'tau seeding' in a separate cell (like D-21), or exclude (X2)? Records: GSE169686, GSE294261, GSE294331, GSE283155 (fibril arm).")]:
    if row[0] not in have: dl.append(list(row))
xc = wb["Exclusion_Codes"]
for r in range(1, xc.max_row + 1):
    if xc.cell(r, 1).value == "X12": xc.cell(r, 2).value = "Molecule/assay out of scope (protein IHC, behaviour, microbiome, tracing, tsRNA, circRNA-only, m6A/ac4C-only, Hi-C)"

fill = {"Primary-eligible": "E2F0D9", "Secondary": "DDEBF7", "Exploratory (acute / R-3)": "FFF2CC", "miRNA stream": "EDE2F6",
        "Pending class decision (D-23)": "FCE4D6"}
for name in ["New_Candidates", "Screen1_Summary", "Rodent_Screening", "Search_Log", "Decision_Log"]:
    ws = wb[name]; ws.freeze_panes = "C2" if name != "Screen1_Summary" else "A2"
    if name != "Screen1_Summary": ws.auto_filter.ref = ws.dimensions
    hdr = [c.value for c in ws[1]]
    for c in ws[1]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
    for j, h in enumerate(hdr, 1):
        wdt = 16
        if h in ("title", "Screen1_note", "Item", "Text", "query"): wdt = 70
        elif h in ("summary",): wdt = 40
        elif h in ("Class", "Tissue_exact", "Next_step", "Group", "Screen1_decision", "Role (provisional)", "old_inventory_v19"): wdt = 30
        ws.column_dimensions[get_column_letter(j)].width = wdt
    if "Role (provisional)" in hdr:
        k = hdr.index("Role (provisional)") + 1
        for r in range(2, ws.max_row + 1):
            v = ws.cell(r, k).value
            if v in fill:
                for c in ws[r][:4]: c.fill = PatternFill("solid", fgColor=fill[v])
ss = wb["Screen1_Summary"]
for r in (len(F) + 3, len(F) + len(G) + 6):
    for c in ss[r]: c.font = Font(bold=True)
order = ["README", "Prior_Candidates", "New_Candidates", "Screen1_Summary", "Prior_v19_Rescreen", "Rescreen_Summary", "Decision_Log",
         "Decision_Terms", "Exclusion_Codes", "Contact_Log_v19", "Search_Log", "Rodent_Screening"]
wb._sheets = [wb[s] for s in order]
rd = wb["README"]
have = {rd.cell(r, 1).value for r in range(1, rd.max_row + 1)}
for line in ["New_Candidates / Screen1_Summary / Rodent_Screening: step 2 (2026-10-28) — fresh rodent GEO search, Screen 1 (title/summary) of 1,301 new records; "
             "'Include' and 'Unclear' both go to Screen 2 (sample metadata). Role is provisional until Screen 2."]:
    if line not in have: rd.append([line])
wb.save(OUT)
print(F.to_string(index=False)); print(G.to_string(index=False)); print(roles.to_string(index=False))
