"""Screen 3 (paper and files) of the rodent arm -> sheets Screen3_Rodent, Screen3_Cells, Screen3_Summary in ND-AD_Inventory_v1.xlsx.
Decision files s3_*.py hold D3 = {Record_ID: dict(dec, code, role, tier, cells, paper, source, design, units, files, quality, funding,
coi, tobacco, flags, note)}; cells=None keeps the record's Screen 2 cells. Records not yet in a decision file are still waiting for Screen 3.
Group 1 = the 33 records with a nicotine or smoke cell. No expression values are opened before OSF registration (protocol P1)."""
import glob, importlib.util, os, re
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OUT = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
TODAY = "2026-10-29"
s = importlib.util.spec_from_file_location("s2", HERE + "../screen2/build_screen2.py"); S2 = importlib.util.module_from_spec(s); s.loader.exec_module(S2)
DEC3 = {"INCL": "Include → data stage (after OSF)", "UNC": "Unclear → second reviewer", "PEND": "Pending (author reply)",
        "EXCL": "Excluded", "LINK": "Linked record (X10)"}
NEXT = {"INCL": "P3 after OSF: download files, QC (protocol 8), D/R/T roles", "UNC": "Second reviewer; resolve the open issue in the note",
        "PEND": "Contact_Log follow-up", "EXCL": "—", "LINK": "Counted under source record"}
SHEETS = ["Screen3_Rodent", "Screen3_Cells", "Screen3_Summary"]
NIC = ("Nic", "Smoke")

def load():
    D3, B3, flags = {}, {}, {}
    for f in sorted(glob.glob(HERE + "s3_*.py")):
        sp = importlib.util.spec_from_file_location("m", f); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
        assert not set(D3) & set(m.D3), (f, set(D3) & set(m.D3))
        D3.update(m.D3); B3.update({k: os.path.basename(f)[:-3] for k in m.D3}); flags.update(m.FLAGS)
    return D3, B3, flags

if __name__ == "__main__":
    D3, B3, FL = load()
    r2 = pd.read_excel(OUT, "Screen2_Rodent", dtype=str).fillna("")
    c2 = pd.read_excel(OUT, "Screen2_Cells", dtype=str).fillna("")
    missing = set(D3) - set(r2.Record_ID)
    assert not missing, missing
    rows, cells = [], []
    for rid, d in D3.items():
        assert d["dec"] in DEC3 and (d["dec"] != "EXCL" or d["code"]), rid
        assert all(f in FL for f in d["flags"]), (rid, d["flags"])
        b = r2[r2.Record_ID == rid].iloc[0]
        old = c2[c2.Record_ID == rid]
        species = old.Species.iloc[0] if len(old) else b.Species
        if d["cells"] is None:
            pcs = [{k: (v if v != "" else None) if k in ("n_control", "n_case") else v for k, v in r[["Cell_role", "Species", "Tissue_code", "Tissue", "Class",
                    "Model / regimen", "Control", "n_control", "n_case", "Details", "Cohort"]].items()} for _, r in old.iterrows()]
            for p in pcs:
                for k in ("n_control", "n_case"): p[k] = int(p[k]) if p[k] not in (None, "") else None
        else:
            pcs = [S2.parse_cell(c, species) for c in d["cells"]]
        tob = "Y" if d["tobacco"].startswith("Y") else "N"
        for p in pcs:
            cells.append({"Cand_ID": b.Cand_ID, "Record_ID": rid, "Screen3_decision": DEC3[d["dec"]], **p, "Study": p["Cohort"] or rid,
                          "ND_tier": d["tier"] if p["Class"].startswith(NIC) else "", "Tobacco_industry": tob, "Flags": ", ".join(d["flags"])})
        rows.append({"Cand_ID": b.Cand_ID, "Record_ID": rid, "Species": species, "Screen2_decision": b.Screen2_decision, "Screen2_role": b["Role (record)"],
                     "Screen3_decision": DEC3[d["dec"]], "Screen3_code": d["code"], "Role (Screen 3)": S2.ROLE[d["role"]], "ND_tier": d["tier"],
                     "N_cells": len(pcs), "Cells": "; ".join(f"{p['Tissue_code']} {p['Class']} {p['n_control']}v{p['n_case']}" for p in pcs),
                     "Paper": d["paper"], "Read": d["source"], "Design and regimen": d["design"], "Independent units": d["units"], "Files": d["files"],
                     "RNA quality; randomisation / blinding": d["quality"], "Funding": d["funding"], "COI statement": d["coi"],
                     "Tobacco_industry": tob, "Tobacco detail": d["tobacco"][3:] if tob == "Y" else "",
                     "Flags": ", ".join(d["flags"]), "Flag meaning": "; ".join(FL[f] for f in d["flags"]), "Screen3_note": d["note"],
                     "Screen3_batch": B3[rid], "Next_step": NEXT[d["dec"]]})
    R, C = pd.DataFrame(rows), pd.DataFrame(cells)
    # ---- summary ----
    flow = [("Input", "Group 1: records with a nicotine or smoke cell after Screen 2", len(R))]
    for k in DEC3: flow.append(("Screen 3", DEC3[k], int((R.Screen3_decision == DEC3[k]).sum())))
    for k, v in R["Role (Screen 3)"].value_counts().items(): flow.append(("Role after Screen 3", k, int(v)))
    for k, v in R.ND_tier.str.extract(r"^(R-\d|Smoke|Unknown)")[0].fillna("other").value_counts().items(): flow.append(("ND_tier (first label)", k, int(v)))
    flow.append(("Tobacco industry", "Records with tobacco-industry affiliation or funding", int((R.Tobacco_industry == "Y").sum())))
    for f in FL:
        n = int(R.Flags.str.split(", ").apply(lambda x: f in x).sum())
        if n: flow.append(("Flags", f"{f}: {FL[f]}", n))
    F = pd.DataFrame(flow, columns=["Stage", "Item", "n"])
    inc = C[(C.Screen3_decision == DEC3["INCL"]) & (C.Cell_role == "Primary-eligible") & C.Class.str.startswith(NIC)]
    ad = c2[(c2.Screen2_decision.str.startswith("Eligible")) & (c2.Cell_role == "Primary-eligible") & ~c2.Class.str.startswith(NIC)]
    keys = ["Species", "Tissue_code"]
    M = inc.groupby(keys + ["Class"]).agg(nicotine_studies=("Study", "nunique"),
                                          nicotine_studies_without_tobacco=("Study", lambda s: s[inc.loc[s.index, "Tobacco_industry"] == "N"].nunique()),
                                          n_control=("n_control", "sum"), n_case=("n_case", "sum")).reset_index()
    adk = ad.groupby(keys).agg(AD_studies=("Study", "nunique"),
                               AD_classes=("Class", lambda s: "; ".join(f"{k} {ad.loc[s.index][ad.loc[s.index].Class == k].Study.nunique()}" for k in sorted(set(s))))).reset_index()
    M = M.merge(adk, how="left", on=keys).rename(columns={"AD_studies": "AD_studies (Screen 2 eligible)", "AD_classes": "AD studies by class"})
    M["AD_studies (Screen 2 eligible)"] = M["AD_studies (Screen 2 eligible)"].fillna(0).astype(int); M["AD studies by class"] = M["AD studies by class"].fillna("")
    M[["n_control", "n_case"]] = M[["n_control", "n_case"]].fillna(0).astype(int)
    M = M.rename(columns={"n_control": "n_control (sum of cells)", "n_case": "n_case (sum of cells)"})
    M["k rule (protocol 9.2)"] = M.nicotine_studies.map(lambda k: "k=1: single-study signature" if k == 1 else "k=2: cautious estimate" if k == 2 else "k>=3: full meta-analysis")
    wb = load_workbook(OUT)
    for s_ in SHEETS:
        if s_ in wb.sheetnames: del wb[s_]
    pos = wb.sheetnames.index("Screen2_Summary") + 1
    for i, (s_, df) in enumerate([("Screen3_Rodent", R), ("Screen3_Cells", C)]):
        ws = wb.create_sheet(s_, pos + i); ws.append(list(df.columns))
        for r in df.itertuples(index=False): ws.append([None if (isinstance(v, float) and pd.isna(v)) else v for v in r])
    ws = wb.create_sheet("Screen3_Summary", pos + 2)
    ws.append(["Screen 3 (paper and files), rodent arm — group 1 (nicotine and smoke records); read 2026-10-29; conventions in search/screen3/PROGRESS.md"]); ws.append([])
    r1 = ws.max_row + 1; ws.append(list(F.columns))
    for r in F.itertuples(index=False): ws.append(list(r))
    ws.append([]); ws.append(["Primary nicotine cells that passed Screen 3, by species x exact tissue, with Screen 2-eligible primary AD studies in the same tissue"])
    r2_ = ws.max_row + 1; ws.append(list(M.columns))
    for r in M.itertuples(index=False): ws.append(list(r))
    dl = wb["Decision_Log"]; have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
    n = dict(zip(F.Item, F.n))
    row = ("Screen 3 (group 1)", "Done (rodent nicotine / smoke records)", TODAY,
           f"{len(R)} records read (papers, repository files, funding, COI): {n[DEC3['INCL']]} include, {n[DEC3['UNC']]} unclear, {n[DEC3['PEND']]} pending; "
           f"{n['Records with tobacco-industry affiliation or funding']} with tobacco-industry links. GSE115188 upgraded to primary (10-d exposure); "
           "PMID:41903536 linked to GSE319475. Conventions: search/screen3/PROGRESS.md.")
    if row[0] in have:
        for j, v in enumerate(row, 1): dl.cell(have[row[0]], j).value = v
    else: dl.append(list(row))
    rd = wb["README"]
    line = ("Screen3_Rodent / Screen3_Cells / Screen3_Summary: Screen 3 (papers and files) of the rodent arm, started 2026-10-29 with group 1 "
            "(records with a nicotine or smoke cell). One row per record (regimen, ND_tier, units, files, funding, COI, tobacco-industry link, flags); "
            "one row per analysis cell. No expression values opened before OSF registration.")
    old = next((rd.cell(r, 1) for r in range(1, rd.max_row + 1) if str(rd.cell(r, 1).value or "").startswith("Screen3_Rodent / Screen3_Cells")), None)
    if old is not None: old.value = line
    else: rd.append([line])
    fill = {"Include → data stage (after OSF)": "E2F0D9", "Unclear → second reviewer": "FFF2CC", "Pending (author reply)": "FCE4D6"}
    for s_ in SHEETS:
        w = wb[s_]
        hdr_row = 1 if s_ != "Screen3_Summary" else r1
        for rr in ([1] if s_ != "Screen3_Summary" else [r1, r2_]):
            for c in w[rr]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
        for col in w.columns:
            L = max(len(str(c.value or "")) for c in col[:300])
            w.column_dimensions[get_column_letter(col[0].column)].width = min(max(10, L * 0.9), 60)
        if s_ != "Screen3_Summary":
            w.freeze_panes = "C2"; w.auto_filter.ref = w.dimensions
            h = [c.value for c in w[1]]; dc = h.index("Screen3_decision") + 1
            for r in range(2, w.max_row + 1):
                v = w.cell(r, dc).value
                for c in range(1, min(w.max_column, 3) + 1):
                    if v in fill: w.cell(r, c).fill = PatternFill("solid", fgColor=fill[v])
                for c in range(1, w.max_column + 1): w.cell(r, c).alignment = Alignment(wrap_text=True, vertical="top")
    wb.save(OUT)
    print(F.to_string(index=False)); print(M.to_string(index=False)); print(len(C), "cells")
