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
    AUTO = pd.read_csv(HERE + "g3_auto.tsv", sep="\t", dtype=str).fillna("").set_index("Record_ID") if os.path.exists(HERE + "g3_auto.tsv") else pd.DataFrame()
    CODE = {v: k for k, v in S2.ROLE.items() if k}
    for rid, d in D3.items():   # group 3 decision files leave routine fields empty (None): filled from g3_auto.tsv / Screen 2
        for k in ("paper", "source", "design", "units", "files", "quality", "funding", "coi", "tobacco"):
            if d.get(k) is None: d[k] = AUTO.loc[rid, k] if rid in AUTO.index and k in AUTO.columns else ""
        if d.get("role") is None: d["role"] = CODE.get(r2.loc[r2.Record_ID == rid, "Role (record)"].iloc[0], "")
        d.setdefault("tier", ""); d["tier"] = d["tier"] or ""
        if not d["tobacco"]: d["tobacco"] = "N"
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
    GROUPS = {"s3_g1": "Group 1: records with a nicotine or smoke cell after Screen 2",
              "s3_g2": "Group 2: AD records with a primary cell in a tissue that also has a primary nicotine study",
              "s3_g3": "Group 3: the remaining Screen 2-eligible and unclear records"}
    R["Group"] = R.Screen3_batch.str.slice(0, 5)
    flow = []
    for g, lab in GROUPS.items():
        sub = R[R.Group == g]
        if not len(sub): continue
        flow.append(("Input", lab, len(sub)))
        for k in DEC3: flow.append((f"Screen 3 ({g[-2:]})", DEC3[k], int((sub.Screen3_decision == DEC3[k]).sum())))
    for k, v in R["Role (Screen 3)"].value_counts().items(): flow.append(("Role after Screen 3 (all groups)", k, int(v)))
    nic_r = R[R.Group == "s3_g1"]
    for k, v in nic_r.ND_tier.str.extract(r"^(R-\d|Smoke|Unknown)")[0].fillna("other").value_counts().items(): flow.append(("ND_tier (group 1, first label)", k, int(v)))
    flow.append(("Tobacco industry", "Records with tobacco-industry affiliation or funding", int((R.Tobacco_industry == "Y").sum())))
    for f in FL:
        n = int(R.Flags.str.split(", ").apply(lambda x: f in x).sum())
        if n: flow.append(("Flags", f"{f}: {FL[f]}", n))
    F = pd.DataFrame(flow, columns=["Stage", "Item", "n"])
    INC = C[(C.Screen3_decision == DEC3["INCL"]) & (C.Cell_role == "Primary-eligible")]
    inc = INC[INC.Class.str.startswith(NIC)]
    ad3 = INC[~INC.Class.str.startswith(NIC)]
    screened = set(R.Record_ID)
    ad2 = c2[(c2.Screen2_decision.str.startswith("Eligible")) & (c2.Cell_role == "Primary-eligible") & ~c2.Class.str.startswith(NIC) & ~c2.Record_ID.isin(screened)]
    keys = ["Species", "Tissue_code"]
    M = inc.groupby(keys + ["Class"]).agg(nicotine_studies=("Study", "nunique"),
                                          nicotine_studies_without_tobacco=("Study", lambda s: s[inc.loc[s.index, "Tobacco_industry"] == "N"].nunique()),
                                          n_control=("n_control", "sum"), n_case=("n_case", "sum")).reset_index()
    cls = lambda d: d.groupby(keys).apply(lambda x: "; ".join(f"{k} {x[x.Class == k].Study.nunique()}" for k in sorted(set(x.Class))), include_groups=False)
    adk = pd.DataFrame({"AD studies passed Screen 3": ad3.groupby(keys).Study.nunique(), "AD classes (Screen 3)": cls(ad3) if len(ad3) else pd.Series(dtype=str),
                        "AD studies not yet in Screen 3": ad2.groupby(keys).Study.nunique()}).reset_index()
    M = M.merge(adk, how="left", on=keys)
    for c_ in ["AD studies passed Screen 3", "AD studies not yet in Screen 3"]: M[c_] = M[c_].fillna(0).astype(int)
    M["AD classes (Screen 3)"] = M["AD classes (Screen 3)"].fillna("")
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
    ws.append(["Screen 3 (paper and files), rodent arm — group 1 (nicotine and smoke records) and group 2 (AD records in overlap tissues); read 2026-10-29; conventions in search/screen3/PROGRESS.md"]); ws.append([])
    r1 = ws.max_row + 1; ws.append(list(F.columns))
    for r in F.itertuples(index=False): ws.append(list(r))
    ws.append([]); ws.append(["Primary nicotine cells that passed Screen 3, by species x exact tissue, with the primary AD studies in the same tissue (passed Screen 3, and not yet screened)"])
    r2_ = ws.max_row + 1; ws.append(list(M.columns))
    for r in M.itertuples(index=False): ws.append(list(r))
    dl = wb["Decision_Log"]; have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
    if "Screen 3 (group 1)" in have: dl.delete_rows(have["Screen 3 (group 1)"]); have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
    n = dict(zip(F.Item, F.n))
    cnt = R.groupby("Group").Screen3_decision.value_counts().unstack(fill_value=0)
    txt = "; ".join(f"{g}: {len(R[R.Group == g])} records, " + ", ".join(f"{int(cnt.loc[g].get(DEC3[k], 0))} {k.lower()}" for k in ("INCL", "UNC", "PEND", "EXCL"))
                    for g in cnt.index)
    R = R.drop(columns="Group")
    row = ("Screen 3", "Done (rodent arm, groups 1-3); researcher decided the unclear records", TODAY,
           f"{len(R)} records read (papers, repository files, funding, COI) — {txt}. "
           f"{n['Records with tobacco-industry affiliation or funding']} records with tobacco-industry links. Conventions: search/screen3/PROGRESS.md.")
    if row[0] in have:
        for j, v in enumerate(row, 1): dl.cell(have[row[0]], j).value = v
    else: dl.append(list(row))
    ACC = "Accepted (researcher, 2026-10-29); protocol v1.6"
    for drow in [
        ("D-24", ACC, "2026-10-29", "Mouse frontal cortex: the exact tissues FCX, PFC and mPFC stay separate cells (protocol 5.1; primary), and a pre-registered "
         "'frontal-cortex family' meta-analysis that combines the three (tissue as moderator, leave-one-tissue-out) is also run and reported as "
         "exploratory. Both analyses go into the OSF registration."),
        ("D-25", "Decided (researcher, 2026-10-29): proposal not adopted; protocol v1.6", "2026-10-29", "No sensitivity analysis without tobacco-industry-linked studies: all "
         "studies are analysed together. Tobacco-industry links (protocol 7) stay recorded and reported (Screen3_Rodent: Tobacco_industry, flag TOB)."),
        ("D-27", "Accepted (researcher, 2026-10-29); protocol v1.6", "2026-10-29", "Multiplexed single-cell designs in which each genotype has its "
         "own lane or library (GSE245391, GSE253581): included for sensitivity analyses only, never in a main signature."),
        ("D-29", "Accepted (researcher, 2026-10-29); protocol v1.6", "2026-10-29", "AAV-mediated human tau overexpression stays in the 'Tau' class (GSE223840, "
         "GSE272794, GSE314950, GSE329170). App NL-G-F x hMAPT knock-in (humanised wild-type tau) stays in 'Combined' (GSE221712, GSE171095, "
         "GSE262426, PRJNA1086227). APOE*4/Trem2*R47H knock-in alone is no protocol class."),
        ("D-26", "Accepted (researcher, 2026-10-29); protocol v1.6", "2026-10-29", "Nicotine tiers: 3-6 d of daily nicotine = R-2 with the "
         "BORDER flag (GSE59927 3-d and 5-d arms, PMID:39289039 3-d arm, GSE280272, GSE157726, SUPP:eLife24771-HIP, GSE280738); 5 d/wk schedules stay R-2 "
         "borderline (PMID:39574597, GSE142400); acute exposure only (a single dose or a few doses) = excluded, code X14 (GSE15774, GSE291083, GSE6614, GSE6388)."),
        ("D-28", "Accepted (researcher, 2026-10-29); protocol v1.6", "2026-10-29", "Nicotine records whose groups may be confounded with "
         "processing batch are kept with the BATCH flag instead of being excluded: CRA016632 (injections and VTA dissection done batch-wise by group) and "
         "GSE59927 (vehicle and nicotine arrays extracted on different dates). Exception to protocol 6.1."),
        ("D-30", "Accepted (researcher, 2026-11-08)", "2026-11-08", "Nicotine records whose regimen details (dose, route, schedule, withdrawal "
         "length) are not reported and whose authors have not replied are included instead of kept pending, when the depositors' own description "
         "rules out acute exposure: class and ND_tier take the most conservative reading of the documented design, flag NOREG, and the pre-specified "
         "R-1/R-2-only sensitivity analysis removes them. Applied to PRJNA1533848 and its companion PRJNA1521358 (same animals; chronic nicotine in a "
         "CPP paradigm with withdrawal groups: Nic-CPP and Nic-withdrawal cells, R-3, primary-eligible) and PRJCA024389 (chronic nicotine, R-3). "
         "GSE303257 stays pending (acute exposure not ruled out)."),
        ("Registration timing", "Recorded (researcher, 2026-11-08)", "2026-11-08", "By the researcher's decision, OSF registration (P1) is deferred "
         "and the rodent-arm analyses (C3-C8: DE, signatures, F1 overlap) were run on Kaggle from 2026-11-07, before registration and before the SAP "
         "is locked (protocol 9; P1 and P3). This order is to be stated in the registration and in the paper; protocol text that says no DE has been "
         "run is to be updated in the next version."),
        ("Second reviewer", "None available (researcher, 2026-10-29)", "2026-10-29", "Screens 1-3 are single-reviewer so far; to be reported as a "
         "limitation unless a second reviewer checks the decisions later."),
    ]:
        have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
        if "Model classes" in have: dl.delete_rows(have.pop("Model classes")); have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
        if drow[0] in have:
            for j, v in enumerate(drow, 1): dl.cell(have[drow[0]], j).value = v
        else: dl.append(list(drow))
    xc = wb["Exclusion_Codes"]; codes = {xc.cell(r, 1).value: r for r in range(1, xc.max_row + 1)}
    x14 = ("X14", "Acute nicotine exposure only (a single dose or a few doses)", "D-26 (2026-10-29); applied at Screen 3")
    if "X14" in codes:
        for j, v in enumerate(x14, 1): xc.cell(codes["X14"], j).value = v
    else: xc.append(list(x14))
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
