"""Screen 2 (sample metadata) of the rodent arm -> sheets Screen2_Rodent, Screen2_Cells, Screen2_Summary in ND-AD_Inventory_v1.xlsx.
Decision files s2_*.py hold D = {Record_ID: (decision, code, role, [cells], note)}:
  decision  ELIG (eligible -> Screen 3: paper and files) | UNC (still unclear -> Screen 3 + second reviewer)
            | PEND (design fits; data or key facts pending: author request / not released) | EXCL (+ X-code) | LINK (X10) | SUPP
  role      record-level best role: P primary-eligible | S secondary | E exploratory (acute / R-3) | M miRNA stream
  cell      "role:TISSUE|Class:model or regimen|control|n_control|n_case|details[|species]"  (n = independent animals or pools)
            details may carry 'cohort=<label>': cells of records sharing a cohort label count as one study.
Cells are never pooled; each cell is one study's contrast in one species x tissue x class (protocol 5.1).
"""
import glob, importlib.util, os, re
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OUT = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
CONTACTS = HERE + "../../contacts/contact_log.tsv"
TODAY = "2026-10-29"
ROLE = {"P": "Primary-eligible", "S": "Secondary", "E": "Exploratory (acute / R-3)", "M": "miRNA stream", "": ""}
DEC = {"ELIG": "Eligible → Screen 3 (paper + files)", "UNC": "Unclear → Screen 3 + second reviewer", "PEND": "Pending (data / author)",
       "EXCL": "Excluded", "LINK": "Linked record (X10)", "SUPP": "Supporting only"}
TISSUE = {"HIP": "Hippocampus", "DG": "Dentate gyrus", "CA1": "CA1", "CA2": "CA2", "CTX": "Cortex (unspecified / hemicortex)", "FCX": "Frontal cortex",
          "PFC": "Prefrontal cortex", "mPFC": "Medial prefrontal cortex", "ACC": "Anterior cingulate cortex", "ENT": "Entorhinal cortex",
          "TCX": "Temporal cortex", "PCX": "Parietal cortex", "VCX": "Visual cortex", "SSCX": "Somatosensory cortex", "MCX": "Motor cortex",
          "OFC": "Orbitofrontal cortex", "INS": "Insular cortex", "NAc": "Nucleus accumbens", "STR": "Striatum (dorsal / CPu)", "VTA": "Ventral tegmental area",
          "SN": "Substantia nigra", "MB": "Midbrain", "AMY": "Amygdala", "MHb": "Medial habenula", "HAB": "Habenula", "IPN": "Interpeduncular nucleus",
          "HYP": "Hypothalamus", "PVN": "Paraventricular nucleus", "THAL": "Thalamus", "CB": "Cerebellum", "BS": "Brainstem", "LC": "Locus coeruleus",
          "OB": "Olfactory bulb", "CP": "Choroid plexus", "WB": "Whole brain / hemisphere", "FB": "Forebrain", "CC": "Corpus callosum",
          "SMN": "Supramammillary nucleus", "BV": "Brain vessels", "MEN": "Meninges", "RET": "Retina", "SVZ": "Subventricular zone",
          "PIN": "Pineal gland", "SEP": "Septum", "CTX+HIP": "Cortex + hippocampus", "HIP+CTX": "Cortex + hippocampus", "?": "Unverified"}
SHEETS = ["Screen2_Rodent", "Screen2_Cells", "Screen2_Summary"]

def load():
    D, B = {}, {}
    for f in sorted(glob.glob(HERE + "s2_*.py")):
        s = importlib.util.spec_from_file_location("m", f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
        dup = set(D) & set(m.D)
        assert not dup, (f, dup)
        D.update(m.D); B.update({k: os.path.basename(f)[:-3] for k in m.D})
    return D, B

def parse_cell(c, species):
    role, _, rest = c.partition(":")
    f = rest.split("|") + [""] * 7
    tis, cls, ctrl, nc, nx, det, sp = f[:7]
    tbase, _, sub = tis.partition("-")
    klass, _, model = cls.partition(":")
    num = lambda x: int(x) if re.fullmatch(r"\d+", x.strip()) else None
    coh = re.search(r"cohort=([^;|]+)", det)
    return {"Cell_role": ROLE[role], "Species": sp or species, "Tissue_code": tis, "Tissue": TISSUE.get(tbase, tbase) + (f" — {sub}" if sub else ""),
            "Class": klass, "Model / regimen": model, "Control": ctrl, "n_control": num(nc), "n_case": num(nx), "Details": det,
            "Cohort": coh.group(1).strip() if coh else ""}

def matrix(ok, keys):
    e = ok[ok.Screen2_decision == DEC["ELIG"]]
    a = ok.groupby(keys).agg(studies=("Study", "nunique"), cells=("Study", "size"), n_control=("n_control", "sum"), n_case=("n_case", "sum"))
    b = e.groupby(keys).agg(studies_eligible=("Study", "nunique"), n_control_eligible=("n_control", "sum"), n_case_eligible=("n_case", "sum"))
    return a.join(b).fillna(0).astype(int).reset_index()

if __name__ == "__main__":
    D, B = load()
    inv = pd.ExcelFile(OUT)
    nc = pd.read_excel(inv, "New_Candidates", dtype=str).fillna("")
    pc = pd.read_excel(inv, "Prior_Candidates", dtype=str).fillna("")
    pc = pc[~pc.Species.str.contains("Homo")]
    base = [{"Cand_ID": r.Cand_ID, "Record_ID": r.Record_ID, "Source": "Fresh search (step 2)", "Repository": r.Repository, "Group": r.Group,
             "Screen1": r.Screen1_decision, "Class_S1": r.Class, "Tissue_S1": r.Tissue_exact, "ND_tier": r.ND_tier, "Species": r.Organism}
            for _, r in nc.iterrows()]
    base += [{"Cand_ID": r.Cand_ID, "Record_ID": r.Record_ID, "Source": "Prior inventory v19 (step 1)", "Repository": "", "Group": "",
              "Screen1": r["Decision_v1.3"], "Class_S1": r["Class_v1.3"], "Tissue_S1": r.Tissue_exact, "ND_tier": r.ND_tier, "Species": r.Species}
             for _, r in pc.iterrows()]
    missing = [b["Record_ID"] for b in base if b["Record_ID"] not in D]
    assert not missing, f"{len(missing)} records without a Screen 2 decision, e.g. {missing[:10]}"
    extra = set(D) - {b["Record_ID"] for b in base}
    assert not extra, f"decisions for records outside the Screen 2 input: {sorted(extra)[:10]}"
    cmap = {}   # record ID -> Contact_IDs (contacts/contact_log.tsv)
    if os.path.exists(CONTACTS):
        for cid, st in pd.read_csv(CONTACTS, sep="\t", dtype=str).fillna("")[["Contact_ID", "Study (inventory ID)"]].itertuples(index=False):
            for rid in re.findall(r"(?:PMID:\d+|LIT:[\w-]+|[A-Z]{2,5}\d{5,})", st): cmap.setdefault(rid, []).append(cid)
    rows, cells = [], []
    for b in base:
        dec, code, role, cl, note = D[b["Record_ID"]]
        assert dec in DEC and (dec != "EXCL" or code), (b["Record_ID"], dec, code)
        sp = "Rattus norvegicus" if re.search(r"Rattus", b["Species"]) and not re.search(r"Mus", b["Species"]) else \
             "Mus musculus" if re.search(r"Mus", b["Species"]) and not re.search(r"Rattus", b["Species"]) else b["Species"]
        pcs = [parse_cell(c, sp) for c in cl]
        for p in pcs:
            cells.append({"Cand_ID": b["Cand_ID"], "Record_ID": b["Record_ID"], "Screen2_decision": DEC[dec], **p,
                          "Study": p["Cohort"] or b["Record_ID"], "ND_tier": b["ND_tier"] if p["Class"].startswith(("Nic", "Smoke")) else ""})
        rows.append({**b, "Screen2_decision": DEC[dec], "Screen2_code": code, "Role (record)": ROLE[role], "N_cells": len(pcs),
                     "Cells": "; ".join(f"{p['Tissue_code']} {p['Class']}:{p['Model / regimen']} vs {p['Control']} {p['n_control']}v{p['n_case']}" for p in pcs),
                     "Screen2_note": note, "Screen2_batch": B[b["Record_ID"]], "Contact_ID": ", ".join(cmap.get(b["Record_ID"], [])),
                     "Next_step": {"ELIG": "Screen 3: paper + files (counts/raw), independence, confounders", "UNC": "Screen 3 + second reviewer",
                                   "PEND": "Contact_Log / await release", "EXCL": "—", "LINK": "Counted under source record", "SUPP": "Evidence map only"}[dec]})
    R, C = pd.DataFrame(rows), pd.DataFrame(cells)
    # ---- summary: flow, exclusion codes, feasibility matrix (cells; studies = unique cohorts) ----
    flow = [("Input", "Records entering Screen 2 (fresh search)", int((R.Source == "Fresh search (step 2)").sum())),
            ("Input", "Records entering Screen 2 (prior inventory v19, rodent)", int((R.Source != "Fresh search (step 2)").sum()))]
    for d in ["ELIG", "UNC", "PEND", "SUPP", "LINK", "EXCL"]:
        flow.append(("Screen 2", DEC[d], int((R.Screen2_decision == DEC[d]).sum())))
    ex = R[R.Screen2_decision == DEC["EXCL"]].Screen2_code.value_counts()
    for k in sorted(ex.index, key=lambda x: int(re.sub(r"\D", "", x) or 0)):
        flow.append(("Screen 2", f"  {k}", int(ex[k])))
    for r in ["P", "S", "E", "M"]:
        flow.append(("Eligible records by best role", ROLE[r], int(((R.Screen2_decision == DEC["ELIG"]) & (R["Role (record)"] == ROLE[r])).sum())))
    flow.append(("Cells", "Cells defined (eligible + unclear + pending records)", int(C.Screen2_decision.isin([DEC["ELIG"], DEC["UNC"], DEC["PEND"]]).sum())))
    F = pd.DataFrame(flow, columns=["Stage", "Item", "n"])
    ok = C[C.Screen2_decision.isin([DEC["ELIG"], DEC["UNC"], DEC["PEND"]])].copy()
    M1 = matrix(ok, ["Species", "Class", "Cell_role"]).sort_values(["Species", "Class", "Cell_role"])
    M2 = matrix(ok, ["Cell_role", "Species", "Class", "Tissue"]).sort_values(["Cell_role", "Species", "Class", "studies"], ascending=[True, True, True, False])
    # ---- write ----
    wb = load_workbook(OUT)
    for s in SHEETS:
        if s in wb.sheetnames: del wb[s]
    wb.save(OUT)
    with pd.ExcelWriter(OUT, engine="openpyxl", mode="a", if_sheet_exists="overlay") as w:
        R.to_excel(w, sheet_name="Screen2_Rodent", index=False)
        C.to_excel(w, sheet_name="Screen2_Cells", index=False)
        F.to_excel(w, sheet_name="Screen2_Summary", index=False)
        r1 = len(F) + 3
        M1.to_excel(w, sheet_name="Screen2_Summary", index=False, startrow=r1); r2 = r1 + len(M1) + 3
        M2.to_excel(w, sheet_name="Screen2_Summary", index=False, startrow=r2)
    wb = load_workbook(OUT)
    # Search_Log: verification searches run during Screen 2 (ENCODE counterparts for single-condition 5xFAD records)
    sl = wb["Search_Log"]
    for r in range(sl.max_row, 1, -1):
        if str(sl.cell(r, 8).value or "").startswith("Screen 2 check"): sl.delete_rows(r)
    last = max(int(re.sub(r"\D", "", str(sl.cell(r, 1).value)) or 0) for r in range(2, sl.max_row + 1))
    for i, (stream, db, when, filt, cnt, q) in enumerate([
            ("S2_ENCODE_B6CASTF1_WT", "GEO (gds)", "2026-10-29 05:17 UTC", "gse", "262",
             '(B6CASTF1 OR "B6CASTF1/J") AND ("layer of hippocampus" OR "left cerebral cortex" OR "cerebral cortex") AND gse[ETYP]'),
            ("S2_ENCODE_B6J_WT", "GEO (gds)", "2026-10-29 05:17 UTC", "gse", "2",
             '"C57BL/6J" AND ("long read RNA-seq" OR "microRNA-seq" OR "total RNA-seq") AND ("layer of hippocampus" OR "left cerebral cortex" OR "cerebral cortex") AND gse[ETYP]'),
            ("S2_ENCODE_assay_titles", "GEO (gds)", "2026-10-29 05:17 UTC", "gse + Mus musculus", "100",
             '("long read RNA-seq from" OR "microRNA-seq from" OR "total RNA-seq from") AND ("layer of hippocampus" OR "cerebral cortex") AND "Mus musculus"[Organism] AND gse[ETYP]'),
            ("S2_ENCODE_portal_miRNA", "ENCODE portal (search API)", "2026-10-29 05:19 UTC", "type=Experiment; assay_title=microRNA-seq; donor strain B6CASTF1/J",
             "68 (none at 8–10 mo)", "https://www.encodeproject.org/search/?type=Experiment&assay_title=microRNA-seq&replicates.library.biosample.donor.strain_name=B6CASTF1%2FJ")], 1):
        sl.append([f"S-{last + i}", stream, db, when, filt, cnt, q, "Screen 2 check: matched WT counterparts for single-condition ENCODE 5xFAD records (s2_encode.py)"])
    dl = wb["Decision_Log"]
    have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
    n = dict(zip(F.Item, F.n))
    row = ("Screen 2", "Done (rodent arm)", TODAY,
           f"Sample metadata of {len(R)} rodent records ({n['Records entering Screen 2 (fresh search)']} fresh + {n['Records entering Screen 2 (prior inventory v19, rodent)']} v19): "
           f"{n[DEC['ELIG']]} eligible, {n[DEC['UNC']]} unclear, {n[DEC['PEND']]} pending, {n[DEC['SUPP']]} supporting, {n[DEC['LINK']]} linked, {n[DEC['EXCL']]} excluded; "
           f"{len(ok)} cells. Treatment-only designs within a model = X11; age-unmatched or cross-cohort controls = X6; background variants per D-22. "
           "Conventions: search/screen2/PROGRESS.md.")
    if row[0] in have:
        for j, v in enumerate(row, 1): dl.cell(have[row[0]], j).value = v
    else: dl.append(list(row))
    rd_ = wb["README"]
    line = ("Screen2_Rodent / Screen2_Cells / Screen2_Summary: Screen 2 (sample metadata, 2026-10-29) of all rodent candidates (fresh + v19). "
            "One row per record; one row per analysis cell (species × exact tissue × class; role P/S/E/M). Studies in the summary are counted by cohort "
            "(records sharing animals or a publication count once). n = independent animals or pools from repository metadata; Screen 3 verifies them.")
    old = next((rd_.cell(r, 1) for r in range(1, rd_.max_row + 1) if str(rd_.cell(r, 1).value or "").startswith("Screen2_Rodent / Screen2_Cells")), None)
    if old is not None: old.value = line
    else: rd_.append([line])
    fill = {"Primary-eligible": "E2F0D9", "Secondary": "DDEBF7", "Exploratory (acute / R-3)": "FFF2CC", "miRNA stream": "EDE2F6"}
    for name in SHEETS:
        ws = wb[name]; ws.freeze_panes = "C2" if name != "Screen2_Summary" else "A2"
        if name != "Screen2_Summary": ws.auto_filter.ref = ws.dimensions
        for c in ws[1]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
        for col in ws.columns:
            L = max(len(str(c.value or "")) for c in col[:300])
            ws.column_dimensions[get_column_letter(col[0].column)].width = min(max(10, L * 0.9), 70)
        if name != "Screen2_Summary":
            hdr = [c.value for c in ws[1]]
            rc = hdr.index("Role (record)" if name == "Screen2_Rodent" else "Cell_role") + 1
            for r in range(2, ws.max_row + 1):
                v = ws.cell(r, rc).value
                if v in fill:
                    for c in range(1, min(ws.max_column, 6) + 1): ws.cell(r, c).fill = PatternFill("solid", fgColor=fill[v])
    ss = wb["Screen2_Summary"]
    for r in (r1 + 1, r2 + 1):
        for c in ss[r]: c.font = Font(bold=True)
    order = ["README", "Prior_Candidates", "New_Candidates", "Screen1_Summary"] + SHEETS
    wb._sheets = [wb[s] for s in order] + [ws for ws in wb._sheets if ws.title not in order]
    wb.save(OUT)
    print(F.to_string(index=False)); print(M1.to_string(index=False)); print(len(C), "cells")
