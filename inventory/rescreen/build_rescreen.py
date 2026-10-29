"""Re-screen of inventory v19 (227 records) under protocol v1.3 -> sheets in ND-AD_Inventory_v1.xlsx."""
import glob, importlib.util, re, pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter

D = {}
for f in sorted(glob.glob("decisions_b*.py")):
    s = importlib.util.spec_from_file_location("m", f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); D.update(m.D)
V19 = "/home/user/ad-stz-nc/inventory/M2a_Dataset_Inventory_19.xlsx"
old = pd.read_excel(V19, sheet_name="Candidate_Datasets", dtype=str).fillna("")
contacts = pd.read_excel(V19, sheet_name="Contact_Log", dtype=str).fillna("")
tri = pd.read_csv("../../search/2026-10-28_scoping/rodent_triage.tsv", sep="\t", dtype=str).fillna("")
found = dict(zip(tri.GSE, tri.stream))

def role(dec, cls, tis, tier):
    if dec not in ("CAND", "CAND-P", "UNC", "MIR"): return ""
    if cls.startswith("HUMAN"): return "Human arm — " + ("S1 specificity" if "S1" in cls else "smoking (brain)")
    if dec == "MIR": return "miRNA stream"
    if "acute" in cls.lower() or tier.startswith("R-3"): return "Exploratory (acute / R-3)"
    if "background" in cls or re.search(r"sorted|TRAP|snRNA|neurons|microvessel", tis, re.I): return "Secondary"
    return "Primary-eligible"
OVERRIDE_ROLE = {6: "Secondary"}   # snRNA AD-model study (pseudobulk)
NEXT = {"CAND": "Screen 2: verify sample metadata, independence and files", "CAND-P": "Await author reply / verify data access (Contact_Log)",
        "UNC": "Screen 2 + second reviewer", "MIR": "miRNA stream: Screen 2", "SUPP": "Evidence map only (no DE)", "EXCL": "—", "LINK": "—"}
LABEL = {"CAND": "Candidate", "CAND-P": "Candidate — pending data/design", "UNC": "Unclear", "MIR": "Candidate — miRNA stream",
         "SUPP": "Supporting only", "EXCL": "Excluded", "LINK": "Linked record"}

rows = []
for i, r in old.iterrows():
    dec, code, cls, tis, tier, note = D[i]
    gse = re.match(r"(GSE\d+)", r.GSE_ID)
    rl = OVERRIDE_ROLE.get(i, role(dec, cls, tis, tier))
    rows.append({"v19_row": i, "Record_ID": r.GSE_ID, "Species": r.Species, "Exposure (v19)": r.Exposure, "Tissue (v19)": r.Tissue, "Assay": r.Assay,
                 "N_Control (v19)": r.N_Control, "N_Exposed (v19)": r.N_Exposed, "Data_Availability (v19)": r.Data_Availability,
                 "v19_Layer": r.Layer, "v19_Eligibility": r.Eligibility_Status, "Decision_v1.3": LABEL[dec], "Code": code,
                 "Class_v1.3": cls, "Tissue_exact": tis, "ND_tier": tier, "Role": rl, "Rescreen_note": note,
                 "Contact_Log_Ref": r.Contact_Log_Ref, "Found_by_new_search": found.get(gse.group(1), "") if gse else "",
                 "Next_step": NEXT[dec], "_dec": dec})
R = pd.DataFrame(rows)
C = R[R._dec.isin(["CAND", "CAND-P", "UNC", "MIR"])].copy()
order = {"Primary-eligible": 0, "Secondary": 1, "Exploratory (acute / R-3)": 2, "miRNA stream": 3, "Human arm — smoking (brain)": 4, "Human arm — S1 specificity": 5}
C["_o"] = C.Role.map(order); C["_ad"] = ~C["Class_v1.3"].str.contains("STZ|AD model|Aβ")
C = C.sort_values(["_ad", "_o", "Class_v1.3", "Record_ID"])
C.insert(0, "Cand_ID", [f"PC-{k+1:03d}" for k in range(len(C))])
C = C[["Cand_ID", "Record_ID", "Species", "Class_v1.3", "Tissue_exact", "ND_tier", "Role", "Decision_v1.3", "Assay",
       "N_Control (v19)", "N_Exposed (v19)", "Data_Availability (v19)", "Contact_Log_Ref", "Rescreen_note", "Found_by_new_search", "Next_step"]]
R = R.drop(columns="_dec")

summ = (R.groupby(["Decision_v1.3", "Code"]).size().reset_index(name="n"))
codes = pd.DataFrame([
 ("Candidate", "Design fits protocol v1.3 and public sample-level data appear available -> Screen 2"),
 ("Candidate — pending data/design", "Design fits but data access or key design facts pending (author request or verification)"),
 ("Unclear", "Cannot decide from current record -> Screen 2 + second reviewer"),
 ("Candidate — miRNA stream", "Small-RNA/miRNA data for the miRNA layer (protocol 9.12)"),
 ("Supporting only", "Targeted assays, proteomics or methylation: evidence map / target-level support; no DE (protocol 6.1, 6.3)"),
 ("Excluded", "Out of scope; reason code X1–X13"),
 ("Linked record", "SuperSeries parent or re-analysis; counted under source record"),
 ("Role: Primary-eligible", "May enter a primary rodent signature (each species × tissue × class cell separately)"),
 ("Role: Secondary", "Own cell only: non-WT/non-AD background (D-22), sorted/TRAP/single-cell, isolated microvessels"),
 ("Role: Exploratory (acute / R-3)", "Acute class or ND_tier R-3 (protocol 4.2, D-19)")], columns=["term", "meaning"])
dlog = pd.DataFrame([
 ("D-19", "Accepted (protocol v1.3)", "2026-10-28", "ND_tier labels H-1..H-3 / R-1..R-3; 'dependence' claimed only from H-1/R-1."),
 ("D-20", "Accepted (researcher, 2026-10-28); protocol v1.4", "2026-10-28", "Mixtures: nicotine-containing vapour = nicotine (route tag 'vapour'); tobacco smoke in rodents = separate secondary class 'smoke'; nicotine-free vapour = excluded (X2)."),
 ("D-21", "Accepted (researcher, 2026-10-28); protocol v1.4", "2026-10-28", "Aβ-injection models (ICV or intrahippocampal Aβ oligomers) = their own AD-model class 'Aβ injection', analysed in a separate cell. Applied to v19 rows 212, 214 (now Candidate)."),
 ("D-22", "Accepted (researcher, 2026-10-28); protocol v1.4", "2026-10-28", "Nicotine or ICV-STZ inside a non-WT or non-AD disease background (APP/PS1, HIV-1Tg, MAVS-KO, 6-OHDA, MPTP, D-galactose) = secondary cell only; never pooled into a primary signature (extends protocol 4.2)."),
 ("Rescreen", "Done", "2026-10-28", "All 227 v19 records re-screened under protocol v1.3 at record level (Screen 1 equivalent, reusing v19 verification). Old exclusions for 'non-hippocampal tissue', 'not ICV-STZ (Aβ/transgenic)' and 'human observational' were re-opened.")],
 columns=["Decision", "Status", "Date", "Text"])

out = "/home/user/ad-stz-nc/inventory/ND-AD_Inventory_v1.xlsx"
wb = load_workbook(out)
for s in ["Prior_v19_Rescreen", "Prior_Candidates", "Decision_Log", "Decision_Terms", "Rescreen_Summary", "Contact_Log_v19"]:
    if s in wb.sheetnames: del wb[s]
wb.save(out)
with pd.ExcelWriter(out, engine="openpyxl", mode="a") as w:
    C.to_excel(w, sheet_name="Prior_Candidates", index=False); R.to_excel(w, sheet_name="Prior_v19_Rescreen", index=False)
    summ.to_excel(w, sheet_name="Rescreen_Summary", index=False); dlog.to_excel(w, sheet_name="Decision_Log", index=False)
    codes.to_excel(w, sheet_name="Decision_Terms", index=False); contacts.to_excel(w, sheet_name="Contact_Log_v19", index=False)
wb = load_workbook(out)
xc = wb["Exclusion_Codes"]
have = {xc.cell(r, 1).value for r in range(1, xc.max_row + 1)}
for code, m, n in [("X12", "Molecule/assay out of scope (protein IHC, behaviour, microbiome, tracing, tsRNA)", "Protocol 6.1"), ("X13", "Review / no primary data", "")]:
    if code not in have: xc.append([code, m, n])
fill = {"Primary-eligible": "E2F0D9", "Secondary": "DDEBF7", "Exploratory (acute / R-3)": "FFF2CC", "miRNA stream": "EDE2F6",
        "Human arm — smoking (brain)": "FCE4D6", "Human arm — S1 specificity": "FCE4D6"}
for name in ["Prior_Candidates", "Prior_v19_Rescreen", "Rescreen_Summary", "Decision_Log", "Decision_Terms", "Contact_Log_v19"]:
    ws = wb[name]; ws.freeze_panes = "C2"; ws.auto_filter.ref = ws.dimensions
    hdr = [c.value for c in ws[1]]
    for c in ws[1]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
    for j, h in enumerate(hdr, 1):
        wdt = 16
        if h in ("Rescreen_note", "Text", "meaning", "Exposure (v19)"): wdt = 70
        elif h in ("Class_v1.3", "Tissue_exact", "Data_Availability (v19)", "Assay", "Tissue (v19)", "Next_step", "v19_Eligibility"): wdt = 34
        ws.column_dimensions[get_column_letter(j)].width = wdt
    if "Role" in hdr:
        k = hdr.index("Role") + 1
        for r in range(2, ws.max_row + 1):
            v = ws.cell(r, k).value
            if v in fill:
                for c in ws[r][:6]: c.fill = PatternFill("solid", fgColor=fill[v])
order = ["README", "Prior_Candidates", "Prior_v19_Rescreen", "Rescreen_Summary", "Decision_Log", "Decision_Terms", "Exclusion_Codes", "Contact_Log_v19", "Search_Log", "Rodent_Screening"]
wb._sheets = [wb[s] for s in order] + [ws for ws in wb._sheets if ws.title not in order]   # keep later-stage sheets
rd = wb["README"]
_have = {rd.cell(r, 1).value for r in range(1, rd.max_row + 1)}
for _line in ["Prior_Candidates / Prior_v19_Rescreen: step 1 (2026-10-28) — all 227 records of the previous inventory (v19) re-screened under protocol v1.3 (+ D-20–D-22, v1.4); candidates listed separately.",
              "Rodent_Screening (fresh search) is step 2: records already in v19 are flagged and will not be screened again."]:
    if _line not in _have: rd.append([_line])
wb.save(out)
print("candidates:", len(C)); print(C.Role.value_counts().to_string()); print(R["Decision_v1.3"].value_counts().to_string())
