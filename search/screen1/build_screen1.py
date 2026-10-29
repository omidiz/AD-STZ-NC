"""Screen 1 (title/summary) of the fresh rodent search — GEO and other repositories — -> sheets in ND-AD_Inventory_v1.xlsx."""
import csv, glob, importlib.util, json, os, re, pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
S = HERE + "../2026-10-28_scoping/"
OUT = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
TODAY = "2026-10-28"

def load(files):
    D, B = {}, {}
    for f in files:
        s = importlib.util.spec_from_file_location("m", f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
        D.update(m.D); B.update({k: os.path.basename(f)[:-3] for k in m.D})
    return D, B
files = sorted(glob.glob(HERE + "s1_*.py"))
D, BATCH = load([f for f in files if "nongeo" not in f])          # GEO records (GSE keys)
ND, NBATCH = load([f for f in files if "nongeo" in f])            # other repositories
tri = pd.read_csv(S + "rodent_triage.tsv", sep="\t", dtype=str).fillna("")
prior = pd.read_excel(OUT, sheet_name="Prior_v19_Rescreen", dtype=str).fillna("")
GEO_SET = set(tri.GSE)

# step-1 decisions of v19 records, by GSE and by PMID
P = {}
for _, r in prior.iterrows():
    for k in re.findall(r"GSE\d+", r.Record_ID) + ["PMID:" + p for p in re.findall(r"PMID:(\d+)", r.Record_ID)]:
        P.setdefault(k, []).append(f"{r['Decision_v1.3']}{' ' + r.Code if r.Code else ''}{' — ' + r.Role if r.Role else ''} [{r.Record_ID}]")

LABEL = {"INC": "Include → Screen 2", "UNC": "Unclear → Screen 2", "MIR": "miRNA stream → Screen 2", "SUPP": "Supporting only",
         "LINK": "Linked record (SuperSeries / copy)", "EXCL": "Excluded"}
NEXT = {"INC": "Screen 2: sample metadata, independence, files", "UNC": "Screen 2 + second reviewer",
        "MIR": "miRNA stream: Screen 2", "SUPP": "Evidence map only (no DE)", "LINK": "SuperSeries / copy check", "EXCL": "—"}
SEC = r"secondary|sorted|TRAP|RiboTag|snRNA|scRNA|single-cell|spatial|multiome|choroid|pineal|vessel|microglia|astrocyte|oligodendrocyte|neurons|T cells|myeloid|macrophage|immune cells|Patch-seq"

def role(dec, cls, tis, tier, note):
    if dec not in ("INC", "UNC", "MIR"): return ""
    if dec == "MIR": return "miRNA stream"
    if tier.startswith("R-3") or "acute" in cls.lower(): return "Exploratory (acute / R-3)"
    if cls.startswith("Smoke") or re.search(SEC, tis + " " + note, re.I): return "Secondary"
    return "Primary-eligible"

# ---------------- GEO (Rodent_Screening) ----------------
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
assert set(D) == set(R.loc[R._dec != "V19", "GSE"]), "GEO decision files and triage table disagree"

# ---------------- other repositories (NonGEO_Screening) ----------------
def rd(f): return pd.read_csv(S + f, sep="\t", dtype=str).fillna("")
def regeo(dedup, gse):
    hit = [g for g in gse.split(";") if g and g in GEO_SET]
    return f"dup: GEO search ({','.join(hit)})" if hit else dedup
src = []
for f, repo in [("SRA_rodent_projects.tsv", "SRA (INSDC: NCBI/ENA/DDBJ)"), ("BP_rodent_projects.tsv", "BioProject supplement (INSDC)")]:
    t = rd(f)
    for _, r in t.iterrows():
        src.append({"Record_ID": r.bioproject, "Repository": repo, "Stream": r.streams, "Title": r.title, "Description": r.description,
                    "Organism": r.organisms, "Data_type": r.strategies, "N": r.n_experiments, "Links": ";".join(x for x in [r.linked_GSE, r.pubmed and "PMID:" + r.pubmed, r.sra_studies] if x),
                    "Dedup": regeo(r.dedup, r.linked_GSE)})
for _, r in rd("AE_rodent_studies.tsv").iterrows():
    src.append({"Record_ID": r.accession, "Repository": "ArrayExpress", "Stream": r.streams, "Title": r.title, "Description": r.description, "Organism": r.organisms,
                "Data_type": r.study_type, "N": r.n_files, "Links": r.links, "Dedup": r.dedup})
for _, r in rd("GSA_rodent_projects.tsv").iterrows():
    src.append({"Record_ID": r.bioproject, "Repository": "GSA (CNCB-NGDC)", "Stream": r.streams, "Title": r.title, "Description": r.description, "Organism": r.species,
                "Data_type": r.data_type, "N": r.n_samples, "Links": r.gsa, "Dedup": r.dedup})
for _, r in rd("CNGB_projects.tsv").iterrows():
    src.append({"Record_ID": r.accession, "Repository": "CNGBdb", "Stream": r.streams, "Title": r.title, "Description": "", "Organism": "",
                "Data_type": r.data_type, "N": "", "Links": r.other_acc, "Dedup": ""})
for _, r in rd("EA_rodent_hits.tsv").iterrows():
    src.append({"Record_ID": r.accession, "Repository": "Expression Atlas", "Stream": "EA_catalogue_filter", "Title": r.description, "Description": "", "Organism": r.species,
                "Data_type": r.experiment_type, "N": "", "Links": "", "Dedup": r.dedup})
NG = pd.DataFrame(src)
out = []
for _, r in NG.iterrows():
    k = r.Record_ID
    if r.Dedup.startswith("dup"):
        prev = ND.get(k)
        out.append({**r, "Screen1_decision": "Duplicate — " + r.Dedup[5:], "Screen1_code": "", "Class": "", "Tissue_exact": "", "ND_tier": "",
                    "Role (provisional)": "", "Screen1_note": ("earlier Screen 1: " + LABEL[prev[0]] + " — " + prev[5]) if prev else "", "Next_step": "See linked record",
                    "Screen1_batch": NBATCH.get(k, ""), "_dec": "DUP"})
        continue
    dec, code, cls, tis, tier, note = ND[k]
    out.append({**r, "Screen1_decision": LABEL[dec], "Screen1_code": code, "Class": cls, "Tissue_exact": tis, "ND_tier": tier,
                "Role (provisional)": role(dec, cls, tis, tier, note), "Screen1_note": note, "Next_step": NEXT[dec], "Screen1_batch": NBATCH[k], "_dec": dec})
NGR = pd.DataFrame(out)
missing = set(NGR.loc[NGR._dec != "DUP", "Record_ID"]) - set(ND)
assert not missing, missing

# ---------------- candidates (all repositories) ----------------
def group(c):
    if re.match(r"(Nicotine|Smoke)", c): return "1 Nicotine / smoke"
    if "ICV-STZ" in c: return "2 ICV-STZ"
    if "Aβ injection" in c: return "3 Aβ injection (D-21)"
    if "seeding" in c: return "4 Tau seeding (D-23)"
    if re.search(r"tau", c, re.I) and not re.search(r"amyloid|combined", c, re.I): return "6 Tau"
    if re.search(r"combined", c, re.I): return "7 Combined"
    if re.search(r"amyloid|APP|5xFAD", c, re.I): return "5 Amyloid"
    return "8 Other / to verify"
g1 = R[R._dec.isin(["INC", "MIR", "UNC"])].rename(columns={"GSE": "Record_ID", "taxon": "Organism", "type": "Data_type", "n_samples": "N", "title": "Title"})
g1["Repository"] = "GEO"
g2 = NGR[NGR._dec.isin(["INC", "MIR", "UNC"])].copy()
C = pd.concat([g1, g2], ignore_index=True).fillna("")
C["Group"] = C.Class.map(group)
C["_d"] = C._dec.map({"INC": 0, "MIR": 1, "UNC": 2})
C["_r"] = C["Role (provisional)"].map({"Primary-eligible": 0, "Secondary": 1, "Exploratory (acute / R-3)": 2, "miRNA stream": 3})
C = C.sort_values(["Group", "_d", "_r", "Repository", "Record_ID"])
# Cand_IDs are stable: records already in New_Candidates keep their ID; records added later (search completion, 2026-10-29) get the next numbers.
try:
    old = pd.read_excel(OUT, sheet_name="New_Candidates", dtype=str).fillna("")
    keep = dict(zip(old.Record_ID, old.Cand_ID))
except Exception:
    keep = {}
nxt = max([int(v[3:]) for v in keep.values() if re.fullmatch(r"NC-\d+", v)] or [0])
ids = []
for rid in C.Record_ID:
    if rid in keep: ids.append(keep[rid])
    else: nxt += 1; ids.append(f"NC-{nxt:03d}")
C.insert(0, "Cand_ID", ids)
C = C[["Cand_ID", "Record_ID", "Repository", "Group", "Screen1_decision", "Role (provisional)", "Class", "Tissue_exact", "ND_tier", "Organism",
       "Data_type", "N", "Title", "Screen1_note", "Next_step"]]

# ---------------- PRISMA-style flow ----------------
geo_rows = 0; per_stream = {}
for f in glob.glob(S + "*.tsv"):
    b = os.path.basename(f)
    if b.startswith(("SRA_", "BP_", "AE_", "GSA_", "CNGB_", "EA_", "PM_rodent_bioprojects", "rodent_triage")): continue
    t = pd.read_csv(f, sep="\t", dtype=str)
    if "GSE" in t.columns and "stream" in t.columns:
        per_stream[b[:-4]] = len(t); geo_rows += len(t)
gu = pd.concat([pd.read_csv(S + b + ".tsv", sep="\t", dtype=str) for b in per_stream]).fillna("")
n_geo_u = gu.GSE.nunique(); n_geo_rod = len(tri)
dec = R._dec.value_counts(); ndec = NGR._dec.value_counts()
flow = [("Identification", "GEO: records identified (all GEO strings, PubMed→GEO and literature-linked GEO)", geo_rows),
        ("Identification", "GEO: duplicates across strings removed", geo_rows - n_geo_u),
        ("Identification", "GEO: non-rodent taxa removed", n_geo_u - n_geo_rod),
        ("Identification", "GEO: unique rodent series", n_geo_rod),
        ("Identification", "GEO: already in previous inventory v19 (step-1 decision applies)", int(dec.get("V19", 0))),
        ("Identification", "Other repositories: rodent records after source filters (see table below)", len(NGR)),
        ("Identification", "Other repositories: duplicates of GEO, v19 or another repository", int(ndec.get("DUP", 0))),
        ("Identification", "SuperSeries / cross-repository copies flagged at screening (X10)", int(dec.get("LINK", 0) + ndec.get("LINK", 0)))]
scr = int(len(D) - dec.get("LINK", 0) + len(NGR) - ndec.get("DUP", 0) - ndec.get("LINK", 0))
flow.append(("Screening", "Records screened (title/summary)", scr))
ex = pd.concat([R[R._dec == "EXCL"].Screen1_code, NGR[NGR._dec == "EXCL"].Screen1_code])
flow.append(("Screening", "Excluded at Screen 1", len(ex)))
for code, n in ex.value_counts().sort_index(key=lambda s: s.str[1:].astype(int)).items():
    flow.append(("Screening", f"  {code}", int(n)))
tot = lambda k: int(dec.get(k, 0) + ndec.get(k, 0))
flow += [("Screening", "Supporting only (targeted panels; evidence map, no DE)", tot("SUPP")),
         ("Eligibility", "To Screen 2: Include", tot("INC")), ("Eligibility", "To Screen 2: Unclear (+ second reviewer)", tot("UNC")),
         ("Eligibility", "To Screen 2: miRNA stream", tot("MIR")), ("Eligibility", "Total to Screen 2", tot("INC") + tot("UNC") + tot("MIR"))]
F = pd.DataFrame(flow, columns=["Stage", "Item", "n"])
allr = pd.concat([R.assign(Repository="GEO")[["Repository", "_dec"]], NGR[["Repository", "_dec"]]])
byrepo = allr.groupby(["Repository", "_dec"]).size().unstack(fill_value=0)
byrepo = byrepo.rename(columns={"V19": "in v19", "DUP": "duplicate", "LINK": "linked (X10)", "EXCL": "excluded", "SUPP": "supporting", "INC": "include", "UNC": "unclear", "MIR": "miRNA"}).reset_index()
G = C.groupby(["Group", "Screen1_decision"]).size().unstack(fill_value=0).reset_index()
roles = C.groupby(["Role (provisional)", "Screen1_decision"]).size().unstack(fill_value=0).reset_index()

# ---------------- Search_Log rows for the new strings ----------------
slog = []
gc = pd.read_csv(S + "geo_counts.csv", dtype=str)
def geo_row(sid, stream, purpose):
    g = gc[gc.stream == stream].iloc[0]; slog.append([sid, stream, g.database, g.date_run, g.filters, g["count"], g.query, purpose])
geo_row("S-13", "E3_rodent_Abeta_injection", "rodent: Aβ-injection class (D-21)")
geo_row("S-14", "F2_rodent_smoke_vapour", "rodent: smoke / vapour (D-20)")
for i, (stream, purpose) in enumerate([("E4_rodent_AD_model_names", "recall supplement: model names, no brain clause"),
                                       ("H3_ncRNA_rodent_AD_model_names", "recall supplement: ncRNA, model names"),
                                       ("F3_rodent_nicotine_any_tissue", "recall supplement: nicotine, no brain clause"),
                                       ("H4_ncRNA_rodent_nicotine_any_tissue", "recall supplement: ncRNA, nicotine"),
                                       ("F4_rodent_smoke_any_tissue", "recall supplement: smoke/vapour, no brain clause")]):
    geo_row(f"S-{15 + i}", stream, purpose)
n = 20
for f, purpose in [("pm_counts.csv", "literature route: PubMed → BioProject (→ GEO)"), ("sra_counts.csv", "other repository: SRA/ENA/DDBJ (non-GEO)"),
                   ("bp_counts.csv", "other repository: BioProject text supplement"), ("ae_counts.csv", "other repository: ArrayExpress (non-GEO)"),
                   ("gsa_counts.csv", "other repository: CNCB-NGDC GSA (native PRJCA)"), ("cngb_counts.csv", "other repository: CNGBdb (native CNP)"),
                   ("omicsdi_counts.csv", "meta-index check (no new transcriptomic sources)")]:
    for _, r in pd.read_csv(S + f, dtype=str).fillna("").iterrows():
        slog.append([f"S-{n}", r.stream, r.database, r.date_run, r.filters, r["count"], r.query, purpose]); n += 1
slog.append([f"S-{n}", "EA_catalogue_filter", "Expression Atlas (experiments JSON)", TODAY, "rodent species + keyword regex on description",
             str(len(rd("EA_rodent_hits.tsv"))), "nicotin|tobacco|cigarette|smok|vap…|alzheimer|APP/PS1|5xFAD|3xTg|Tg2576|P301|PS19|rTg4510|tauopath|tau|amyloid|abeta|streptozotocin",
             "other repository: Expression Atlas (curated from GEO/ArrayExpress)"]); n += 1
# S-74 (Europe PMC) failed with HTTP 503 on 2026-10-28; re-run on 2026-10-29 (search completion). The first query keeps S-74; the other
# queries and the SuperSeries check get the next free numbers after the later-stage rows (see 'extra' below), so earlier IDs stay stable.
EPMC_PURPOSE = "literature route (re-run 2026-10-29): accession mentions in topical papers; new rodent records screened in s1_sup_epmc.py / s1_nongeo_epmc.py"
ep = pd.read_csv(S + "epmc_counts.csv", dtype=str).fillna("")
extra = []
for k, (_, r) in enumerate(ep.iterrows()):
    row = [r.stream, r.database, r.date_run, r.filters, r["count"], r.query, EPMC_PURPOSE]
    if k == 0: slog.append([f"S-{n}"] + row); n += 1
    else: extra.append(row)
for stream, purpose in [("E5_rodent_tau_seeding", "class recall check: tau seeding (D-23), no brain clause"),
                        ("H5_ncRNA_rodent_tau_seeding", "class recall check: tau seeding (D-23), ncRNA")]:
    geo_row(f"S-{n}", stream, purpose); n += 1
ssn = len(pd.read_csv(S + "SS_subseries_check.tsv", sep="\t", dtype=str))
extra.append(["SS_subseries_check", "GEO (series headers, acc.cgi brief text)", "2026-10-29", "all 1,933 GSE of the rodent inventory + 32 parent SuperSeries outside it",
              str(ssn), "!Series_relation = SuperSeries of / SubSeries of", "search completion: SubSeries never screened (children of inventory SuperSeries, or siblings via a parent); s1_sup_ss.py"])

# ---------------- write ----------------
R = R.drop(columns="_dec"); NGR = NGR.drop(columns="_dec")
wb = load_workbook(OUT)
for s in ["Rodent_Screening", "NonGEO_Screening", "New_Candidates", "Screen1_Summary"]:
    if s in wb.sheetnames: del wb[s]
wb.save(OUT)
with pd.ExcelWriter(OUT, engine="openpyxl", mode="a", if_sheet_exists="overlay") as w:
    C.to_excel(w, sheet_name="New_Candidates", index=False)
    F.to_excel(w, sheet_name="Screen1_Summary", index=False)
    r0 = len(F) + 2
    byrepo.to_excel(w, sheet_name="Screen1_Summary", index=False, startrow=r0); r1 = r0 + len(byrepo) + 3
    G.to_excel(w, sheet_name="Screen1_Summary", index=False, startrow=r1); r2 = r1 + len(G) + 3
    roles.to_excel(w, sheet_name="Screen1_Summary", index=False, startrow=r2)
    R.to_excel(w, sheet_name="Rodent_Screening", index=False)
    NGR.to_excel(w, sheet_name="NonGEO_Screening", index=False)

wb = load_workbook(OUT)
sl = wb["Search_Log"]
keep = [list(r) for r in sl.iter_rows(min_row=2, max_row=13, values_only=True)]      # S-01 … S-12 as logged before
later = [list(r) for r in sl.iter_rows(min_row=14, values_only=True) if str(r[7] or "").startswith("Screen 2 check")]   # rows added by later stages
later = [r for r in later if r[1] not in {e[0] for e in extra}]
sl.delete_rows(2, sl.max_row)
rows_ = keep + slog + later
top = max(int(str(r[0]).split("-")[1]) for r in rows_ if str(r[0]).startswith("S-"))
for k, e in enumerate(extra, 1): rows_.append([f"S-{top + k}"] + e)
for row in rows_: sl.append(row)
dl = wb["Decision_Log"]
have = {dl.cell(r, 1).value: r for r in range(1, dl.max_row + 1)}
if "D-23 (proposed)" in have: have["D-23"] = have.pop("D-23 (proposed)")
for row in [("Screen 1", "Done", TODAY, f"Fresh rodent search: GEO ({len(D)} new records; {int(dec.get('V19', 0))} v19 records carry their step-1 decision) and other repositories ({len(ND)} records). Conventions: search/screen1/PROGRESS.md."),
            ("D-23", "Accepted (researcher, 2026-10-28); protocol v1.5", TODAY, "Tau-seeding injection (human AD-brain tau / sarkosyl-insoluble extract or synthetic tau fibrils, intracerebral, into WT rodents) = its own AD-model class 'tau seeding', analysed in a separate cell (like D-21); comparator = control-brain extract, monomer/PBS or sham. Seeding inside a tau-transgenic line = tau class within that line. Records: GSE169686, GSE294261, GSE294331, GSE283155 (fibril arm), GSE169478 (verify). Class recall strings E5/H5 run: 4 new series, all excluded."),
            ("Search amendment", "Done (logged)", TODAY, "Recall supplements added before screening was complete: GEO strings E4/H3/F3/H4/F4 (model names; no brain clause) after an Expression Atlas cross-check found GSE75431 missing; GSA re-run after a paging error (API pages by 'start'); other repositories searched (SRA/ENA/DDBJ, BioProject, ArrayExpress, GSA, CNGBdb, Expression Atlas, OmicsDI). Europe PMC unavailable (HTTP 503) on 2026-10-28; re-run on 2026-10-29 (see Search completion)."),
            ("Search completion", "Done (rodent arm)", "2026-10-29", "GEO SuperSeries expansion check (headers of all 1,933 inventory GSE + 32 parents): 205 SubSeries never screened, 1 to Screen 2 (GSE278067). Europe PMC accession mining re-run (4 queries, 3,681 articles; S-74, S-81 to S-83): 1,120 new rodent GEO series and 80 rodent ArrayExpress/BioProject records screened, 4 to Screen 2 (E-MTAB-2067, GSE121729, GSE174321, GSE224398); human and other-species series left to the human streams. All 5 passed Screens 2-3 (s2_29.py, s3_g3_13.py). Search_Log S-81 to S-84.")]:
    if row[0] in have:
        for j, v in enumerate(row, 1): dl.cell(have[row[0]], j).value = v
    else: dl.append(list(row))
xc = wb["Exclusion_Codes"]
for r in range(1, xc.max_row + 1):
    if xc.cell(r, 1).value == "X12": xc.cell(r, 2).value = "Molecule/assay out of scope (protein IHC, behaviour, microbiome, tracing, tsRNA/tRF, circRNA-only, m6A/ac4C-only, Hi-C, ChIP/ATAC-only)"
fill = {"Primary-eligible": "E2F0D9", "Secondary": "DDEBF7", "Exploratory (acute / R-3)": "FFF2CC", "miRNA stream": "EDE2F6"}
for name in ["New_Candidates", "Screen1_Summary", "Rodent_Screening", "NonGEO_Screening", "Search_Log", "Decision_Log"]:
    ws = wb[name]; ws.freeze_panes = "C2" if name != "Screen1_Summary" else "A2"
    if name != "Screen1_Summary": ws.auto_filter.ref = ws.dimensions
    hdr = [c.value for c in ws[1]]
    for c in ws[1]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
    for j, h in enumerate(hdr, 1):
        wdt = 16
        if h in ("title", "Title", "Screen1_note", "Item", "Text", "query", "Description"): wdt = 70
        elif h in ("summary",): wdt = 40
        elif h in ("Class", "Tissue_exact", "Next_step", "Group", "Screen1_decision", "Role (provisional)", "old_inventory_v19", "Repository", "Dedup"): wdt = 30
        ws.column_dimensions[get_column_letter(j)].width = wdt
    if "Role (provisional)" in hdr:
        k = hdr.index("Role (provisional)") + 1
        for r in range(2, ws.max_row + 1):
            v = ws.cell(r, k).value
            if v in fill:
                for c in ws[r][:4]: c.fill = PatternFill("solid", fgColor=fill[v])
ss = wb["Screen1_Summary"]
for r in (r0 + 1, r1 + 1, r2 + 1):
    for c in ss[r]: c.font = Font(bold=True)
order = ["README", "Prior_Candidates", "New_Candidates", "Screen1_Summary", "Prior_v19_Rescreen", "Rescreen_Summary", "Decision_Log",
         "Decision_Terms", "Exclusion_Codes", "Contact_Log_v19", "Search_Log", "Rodent_Screening", "NonGEO_Screening"]
wb._sheets = [wb[s] for s in order] + [ws for ws in wb._sheets if ws.title not in order]   # keep later-stage sheets (Screen 2 …)
rd_ = wb["README"]
have = {rd_.cell(r, 1).value for r in range(1, rd_.max_row + 1)}
old_line = next((rd_.cell(r, 1) for r in range(1, rd_.max_row + 1) if str(rd_.cell(r, 1).value or "").startswith("New_Candidates / Screen1_Summary / Rodent_Screening")), None)
line = ("New_Candidates / Screen1_Summary / Rodent_Screening / NonGEO_Screening: step 2 (2026-10-28) — fresh rodent search in GEO and in SRA/ENA/DDBJ, "
        "BioProject, ArrayExpress, GSA, CNGBdb and Expression Atlas; Screen 1 (title/summary). 'Include' and 'Unclear' both go to Screen 2 (sample metadata). "
        "Role is provisional until Screen 2. Duplicates across repositories are kept once (GEO record preferred).")
if old_line is not None: old_line.value = line
elif line not in have: rd_.append([line])
wb.save(OUT)
print(F.to_string(index=False)); print(byrepo.to_string(index=False)); print(G.to_string(index=False)); print(roles.to_string(index=False))
