"""C3a - first-pass sample sheet: which sample is control or case in each analysis cell, and which data column it is.
Reads GEO sample metadata (search/screen2/geo_samples.tsv.gz), the inventory cells, and only the HEADER (column names)
of the downloaded files. Group proposals are keyword rules; every record whose counts do not match the inventory is
marked 'review' and is checked by hand afterwards.

Run on the server, in the ndad environment, from the repository root:
    python analysis/rodent/C3a_sample_sheet.py
Outputs (commit both):
    analysis/rodent/C3a_samples.tsv   one row per sample x cell (proposed group, data column, reason)
    analysis/rodent/C3a_records.tsv   one row per record (expected v proposed n, status, data-file headers)"""
import gzip, os, re, sys, tarfile
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
RAW = os.path.expanduser("~/ndad_data/raw")

CTRL = re.compile(r"\b(wt|wild[- ]?type|non[- ]?tg|ntg|non[- ]?transgenic|littermate|control|ctrl|ctl|saline|vehicle|veh|sham|"
                  r"water|air|untreated|naive|negative)\b", re.I)
NIC = re.compile(r"nicotin|\bnic\b|smok|cigarette|vapou?r|e-cig", re.I)
NEG = re.compile(r"non[- ]?(tg|transgenic|carrier)s?|wild[- ]?type|\bntg\b", re.I)
TISSUE = {"HIP": r"hippocamp|\bhip\b|\bhpc\b|\bhc\b", "FCX": r"frontal|cortex|\bctx\b", "CTX": r"cortex|cortical|\bctx\b", "PFC": r"prefrontal|\bpfc\b",
          "mPFC": r"medial prefrontal|\bmpfc\b|prelimbic|infralimbic", "WB": r"whole brain|hemisphere|hemibrain|\bbrain\b",
          "NAc": r"accumbens|\bnac\b", "VTA": r"tegmental|\bvta\b", "STR": r"striat|caudate|putamen|\bcpu\b", "CB": r"cerebell"}
BG = re.compile(r"\b(b6|bl6|c57bl|c57|c57bl6j?|c57bl/6j?)\b", re.I)  # background strain named alone = control
AGE = re.compile(r"(\d+(?:\.\d+)?)\s*-?\s*(mo|months?|m\b|wk|weeks?|w\b|d\b|days?)", re.I)
AGE2 = re.compile(r"(month|week|day)s?\)?\s*:\s*(\d+(?:\.\d+)?)", re.I)  # e.g. 'time (month): 4'
RANGE = re.compile(r"(\d+(?:\.\d+)?)\s*(?:-|–|to)\s*(\d+(?:\.\d+)?)\s*(mo|months?|wk|weeks?|d\b|days?)", re.I)


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def days(n, u):
    u = u.lower()[0]
    return float(n) * (30.4 if u == "m" else 7 if u == "w" else 1)


def ages(s):
    """Ages mentioned in a text, in days (ranges such as '4-18 mo' give both ends)."""
    s = str(s); out = set()
    for a, b, u in RANGE.findall(s):
        out |= {days(a, u), days(b, u)}
    out |= {days(n, u) for n, u in AGE.findall(s)}
    out |= {days(n, u) for u, n in AGE2.findall(s)}
    return out


def age_ok(sample, cell):
    """Sample age inside the cell's age span (min-max of the ages the cell names, +/-15%)."""
    return any(min(cell) * 0.85 <= x <= max(cell) * 1.15 for x in sample)


def model_tokens(model, cls):
    if cls.startswith(("Nic", "Smoke")):
        return [NIC]
    toks = re.findall(r"[A-Za-z]*\d[\w/\-]*|[A-Z]{2,}[\w/\-]*", model)
    toks = [t for t in toks if len(t) >= 3 and not re.fullmatch(r"\d+(mo|wk|d|m)?", t, re.I)]
    toks += {"Amyloid": ["APP", "FAD", "amyloid"], "Tau": ["tau", "MAPT", "P301"], "Combined": ["3xTg", "APP", "tau"],
             "Abeta-inj": ["abeta", "Aβ", "amyloid"], "Tau-seed": ["tau", "seed", "PFF"], "ICV-STZ": ["STZ", "streptozotocin"]}.get(cls, [])
    toks += [r"\btg\b", "transgen"]
    return [re.compile(re.escape(t) if not t.startswith("\\") else t, re.I) for t in dict.fromkeys(toks)]


def split_header(ln):
    """Column names of a header line: tab-, else comma-, else space-separated; surrounding quotes removed."""
    ln = ln.rstrip("\r\n")
    parts = ln.split("\t") if "\t" in ln else ln.split(",") if "," in ln else ln.split()
    return [x.strip().strip('"') for x in parts]


def best_row(rows):
    """Header row of a sheet: among its first 15 rows, the one with the most filled cells (formula rows skipped)."""
    rows = [r for r in rows if not any(str(c).startswith("=") for c in r if c is not None)]
    return max(rows, key=lambda r: sum(c not in (None, "") for c in r), default=None)


def xlsx_header(p):
    import openpyxl
    for ro in (True, False):  # read-only mode misses rows in some files: retry with a full load
        try:
            wb = openpyxl.load_workbook(p, read_only=ro)
            row = best_row([list(r) for r in wb.worksheets[0].iter_rows(max_row=15, values_only=True)])
            if row and sum(c is not None for c in row) >= 3:
                return [str(c) for c in row]
        except Exception:
            pass
    try:  # second reader (pip install python-calamine): opens some files openpyxl cannot
        head = pd.read_excel(p, header=None, nrows=15, engine="calamine")
        row = best_row(head.where(head.notna(), None).values.tolist())
        if row and sum(c is not None for c in row) >= 3:
            return [str(c) for c in row]
    except Exception:
        pass
    import zipfile, xml.etree.ElementTree as ET  # last resort: read the sheet XML directly
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(p) as z:
        ss = [("".join(t.text or "" for t in si.iter(ns + "t"))) for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(ns + "si")] \
            if "xl/sharedStrings.xml" in z.namelist() else []
        sheet = sorted(n for n in z.namelist() if n.startswith("xl/worksheets/sheet"))[0]
        rows = []
        for r in ET.fromstring(z.read(sheet)).iter(ns + "row"):
            vals = []
            for c in r.iter(ns + "c"):
                v = c.find(ns + "v"); t = c.get("t")
                vals.append(ss[int(v.text)] if t == "s" and v is not None else (v.text if v is not None else
                            "".join(x.text or "" for x in c.iter(ns + "t")) or None))
            rows.append(vals)
            if len(rows) >= 15:
                break
    row = best_row(rows)
    return [str(c) for c in row] if row else ["(no header row found)"]


def headers(gse):
    """Column names of each downloaded file (first line only; per-sample file names for RAW.tar)."""
    d = os.path.join(RAW, gse); out = {}
    if not os.path.isdir(d):
        return out
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        try:
            if f.endswith(".tar"):
                with tarfile.open(p) as t:
                    out[f] = t.getnames()
            elif f.endswith("_series_matrix.txt.gz"):
                with gzip.open(p, "rt", errors="replace") as h:
                    for ln in h:
                        if ln.startswith('"ID_REF"') or ln.startswith("!Sample_geo_accession"):
                            out[f] = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]; break
            elif re.search(r"\.xlsx?$", f):
                import openpyxl
                out[f] = xlsx_header(p)
            elif re.search(r"\.(txt|tsv|csv|tab)(\.gz)?$", f):
                op = gzip.open if f.endswith(".gz") else open
                with op(p, "rt", errors="replace") as h:
                    ln = h.readline()
                    while ln.lstrip('"').startswith(("#", "!")):  # skip comment lines (e.g. featureCounts command line)
                        ln = h.readline()
                out[f] = split_header(ln)
            elif re.search(r"\.xls(\.gz)?$", f) and (gzip.open if f.endswith(".gz") else open)(p, "rb").read(4) == b"\xd0\xcf\x11\xe0":
                op = gzip.open if f.endswith(".gz") else open  # old binary Excel (needs the xlrd package)
                try:
                    with op(p, "rb") as h:
                        out[f] = [str(c) for c in pd.read_excel(h, engine="xlrd", nrows=0).columns]
                except ImportError:
                    out[f] = ["(old .xls: run 'pip install xlrd' in the ndad environment)"]
            else:  # other names (e.g. '.xls.gz' that is really text): read the first line if it looks like text
                op = gzip.open if f.endswith(".gz") else open
                with op(p, "rt", errors="replace") as h:
                    ln = h.readline(20000)
                text = ln and sum(ch.isprintable() or ch in "\t\n" for ch in ln) / len(ln) > 0.95 and ("\t" in ln or "," in ln)
                out[f] = split_header(ln) if text else ["(binary: " + f.rsplit(".", 1)[-1] + ")"]
        except Exception as e:
            out[f] = [f"(unreadable: {e.__class__.__name__})"]
    return out


def match_column(s, H):
    """Data column (or per-sample file) for one GEO sample: GSM id, then title, then description."""
    for f, cols in H.items():
        for c in cols:
            if s.GSM in c:
                return f"{f}::{c}", "GSM"
    keys = re.findall(r"(?:Library name|[Cc]olumn name[^:]*):\s*(.+?)\s*(?=[Cc]olumn name|$)", s.description)
    for key in keys + [k.split()[0] for k in keys if k.split()]:  # explicit column key in the description (whole value, then its first word)
        for f, cols in H.items():
            hit = [c for c in cols if norm(c) == norm(key) or re.search(rf"(^|[^0-9A-Za-z]){re.escape(key)}$", c)]
            if len(hit) == 1:
                return f"{f}::{hit[0]}", "key"
    for how, text in (("title", s.title), ("description", s.description)):
        for cand in [text] + re.split(r"[\s\[\]()]+", text):  # whole text, then its words (e.g. a file-column name in the description)
            k = norm(cand)
            if len(k) < (2 if cand == text else 5):
                continue
            for f, cols in H.items():
                hit = [c for c in cols if norm(c) == k] or [c for c in cols if len(k) >= 4 and k in norm(c)]
                if len(hit) == 1:
                    return f"{f}::{hit[0]}", how
    return "", "none"


def main():
    S = pd.read_csv(ROOT + "search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
    C = pd.read_excel(ROOT + "inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    L = pd.read_csv(HERE + "C2b_download_log.tsv", sep="\t", dtype=str).fillna("")
    P = pd.read_csv(HERE + "C2a_file_plan.tsv", sep="\t", dtype=str).fillna("")
    got = set(L[L.Status == "ok"].Accession)
    P = P[P.Accession.isin(got)]
    rows, recs = [], []
    for r in P.itertuples():
        smp = S[S.GSE == r.Accession]
        cells = C[C.Record_ID == r.Record].reset_index(drop=True)
        H = headers(r.Accession)
        col = {s.GSM: match_column(s, H) for s in smp.itertuples()}
        st = []
        for i, c in cells.iterrows():
            toks = model_tokens(c["Model / regimen"], c.Class)
            cage = ages(c.Details + " " + c["Model / regimen"])
            tis = TISSUE.get(c.Tissue_code.split("-")[0])
            nc = nk = 0
            for s in smp.itertuples():
                text = " ".join([s.title, s.source, s.char, s.description]).replace("_", " ")
                main = " ".join([s.title, s.source, s.char]).replace("_", " ")
                reason = []
                if len(cells) > 1 and len(set(cells.Tissue_code)) > 1 and tis and not re.search(tis, text, re.I):
                    g = "not in cell"; reason.append("tissue")
                elif cage and ages(main) and not age_ok(ages(main), cage):
                    g = "not in cell"; reason.append("age")
                else:
                    for src in (main, text):  # title + characteristics first; the free-text description only if they say nothing
                        is_c = bool(CTRL.search(src)); is_k = any(t.search(NEG.sub(" ", src)) for t in toks)
                        if c.Class.startswith(("Nic", "Smoke")):
                            is_c = is_c and not NIC.search(s.title.replace("_", " "))
                        if is_c or is_k:
                            break
                    g = ("control" if is_c and not is_k else "case" if is_k and not is_c else
                         "control" if not is_k and BG.search(main) else "?")
                    reason.append(f"ctrl={int(is_c)} case={int(is_k)}")
                nc += g == "control"; nk += g == "case"
                rows.append({"Record": r.Record, "Cell": i + 1, "Role": c.Cell_role, "Tissue": c.Tissue_code, "GSM": s.GSM,
                             "Title": s.title, "Text": text[:250], "Group": g, "Reason": "; ".join(reason),
                             "Data_column": col[s.GSM][0], "Match": col[s.GSM][1]})
            ok = str(nc) == c.n_control and str(nk) == c.n_case
            st.append(f"cell{i + 1} {c.Cell_role[:3]} {c.Tissue_code}: expected {c.n_control}v{c.n_case}, proposed {nc}v{nk}" + ("" if ok else " *"))
        unmatched = sum(v[1] == "none" for v in col.values())
        status = "auto-ok" if st and not any(x.endswith("*") for x in st) and unmatched == 0 else "review"
        recs.append({"Record": r.Record, "Plan": r.Plan, "Overlap": r.Overlap, "Samples": len(smp), "Cells": len(cells),
                     "Unmatched_columns": unmatched, "Status": status, "Cells_check": " | ".join(st),
                     "Headers": " || ".join(f"{f}: {', '.join(map(str, v[:25]))}{' ...' if len(v) > 25 else ''}" for f, v in H.items())})
    pd.DataFrame(rows).to_csv(HERE + "C3a_samples.tsv", sep="\t", index=False)
    R = pd.DataFrame(recs); R.to_csv(HERE + "C3a_records.tsv", sep="\t", index=False)
    print(f"Written: {HERE}C3a_samples.tsv and C3a_records.tsv\n")
    print(pd.crosstab(R.Status, R.Overlap, margins=True).to_string())
    print(f"\nSamples without a matched data column: {sum(R.Unmatched_columns)} (records: {(R.Unmatched_columns > 0).sum()})")


if __name__ == "__main__":
    sys.exit(main())
