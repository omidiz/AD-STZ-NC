"""C4c - analysis cells whose data are outside GEO (nicotine studies), built in the same layout as C4a:
~/ndad_data/cells/<cell>/counts.tsv.gz (raw counts) or values.tsv.gz (processed values) + samples.tsv.

  PMID:39289039  mPFC, DDBJ GEA E-GEAD-693: RSEM gene count matrix (nicotine_STAR_genes_count_matrix.tsv).
                 Columns trim_N_SN follow the sample order of the GEA sample sheet (A1..A6, B1..B6, C1..C6, D1..D6 = S1..S24;
                 the sheet's own @@N@@ labels confirm it). Cell 1 = 18 d (C, D), cell 2 = 3 d (A, B); sex from the sheet.
                 The matrix and the sample sheet are kept in analysis/rodent/extra_sources/E-GEAD-693/ (copied unchanged from
                 E-GEAD-693.processed.zip and E-GEAD-693.sdrf.txt on 2026-11-11) and read from there: the DDBJ server could not
                 be reached in the 2026-11-11 run and both cells were lost. Without the copy they are downloaded.
  SUPP:eLife24771-HIP  hippocampus, eLife 2017;6:e24771 supplementary file 1 (per-animal ppm/FPKM, no raw reads):
                 offspring of control (TA) fathers, naive (sheet Hippocampus_naive, TA_naive) v chronic nicotine
                 (sheet Hippocampus_chronic, TA_chronic). Processed values: analysed on log2(x + 1) with limma-trend (C5b).
The smokingMouse cells (PMID:39574597, FCX) are built by C4c_smokingMouse.R.

Run (Kaggle / server), from the repository root:   python analysis/rodent/C4c_extra_sources.py
Output: analysis/rodent/C4c_cells.tsv (commit it); downloads go to ~/ndad_data/raw/<source>/."""
import io, os, re, subprocess, sys, time, zipfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
RAW = os.path.expanduser("~/ndad_data/raw")
OUT = os.path.expanduser("~/ndad_data/cells")
GEA = "https://ddbj.nig.ac.jp/public/ddbj_database/gea/experiment/E-GEAD-000/E-GEAD-693/"
GEA_COPY = HERE + "extra_sources/E-GEAD-693/"
ELIFE = "https://cdn.elifesciences.org/articles/24771/elife-24771-supp1-v2.xlsx"


def fetch(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    for i in range(8):  # DDBJ often resets connections: retry, resuming the partial file
        if os.path.exists(dest) and os.path.getsize(dest) > 0 and \
                subprocess.run(["curl", "-sS", "-L", "-I", url], capture_output=True, text=True).stdout.lower().count(
                    f"content-length: {os.path.getsize(dest)}") > 0:
            break
        r = subprocess.run(["curl", "-sS", "-L", "-C", "-", "--retry", "5", "--retry-all-errors", "-o", dest, url])
        if r.returncode in (0, 33):
            break
        time.sleep(10 * (i + 1))
    else:
        raise RuntimeError(f"download failed after retries: {url}")
    return dest


def write_cell(cid, M, groups, chars, kind):
    d = os.path.join(OUT, cid); os.makedirs(d, exist_ok=True)
    name = "counts.tsv.gz" if kind == "counts" else "values.tsv.gz"
    (M.round().astype("int64") if kind == "counts" else M).to_csv(os.path.join(d, name), sep="\t", compression="gzip")
    pd.DataFrame({"Sample": M.columns, "Group": groups, "GSM": "", "GEO_char": chars}).to_csv(os.path.join(d, "samples.tsv"), sep="\t", index=False)
    n = f"{sum(g == 'control' for g in groups)}v{sum(g == 'case' for g in groups)}"
    return {"Cell_id": cid, "Genes": M.shape[0], "Example_IDs": ";".join(M.index[:3].astype(str)), "N_data": n,
            "Kind": kind, "Lib_median": int(M.sum().median()), "Status": "ready" if kind == "counts" else "ready-values"}


def ddbj():
    m, sheet = GEA_COPY + "nicotine_STAR_genes_count_matrix.tsv.gz", GEA_COPY + "E-GEAD-693.sdrf.txt"
    if os.path.exists(m) and os.path.exists(sheet):
        print("E-GEAD-693: copy in the repository used")
    else:
        z = zipfile.ZipFile(fetch(GEA + "E-GEAD-693.processed.zip", f"{RAW}/E-GEAD-693/E-GEAD-693.processed.zip"))
        m = io.BytesIO(z.read("nicotine_STAR_genes_count_matrix.tsv"))
        sheet = fetch(GEA + "E-GEAD-693.sdrf.txt", f"{RAW}/E-GEAD-693/E-GEAD-693.sdrf.txt")
    X = pd.read_csv(m, sep="\t", index_col=0)
    sd = pd.read_csv(sheet, sep="\t", dtype=str)
    sd["name"] = sd["Source Name"].str.replace(r"^@@\d+@@", "", regex=True)
    sd["S"] = range(1, len(sd) + 1)  # sheet order = sample number S1..S24
    col = {int(re.search(r"_S(\d+)_", c).group(1)): c for c in X.columns}
    rows = []
    for k, days in ((1, "18days"), (2, "3days")):
        s = sd[sd["Characteristics[treatment]"].str.startswith(days)]
        grp = np.where(s["Characteristics[treatment]"].str.contains("Nicotine"), "case", "control")
        M = X[[col[i] for i in s.S]]
        M.columns = s.name.values
        chars = ("Sex: " + s["Characteristics[sex]"]).values
        rows.append(write_cell(f"PMID_39289039__c{k}", M, grp, chars, "counts"))
    return rows


def excel_gene(x):
    """Excel turned some gene symbols into dates (Mar1 -> 2015-03-01, Sept5 -> 2015-09-05, Dec1 -> 2015-12-01): undo it."""
    if hasattr(x, "month") and hasattr(x, "day"):
        return {3: "March", 9: "Sept", 12: "Dec"}.get(x.month, f"M{x.month}-") + str(x.day)
    return str(x)


def elife():
    p = fetch(ELIFE, f"{RAW}/eLife24771/elife-24771-supp1-v2.xlsx")
    a = pd.read_excel(p, sheet_name="Hippocampus_naive")
    b = pd.read_excel(p, sheet_name="Hippocampus_chronic")
    a["tracking_id"] = a.tracking_id.map(excel_gene); b["tracking_id"] = b.tracking_id.map(excel_gene)
    a = a.groupby("tracking_id").first(); b = b.groupby("tracking_id").first()
    ca = [c for c in a.columns if str(c).startswith("TA_naive")]
    cb = [c for c in b.columns if str(c).startswith("TA_chronic")]
    genes = a.index.intersection(b.index)
    M = pd.concat([a.loc[genes, ca], b.loc[genes, cb]], axis=1)
    M.columns = [f"TA_naive_{i + 1}" for i in range(len(ca))] + [f"TA_chronic_{i + 1}" for i in range(len(cb))]
    grp = ["control"] * len(ca) + ["case"] * len(cb)
    return [write_cell("SUPP_eLife24771-HIP__c1", M.astype(float), grp, ["Sex: male"] * len(grp), "values")]


def main():
    rows = []
    for f in (ddbj, elife):
        try:
            rows += f()
        except Exception as e:
            rows.append({"Cell_id": f.__name__, "Status": f"ERROR {e.__class__.__name__}: {str(e)[:150]}"})
    C = pd.DataFrame(rows)
    old = HERE + "C4c_cells.tsv"
    if os.path.exists(old):  # keep rows written by C4c_smokingMouse.R
        O = pd.read_csv(old, sep="\t", dtype=str)
        O = O[~O.Cell_id.isin(C.Cell_id) & ~O.Status.str.startswith("ERROR")]  # old error rows are not kept
        C = pd.concat([O, C.astype(str)])
    C.to_csv(old, sep="\t", index=False)
    print(C.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
