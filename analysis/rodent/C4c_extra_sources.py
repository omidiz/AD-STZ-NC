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
  PMID:39545064  rat hippocampus, ICV-STZ v sham (added 2026-11-11): per-sample gene counts of the paper's Table S4, kept in the
                 repository (M3/data/PMID39545064/Table4.XLSX); Sham1-4 = control, Model1-4 = case; the CPGB (treated) columns are not used.
  GSE293440      mouse cortex, APP-PSEN1-Mapt knock-in (het) v WT (added 2026-11-11): the reads are not in ENA, so the GEO FPKM table
                 is used as processed values (limma-trend in C5, as for the eLife table). Samples and groups come from the C3 sheet
                 (rule in c3_rules.py); columns are library names, given in the GEO sample description; the F1 background is
                 read from the sample title and written to the characteristics, so that C5 can use it as a covariate.
  GSE283155, GSE296886  mouse locus coeruleus (5xFAD v WT) and cortex (vehicle arms, AD v WT), added 2026-11-15: as GSE293440, the
                 reads are not in ENA, so the processed GEO table is used as values (GSE283155: WT_vs_FAD_TPM.csv, whose DESeq2 columns are
                 dropped; GSE296886: gene_fpkm_all.txt). Samples and groups from the C3 sheet (rules in c3_rules.py); each GEO sample
                 description names its column in the table. limma-trend on log2(x + 1) with quantile normalisation in C5.
  GSE219384, GSE220012  5xFAD/CAST v B6CASTF1/J, 8-10 mo, 2 F + 2 M per group, hippocampus and left cortex (added 2026-11-15): ENCODE
                 total RNA-seq of the Wold lab. GEO holds two case libraries per series and no read files; the controls are in other
                 series. The eight biosamples per tissue and their RSEM gene quantifications (mm10, GENCODE M21) are listed in
                 extra_sources/encode/ENCODE_5xFAD_CAST_8-10mo.tsv (ENCODE portal, 2026-11-15); expected_count of the Ensembl genes is
                 used as counts (voom). The case background (5xFAD/CAST) is not identical to the control strain (B6CASTF1/J).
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


def pmid39545064():
    X = pd.read_excel(HERE + "../../M3/data/PMID39545064/Table4.XLSX").set_index("Gene_ID")
    ctl, case = [f"Sham{i}" for i in range(1, 5)], [f"Model{i}" for i in range(1, 5)]
    M = X[ctl + case].apply(pd.to_numeric, errors="coerce").fillna(0)
    M = M[~M.index.duplicated()]
    return [write_cell("PMID_39545064__c1", M, ["control"] * 4 + ["case"] * 4, [""] * 8, "counts")]


def gse293440():
    s = pd.read_csv(HERE + "C3_samples.tsv", sep="\t", dtype=str).fillna("")
    s = s[(s.Record == "GSE293440") & s.Group.isin(["control", "case"])].drop_duplicates("GSM")
    if not len(s):
        raise RuntimeError("GSE293440 is not in C3_samples.tsv (run C3b first)")
    G = pd.read_csv(HERE + "../../search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("").drop_duplicates("GSM").set_index("GSM")
    lib = G.description.reindex(s.GSM).str.extract(r"Library name:\s*(\S+)", expand=False)
    p = fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293440/suppl/GSE293440_gene_fpkm.csv.gz", f"{RAW}/GSE293440/GSE293440_gene_fpkm.csv.gz")
    X = pd.read_csv(p, index_col=0)
    miss = [x for x in lib if x not in X.columns]
    if miss:
        raise RuntimeError(f"{len(miss)} libraries of the sample sheet are not in the FPKM table, e.g. {miss[:3]}")
    M = X[list(lib)].astype(float); M.columns = s.GSM.values
    M = M[~M.index.duplicated()]
    chars = (G.char.reindex(s.GSM) + " || background: " + G.title.reindex(s.GSM).str.split(", ").str[2]).values
    return [write_cell("GSE293440__c1", M, list(s.Group), chars, "values")]



def geo_table(rec, fname, colkey, read):
    """A primary AD-model cell from a processed GEO table (values): the samples of the C3 sheet, their columns named in the GEO
    sample description (regex colkey, group 1), gene IDs with an Ensembl version suffix cut."""
    s = pd.read_csv(HERE + "C3_samples.tsv", sep="\t", dtype=str).fillna("")
    s = s[(s.Record == rec) & s.Group.isin(["control", "case"])].drop_duplicates("GSM")
    if not len(s):
        raise RuntimeError(f"{rec} is not in C3_samples.tsv (run C3b first)")
    G = pd.read_csv(HERE + "../../search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("").drop_duplicates("GSM").set_index("GSM")
    col = G.description.reindex(s.GSM).str.extract(colkey, expand=False).str.strip()
    p = fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{rec[:-3]}nnn/{rec}/suppl/{fname}", f"{RAW}/{rec}/{fname}")
    X = read(p)
    miss = [x for x in col if x not in X.columns]
    if col.isna().any() or miss:
        raise RuntimeError(f"{rec}: {int(col.isna().sum())} samples without a column name, {len(miss)} not in the table, e.g. {miss[:3]}")
    M = X[list(col)].apply(pd.to_numeric, errors="coerce"); M.columns = s.GSM.values
    M.index = M.index.astype(str).str.replace(r"^(ENS[A-Z]*G\d+)\.\d+$", r"\1", regex=True)
    M = M[~M.index.duplicated() & M.notna().all(axis=1)]
    return [write_cell(f"{rec}__c1", M, list(s.Group), G.char.reindex(s.GSM).values, "values")]


def gse283155():
    return geo_table("GSE283155", "GSE283155_WT_vs_FAD_TPM.csv.gz", r"Column name in \S+:\s*(\S+)",
                     lambda p: pd.read_csv(p, index_col=0).set_index("Gene"))


def gse296886():
    return geo_table("GSE296886", "GSE296886_gene_fpkm_all.txt.gz", r"Library name:\s*(.+?)\s*$",
                     lambda p: pd.read_csv(p, sep="\t", index_col=0))


def encode():
    L = pd.read_csv(HERE + "extra_sources/encode/ENCODE_5xFAD_CAST_8-10mo.tsv", sep="\t", dtype=str)
    rows = []
    for cid, g in L.groupby("Cell_id"):
        cols = {}
        for r in g.itertuples():
            f = fetch(r.URL, f"{RAW}/ENCODE/{r.File}.tsv")
            md5 = subprocess.run(["md5sum", f], capture_output=True, text=True).stdout.split()[0]
            if md5 != r.MD5:
                os.remove(f)
                raise RuntimeError(f"{r.File}: MD5 differs")
            X = pd.read_csv(f, sep="\t", usecols=["gene_id", "expected_count"])
            X = X[X.gene_id.str.startswith("ENSMUSG")]
            cols[r.Sample] = X.set_index(X.gene_id.str.replace(r"\.\d+$", "", regex=True)).expected_count
        M = pd.DataFrame(cols).fillna(0)
        M = M[~M.index.duplicated()]
        chars = ("Sex: " + g.Sex + " || strain: " + g.Strain + " || ENCODE experiment: " + g.Experiment).values
        rows.append(write_cell(cid, M[list(g.Sample)], list(g.Group), chars, "counts"))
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
    for f in (ddbj, elife, pmid39545064, gse293440, gse283155, gse296886, encode):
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
