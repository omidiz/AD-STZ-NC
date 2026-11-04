"""C2a - which file(s) to download for each record. Reads C1_download_list.tsv and the small GEO filelist.txt
of each RAW.tar (names of the files inside); no expression values are opened.

Run on the server, in the ndad environment, from the repository root:
    python analysis/rodent/C2a_file_plan.py
Output: analysis/rodent/C2a_file_plan.tsv (one row per record) and a summary of plans and download sizes.

Plan values
  GEO counts      - author count table(s) in the GEO suppl folder (gene x sample, or per-sample files in RAW.tar)
  GEO sc-matrix   - single-cell count matrices (mtx / h5 / rds ...) in the suppl folder or RAW.tar
  GEO CEL         - array raw files (RAW.tar); the series matrix is the fall-back
  series matrix   - processed array values from GEO
  FASTQ           - no usable count table in GEO: reads from SRA/ENA (processed later with salmon)
  other repo      - data outside GEO (GSA, CNGB, DDBJ, figshare ...): see Files_note
  manual          - file names do not tell what the file holds: open the header row in C2b"""
import os, re, sys
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE)
from C1_download_list import get, mb, COUNT  # noqa: E402

NORM = re.compile(r"fpkm|rpkm|tpm|normali[sz]ed|cpm|rpm|vst|rlog|log2", re.I)

INNER_COUNT = re.compile(r"count|htseq|featurecount|ReadsPerGene|genes?\.results|gene_?exp|expression|\.tab(\.gz)?$", re.I)
INNER_SC = re.compile(r"matrix\.mtx|barcodes|features|genes\.tsv|\.h5$|\.h5ad|\.rds|\.loom", re.I)
INNER_ARRAY = re.compile(r"\.cel(\.gz)?$|\.txt(\.gz)?$|\.gpr|\.idat", re.I)
SKIP = re.compile(r"\.bam|\.bai|\.bw$|\.bigwig|\.bed|\.bedgraph|\.wig|\.fa(sta)?|\.gtf|\.peak|filelist\.txt", re.I)


def stub(gse):
    return gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"


def suppl_list(s):
    return [(m.group(1), m.group(2)) for m in re.finditer(r"([^|()]+?) \(([^)]*)\)", s or "")]


def inner(gse):
    """Names of the files inside GSExxx_RAW.tar, from GEO's filelist.txt."""
    t = get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(gse)}/{gse}/suppl/filelist.txt")
    if t.startswith("ERROR"):
        return []
    return [ln.split("\t")[1] for ln in t.splitlines() if ln.startswith("File\t")]


def plan(r, inside):
    files = [(n.strip(), s) for n, s in suppl_list(r.Suppl_files) if not SKIP.search(n)]
    url = lambda n: f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(r.Accession)}/{r.Accession}/suppl/{n}"
    raw = [f for f in files if f[0].endswith("_RAW.tar")]
    other = [f for f in files if not f[0].endswith("_RAW.tar")]
    ex = "; ".join(inside[:3])
    if not r.Accession.startswith("GSE"):
        return "other repo", [], ""
    if r.Assay == "array" or (r.Assay == "miRNA" and "array" in r.GEO_type):
        if raw and any(re.search(r"\.cel|\.txt|\.gpr|\.idat", x, re.I) for x in inside):
            return "GEO CEL", raw, ex
        return "series matrix", [], ""
    if r.Assay == "single-cell":
        sc = [f for f in other if INNER_SC.search(f[0]) or COUNT.search(f[0])]
        if sc:
            return "GEO sc-matrix", sc, ""
        if raw and any(INNER_SC.search(x) for x in inside):
            return "GEO sc-matrix", raw, ex
        return ("manual", other, "") if other else ("FASTQ", [], "")
    cnt = [f for f in other if COUNT.search(f[0]) and not NORM.search(f[0])]
    if cnt:
        return "GEO counts", cnt, ""
    if raw and inside and sum(bool(INNER_COUNT.search(x)) for x in inside) >= len(inside) / 2:
        return "GEO counts", raw, ex
    if raw and any(re.search(r"\.(txt|tsv|csv|xlsx?)(\.gz)?$", x, re.I) for x in inside):
        return "manual", raw, ex
    unknown = [f for f in other if not NORM.search(f[0])]
    if unknown:
        return "manual", unknown, ex
    return "FASTQ", [], ex


def main():
    T = pd.read_csv(HERE + "C1_download_list.tsv", sep="\t", dtype=str).fillna("")
    need = sorted({r.Accession for r in T.itertuples() if "_RAW.tar" in r.Suppl_files})
    print(f"{len(T)} records; reading filelist.txt of {len(need)} RAW.tar archives ...", flush=True)
    with ThreadPoolExecutor(4) as ex:
        INS = dict(zip(need, ex.map(inner, need)))
    rows = []
    for r in T.itertuples():
        p, fl, ex = plan(r, INS.get(r.Accession, []))
        rows.append({"Record": r.Record, "Accession": r.Accession, "Arm": r.Arm, "Species": r.Species, "Tissues": r.Tissues,
                     "Overlap": r.Overlap, "Roles": r.Roles, "Assay": r.Assay, "Plan": p,
                     "Files": " | ".join(n for n, _ in fl),
                     "URLs": " ".join(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(r.Accession)}/{r.Accession}/suppl/{n}" for n, _ in fl),
                     "Size_MB": round(sum(mb(s) for _, s in fl), 1), "Inside_RAW_example": ex,
                     "SRA": r.SRA, "N_samples": r.N_samples, "Files_note": r.Files_note})
    P = pd.DataFrame(rows)
    P.to_csv(HERE + "C2a_file_plan.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C2a_file_plan.tsv\n")
    print("Records by plan:\n" + pd.crosstab(P.Plan, P.Overlap, margins=True).to_string())
    g = P.groupby(["Plan", "Overlap"]).Size_MB.sum().div(1024).round(1).unstack(fill_value=0)
    print("\nDownload size from GEO (GB):\n" + g.to_string())
    print(f"\nTotal GEO download: {P.Size_MB.sum() / 1024:.1f} GB (overlap tissues only: {P[P.Overlap == 'yes'].Size_MB.sum() / 1024:.1f} GB)")


if __name__ == "__main__":
    sys.exit(main())
