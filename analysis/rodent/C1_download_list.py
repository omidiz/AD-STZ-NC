"""C1 - download list for the rodent arm. Reads metadata and file listings only (no expression values are opened).

Run on the server, in the ndad environment, from the repository root:
    python analysis/rodent/C1_download_list.py            # all included + pending records
    python analysis/rodent/C1_download_list.py --limit 5  # quick test
Output: analysis/rodent/C1_download_list.tsv (one row per record) and a short summary on screen.

Columns: what the record is (arm, species, tissues, roles, assay) and where its data can come from:
  NCBI_counts   - GEO's own uniformly processed RNA-seq counts exist (mouse/human RNA-seq)
  Suppl_files   - files in the GEO suppl/ folder (name and size)
  Source        - proposed source: NCBI counts / author count table / CEL (RAW.tar) / series matrix / FASTQ / other repository
The 'Overlap' column marks tissues where both arms had a primary study on 2026-10-29; it is information only, not a decision."""
import argparse, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/../../"
INV = ROOT + "inventory/ND-AD_Inventory_v1.xlsx"
OUT = os.path.dirname(os.path.abspath(__file__)) + "/C1_download_list.tsv"
UA = {"User-Agent": "ndad-meta-analysis/1.0 (University of Tehran)"}
OVERLAP = {("Mus musculus", "WB"), ("Mus musculus", "FCX"), ("Mus musculus", "PFC"), ("Mus musculus", "mPFC"),
           ("Mus musculus", "HIP"), ("Rattus norvegicus", "HIP")}
COUNT = re.compile(r"count|matrix|readcount|htseq|featurecount|umi|\.mtx|\.h5$|\.h5ad|\.rds|raw_?data", re.I)
NORM = re.compile(r"fpkm|rpkm|tpm|normali[sz]ed|cpm|rpm", re.I)
SC = re.compile(r"snRNA|scRNA|single[- ]cell|single[- ]nucle|10x|pseudobulk", re.I)


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1:
                return f"ERROR {e}"
            time.sleep(2 * (i + 1))


def esummary(gses):
    """GEO series metadata from NCBI E-utilities (type, platforms, samples, SRA)."""
    out = {}
    for i in range(0, len(gses), 40):
        part = gses[i:i + 40]
        term = " OR ".join(f"{g}[ACCN]" for g in part) + " AND gse[ETYP]"
        q = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmax=200&retmode=json&term=" + urllib.parse.quote(term))
        ids = re.findall(r'"(\d{9})"', q)
        time.sleep(0.4)
        if not ids:
            continue
        s = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids))
        time.sleep(0.4)
        try:
            import json
            res = json.loads(s)["result"]
        except Exception:
            continue
        for k in res.get("uids", []):
            d = res[k]
            sra = ";".join(x.get("targetobject", "") for x in d.get("extrelations", []) if x.get("relationtype") == "SRA")
            out[d["accession"]] = {"Type": d.get("gdstype", ""), "Platforms": "GPL" + d.get("gpl", "").replace(";", ";GPL"),
                                   "N_samples": d.get("n_samples", ""), "SRA": sra}
    return out


def suppl(gse):
    stub = gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"
    html = get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/")
    if html.startswith("ERROR"):
        return [] if "404" in html else [("LISTING-ERROR", "")]
    return re.findall(r'<a href="([^"/][^"]*)">[^<]*</a>\s+\S+ \S+\s+(\S+)', html)


def ncbi_counts(gse):
    html = get(f"https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={gse}")
    if "captcha" in html.lower():
        return "check manually"
    return "yes" if re.search(r"raw_counts_GRC\w+", html) else ("error" if html.startswith("ERROR") else "no")


def mb(size):
    m = re.match(r"([\d.]+)([KMG]?)", size or "")
    if not m:
        return 0.0
    return float(m.group(1)) * {"": 1e-6, "K": 1e-3, "M": 1, "G": 1024}[m.group(2)]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=0); a = ap.parse_args()
    R = pd.read_excel(INV, "Screen3_Rodent", dtype=str).fillna("")
    C = pd.read_excel(INV, "Screen3_Cells", dtype=str).fillna("")
    R = R[R.Screen3_decision.str.startswith(("Include", "Pending"))]
    if a.limit:
        R = R.head(a.limit)
    R = R.assign(Acc=R.Record_ID.str.split(":").str[0])
    gses = sorted({x for x in R.Acc if x.startswith("GSE")})
    print(f"{len(R)} records, {len(gses)} GEO series; reading GEO metadata ...", flush=True)
    meta = esummary(gses)
    with ThreadPoolExecutor(4) as ex:
        files = dict(zip(gses, ex.map(suppl, gses)))
        counts = dict(zip(gses, ex.map(ncbi_counts, gses)))
    rows = []
    for _, r in R.iterrows():
        c = C[C.Record_ID == r.Record_ID]
        m = meta.get(r.Acc, {})
        f = files.get(r.Acc, [])
        names = [n for n, _ in f]
        typ = m.get("Type", "")
        sc = bool(SC.search(" ".join(c.Details) + " " + r.Files))
        assay = ("miRNA" if "Non-coding" in typ or "miRNA" in r["Role (Screen 3)"] else
                 "single-cell" if sc else
                 "array" if "array" in typ else "RNA-seq" if "sequencing" in typ else "see Files")
        cnt = counts.get(r.Acc, "")
        if not r.Acc.startswith("GSE"):
            src = "other repository (see Files)"
        elif "array" in typ:
            src = "CEL / raw (RAW.tar)" if any(n.endswith("_RAW.tar") for n in names) else "series matrix"
        elif cnt == "yes" and assay == "RNA-seq":
            src = "NCBI counts"
        elif any(COUNT.search(n) and not NORM.search(n) for n in names) or (sc and names):
            src = "author count table"
        elif names:
            src = "only normalised values in GEO -> FASTQ or author" if any(NORM.search(n) for n in names) else "check suppl files"
        else:
            src = "FASTQ (SRA)"
        rows.append({"Record": r.Record_ID, "Accession": r.Acc, "Decision": r.Screen3_decision.split(" ")[0],
                     "Arm": "Nicotine" if r.Group == "s3_g1" else "AD model", "Species": r.Species,
                     "Tissues": ";".join(dict.fromkeys(c.Tissue_code)),
                     "Overlap": "yes" if any((s, t) in OVERLAP for s, t in zip(c.Species, c.Tissue_code)) else "no",
                     "Roles": ";".join(dict.fromkeys(c.Cell_role)), "Assay": assay, "GEO_type": typ,
                     "Platforms": m.get("Platforms", ""), "N_samples": m.get("N_samples", ""), "SRA": m.get("SRA", ""),
                     "NCBI_counts": cnt, "Suppl_files": " | ".join(f"{n} ({s})" for n, s in f),
                     "Suppl_MB": round(sum(mb(s) for _, s in f), 1), "Source": src, "Files_note": r.Files})
    T = pd.DataFrame(rows)
    T.to_csv(OUT, sep="\t", index=False)
    print(f"\nWritten: {OUT}\n")
    print(pd.crosstab(T.Source, T.Overlap, margins=True).to_string())
    print("\nAssay:\n" + T.Assay.value_counts().to_string())
    print(f"\nSuppl size, all records: {T.Suppl_MB.sum() / 1024:.1f} GB")
    if (T.NCBI_counts == "check manually").any():
        print("NOTE: NCBI asked for a captcha; NCBI_counts = 'check manually' for some series.")


if __name__ == "__main__":
    sys.exit(main())
