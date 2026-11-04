"""C2b - download the GEO files chosen in C2a. Files go OUTSIDE the repository (default ~/ndad_data/raw/<GSE>/).

Run on the server, in the ndad environment, from the repository root. First a dry run (shows what and how much), then --go:
    python analysis/rodent/C2b_download.py --roles Primary                 # dry run: list and size only
    python analysis/rodent/C2b_download.py --roles Primary --go            # download
Filters (combine freely):
    --roles   Primary | Secondary | miRNA | Exploratory | all     (a record is kept if any of its cells has that role)
    --overlap yes | no | all                                       (tissues with both arms, see C1)
    --plans   comma list from C2a (default: GEO counts,GEO CEL,series matrix,manual; single-cell is separate: GEO sc-matrix)
    --out     data folder (default ~/ndad_data/raw)
Downloads resume if interrupted (run the same command again). Each finished file is checked (gzip -t / tar -t).
Log: analysis/rodent/C2b_download_log.tsv (one row per file; commit it, the data stay on the server)."""
import argparse, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE)
from C1_download_list import get  # noqa: E402
from C2a_file_plan import stub  # noqa: E402

LOG = HERE + "C2b_download_log.tsv"


def matrix_urls(gse):
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(gse)}/{gse}/matrix/"
    html = get(base)
    return [base + n for n in re.findall(r'href="([^"/]+_series_matrix\.txt\.gz)"', html)]


def fetch(job):
    gse, url, out = job
    d = os.path.join(out, gse); os.makedirs(d, exist_ok=True)
    f = os.path.join(d, url.rsplit("/", 1)[1])
    ok = False
    for i in range(5):
        r = subprocess.run(["curl", "-sS", "-L", "-C", "-", "--retry", "3", "-o", f, url], capture_output=True, text=True)
        if r.returncode in (0, 33):  # 33: server cannot resume because the file is already complete
            ok = True; break
        time.sleep(5 * (i + 1))
    check = ""
    if ok:
        if f.endswith(".gz"):
            check = "ok" if subprocess.run(["gzip", "-t", f], capture_output=True).returncode == 0 else "CORRUPT"
        elif f.endswith(".tar"):
            check = "ok" if subprocess.run(["tar", "-tf", f], capture_output=True).returncode == 0 else "CORRUPT"
        else:
            check = "ok"
    size = os.path.getsize(f) / 1e6 if os.path.exists(f) else 0
    print(f"  {gse}  {os.path.basename(f)}  {size:.1f} MB  {check or 'FAILED'}", flush=True)
    return {"Accession": gse, "File": os.path.basename(f), "MB": round(size, 1), "Status": check or "FAILED",
            "Path": f.replace(os.path.expanduser("~"), "~"), "Date": time.strftime("%Y-%m-%d %H:%M")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--roles", default="Primary"); ap.add_argument("--overlap", default="all")
    ap.add_argument("--plans", default="GEO counts,GEO CEL,series matrix,manual")
    ap.add_argument("--out", default=os.path.expanduser("~/ndad_data/raw")); ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    P = pd.read_csv(HERE + "C2a_file_plan.tsv", sep="\t", dtype=str).fillna("")
    P = P[P.Plan.isin([x.strip() for x in a.plans.split(",")])]
    if a.roles != "all":
        P = P[P.Roles.str.contains("|".join(a.roles.split(",")))]
    if a.overlap != "all":
        P = P[P.Overlap == a.overlap]
    P = P.drop_duplicates("Accession")
    jobs = []
    for r in P.itertuples():
        urls = r.URLs.split()
        if r.Plan in ("series matrix", "GEO CEL"):
            urls += matrix_urls(r.Accession)  # series matrix also kept as fall-back for CEL records
        jobs += [(r.Accession, u, a.out) for u in urls]
    gb = P.Size_MB.astype(float).sum() / 1024
    free = shutil.disk_usage(os.path.expanduser("~")).free / 1e9
    print(pd.crosstab(P.Plan, P.Overlap, margins=True).to_string())
    print(f"\n{len(P)} records, {len(jobs)} files, about {gb:.1f} GB (+ small series matrices). Free disk: {free:.0f} GB.")
    if not a.go:
        print("Dry run only. Add --go to download."); return
    if gb > free - 10:
        print("Not enough free disk (keep 10 GB spare). Narrow the filters."); return
    with ThreadPoolExecutor(3) as ex:
        rows = list(ex.map(fetch, jobs))
    L = pd.DataFrame(rows)
    if os.path.exists(LOG):
        L = pd.concat([pd.read_csv(LOG, sep="\t", dtype=str), L.astype(str)]).drop_duplicates(["Accession", "File"], keep="last")
    L.to_csv(LOG, sep="\t", index=False)
    bad = L[L.Status != "ok"]
    print(f"\nDone. Log: {LOG}\nFiles ok: {(L.Status == 'ok').sum()}  failed/corrupt: {len(bad)}")
    if len(bad):
        print("Run the same command again to retry:\n" + bad[["Accession", "File", "Status"]].to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
