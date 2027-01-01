"""P3 status table (session): one row per record of a run table (P3_<role>.tsv), read from the logs in stage3/<role>/.
Usage: python3 -I analysis/human/stage3/P3_status.py tierA1  ->  stage3/P3_<role>_status.tsv"""
import csv, os, re, sys

role = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)) + "/"; D = H + role + "/"
BATCH2 = {"GSE39400": "two people per two-colour array: separate-channel analysis (batch 2)",
          "GSE180081": "Excel with title rows; RPKM only (batch 2)",
          "GSE221911": "sample names (IN###) not in GEO: hand check of the other files (batch 2)",
          "GSE307931": "per-sample files hold TPM, not counts: FASTQ -> salmon (batch 3)"}
REVIEW = {"GSE85426": "sex: about one third of GEO labels disagree with XIST / Y genes (data consistent: XIST v RPS4Y1 r = -0.87); "
                      "no independent link from arrays to labels (no GSM tables): label reliability in doubt",
          "GSE63060": "sex: 53 of 326 mismatches with values identical to GEO (r = 1)"}
rows = []
for r in csv.DictReader(open(H + f"P3_{role}.tsv"), delimiter="\t"):
    i = r["id"]; lg = D + f"{i}_log.txt"; t = open(lg).read() if os.path.exists(lg) else ""
    g = lambda rx: (re.search(rx, t) or [None, ""])[1]
    ok = bool(re.search(r"^written", t, re.M))
    st = "done" if ok else ("inspected" if r["method"] == "inspect" and t else (("batch 3" if i == "GSE307931" else "batch 2") if i in BATCH2 else "failed"))
    rows.append({"id": i, "method": r["method"], "status": st,
                 "written": g(r"written: (.*?)\s*$".replace("$", "\n")) if ok else "",
                 "flags": " ".join(sorted(set(re.findall(r"^FLAG ([A-Z-]+)", t, re.M)))),
                 "matched": g(r"columns matched to GSM: ([0-9]+ of [0-9]+)"),
                 "v_geo_r": g(r"Spearman r median ([-0-9.]+, min [-0-9.]+)"),
                 "sex_meta_n": g(r"metadata sex for ([0-9]+) samples"), "sex_mismatch": g(r"mismatches ([0-9]+)"),
                 "cor_outliers": g(r"correlation outliers \(flag only, no removal\): ([0-9]+)"),
                 "note": BATCH2.get(i, REVIEW.get(i, ""))})
with open(H + f"P3_{role}_status.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
from collections import Counter
print(role, len(rows), dict(Counter(r["status"] for r in rows)))
