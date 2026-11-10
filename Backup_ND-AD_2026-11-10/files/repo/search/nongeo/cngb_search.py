"""CNGBdb project search (search/ajax/project, offset paging via 'start'; 10 records per page).
Most hits are NCBI BioProject mirrors; only native CNSA projects (CNP*) are kept for screening.
-> ../2026-10-28_scoping/CNGB_projects.tsv (+ cngb_counts.csv)
"""
import csv, json, re, sys, time, urllib.parse, urllib.request
from collections import Counter
from datetime import datetime, timezone

API = "https://db.cngb.org/search/ajax/project/?"
OUT = __file__.rsplit("/", 2)[0] + "/2026-10-28_scoping/"
TERMS = {"CNGB_E_AD_models": ["Alzheimer", "APP/PS1", "5xFAD", "3xTg", "tauopathy", "P301S", "amyloid"],
         "CNGB_E2_STZ": ["streptozotocin"],
         "CNGB_F_nicotine_smoke": ["nicotine", "cigarette", "e-cigarette", "smoking"]}

def get(q, start):
    url = API + urllib.parse.urlencode({"q": q, "start": start})
    for i in range(6):
        try:
            time.sleep(1.5)
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (systematic-review search; ND-AD protocol)"})
            return json.loads(urllib.request.urlopen(req, timeout=90).read().decode())["data"]
        except Exception as e:
            err = e; time.sleep(3 * (i + 1))
    raise RuntimeError(f"{url}: {err}")

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    rows, counts = {}, []
    for stream, terms in TERMS.items():
        for t in terms:
            start, src = 0, Counter()
            while True:
                d = get(t, start)
                for r in d["result"]:
                    src[r.get("database", "")] += 1
                    acc = r.get("identifier", "")
                    if r.get("database") != "NCBI BioProject" and not acc.startswith(("PRJNA", "PRJEB", "PRJDB")):
                        x = rows.setdefault(acc, {"accession": acc, "streams": set(), "terms": set(), "database": r.get("database", ""),
                                                  "title": re.sub(r"<[^>]+>", "", (r.get("title") or {}).get("name", "")),
                                                  "data_type": ";".join(r.get("data_type") or []), "other_acc": json.dumps(r.get("accession_in_other_database") or [])})
                        x["streams"].add(stream); x["terms"].add(t)
                start += 10
                if start >= d["total"] or not d["result"]: break
            counts.append({"stream": f"{stream}:{t}", "database": "CNGBdb project search", "date_run": now, "filters": "native (non-NCBI) projects kept",
                           "count": d["total"], "query": t, "sources": json.dumps(src)})
            print(stream, t, d["total"], dict(src), file=sys.stderr)
    with open(OUT + "CNGB_projects.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["accession", "streams", "terms", "database", "title", "data_type", "other_acc"], delimiter="\t"); w.writeheader()
        for r in rows.values(): w.writerow({**r, "streams": ";".join(sorted(r["streams"])), "terms": ";".join(sorted(r["terms"]))})
    with open(OUT + "cngb_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("native projects:", len(rows), file=sys.stderr)
