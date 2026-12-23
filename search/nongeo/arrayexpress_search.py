"""Rodent transcriptomic studies in ArrayExpress (BioStudies API), excluding GEO imports (E-GEOD-*).
The organism facet returned no hits in testing, so organism is read from each study record instead.
-> ../2026-10-28_scoping/AE_rodent_studies.tsv (+ ae_counts.csv)
"""
import csv, json, re, sys, time, urllib.parse, urllib.request
from datetime import datetime, timezone

API = "https://www.ebi.ac.uk/biostudies/api/v1/"
OUT = __file__.rsplit("/", 2)[0] + "/2026-10-28_scoping/"
Q = {
 "AE_E_AD_models": 'alzheimer OR alzheimers OR "APP/PS1" OR APPswe OR 5xFAD OR 3xTg OR Tg2576 OR "NL-G-F" OR P301S OR P301L OR PS19 OR rTg4510 OR tauopathy OR "amyloid beta" OR "beta-amyloid" OR abeta',
 "AE_E2_STZ": 'streptozotocin AND (intracerebroventricular OR icv OR alzheimer OR dementia OR hippocampus)',
 "AE_F_nicotine_smoke": 'nicotine OR tobacco OR "cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vaping',
}
ROD = re.compile(r"Mus musculus|Rattus norvegicus", re.I)

def get(url):
    for i in range(5):
        try:
            time.sleep(0.3)
            return json.loads(urllib.request.urlopen(url, timeout=90).read().decode())
        except Exception as e:
            err = e; time.sleep(2 ** i)
    raise RuntimeError(f"{url}: {err}")

def attrs(node, out):
    """Flatten BioStudies section attributes (name -> list of values)."""
    for a in node.get("attributes", []) or []:
        out.setdefault(a.get("name", ""), []).append(str(a.get("value", "")))
    for s in node.get("subsections", []) or []:
        for x in (s if isinstance(s, list) else [s]):
            attrs(x, out)
    return out

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    hits, counts = {}, []
    for stream, q in Q.items():
        page, n = 1, None
        while True:
            r = get(API + "arrayexpress/search?" + urllib.parse.urlencode({"query": q, "pageSize": 100, "page": page}))
            n = r["totalHits"]
            for h in r["hits"]:
                hits.setdefault(h["accession"], {"streams": set(), **h})["streams"].add(stream)
            if page * 100 >= n or not r["hits"]: break
            page += 1
        counts.append({"stream": stream, "database": "ArrayExpress (BioStudies API)", "date_run": now, "filters": "all hits; E-GEOD and non-rodent removed afterwards", "count": n, "query": q})
        print(stream, n, file=sys.stderr)
    rows = []
    for acc, h in sorted(hits.items()):
        if acc.startswith("E-GEOD"): continue
        try:
            st = get(API + "studies/" + acc)
        except RuntimeError:
            continue
        a = attrs(st.get("section", {}), attrs(st, {}))
        org = ";".join(sorted(set(a.get("Organism", []))))
        if not ROD.search(org + " " + (h.get("content") or "")): continue
        rows.append({"accession": acc, "streams": ";".join(sorted(h["streams"])), "title": h.get("title") or "", "organisms": org,
                     "study_type": ";".join(sorted(set(a.get("Study type", []) + a.get("Experiment type", [])))),
                     "description": re.sub(r"\s+", " ", " ".join(a.get("Description", [])))[:3000], "release_date": h.get("release_date") or "",
                     "n_files": h.get("files", ""), "links": ";".join(sorted(set(a.get("ENA", []) + a.get("BioProject", []) + a.get("PubMed", []))))})
    with open(OUT + "AE_rodent_studies.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["accession", "streams", "title", "organisms", "study_type", "description", "release_date", "n_files", "links"], delimiter="\t")
        w.writeheader(); w.writerows(rows)
    with open(OUT + "ae_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("non-GEO hits:", sum(1 for k in hits if not k.startswith("E-GEOD")), "| rodent:", len(rows), file=sys.stderr)
