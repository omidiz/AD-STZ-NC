"""Rodent projects in CNCB-NGDC (GSA / BioProject PRJCA) via the NGDC search API.
The NGDC index also mirrors INSDC records (Center 'SRA'); only native PRJCA projects are kept.
The search is token-based, so several term variants are run and the hits are merged.
Paging uses start/length (the API ignores page/size).
-> ../2026-10-28_scoping/GSA_rodent_projects.tsv (+ gsa_counts.csv)
"""
import csv, json, re, sys, time, urllib.parse, urllib.request
from datetime import datetime, timezone

API = "https://ngdc.cncb.ac.cn/search/api/specific?"
OUT = __file__.rsplit("/", 2)[0] + "/2026-10-28_scoping/"
TERMS = {
 "GSA_E_AD_models": ["Alzheimer", "Alzheimers", "alzheimer disease", "APP/PS1", "APPswe", "5xFAD", "3xTg", "Tg2576", "tauopathy", "P301S", "P301L",
                     "PS19", "tau", "amyloid", "Abeta"],
 "GSA_E2_STZ": ["streptozotocin", "STZ"],
 "GSA_F_nicotine_smoke": ["nicotine", "tobacco", "cigarette", "e-cigarette", "smoking", "vaping"],
}
ROD = {"Mus musculus", "Rattus norvegicus"}

def get(params):
    url = API + urllib.parse.urlencode(params)
    for i in range(5):
        try:
            time.sleep(0.4)
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (systematic-review search; ND-AD protocol)"})
            return json.loads(urllib.request.urlopen(req, timeout=90).read().decode())["result"]["data"]
        except Exception as e:
            err = e; time.sleep(2 ** i)
    raise RuntimeError(f"{url}: {err}")

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    P, counts = {}, []
    for stream, terms in TERMS.items():
        for t in terms:
            page, total = 1, None
            while True:
                d = get({"db": "bioproject", "q": t, "start": (page - 1) * 100, "length": 100})
                total = d["recordsTotal"]
                for e in d["data"]:
                    a = e.get("attrs") or {}
                    acc = a.get("Accession", e["id"])
                    if not str(acc).startswith("PRJCA"): continue
                    p = P.setdefault(acc, {"e": e, "streams": set(), "terms": set()}); p["streams"].add(stream); p["terms"].add(t)
                if page * 100 >= total or not d["data"]: break
                page += 1
            counts.append({"stream": f"{stream}:{t}", "database": "CNCB-NGDC BioProject/GSA (search API)", "date_run": now,
                           "filters": "native PRJCA only; rodent species afterwards", "count": total, "query": t})
            print(stream, t, total, file=sys.stderr)
    rows = []
    for acc, p in sorted(P.items()):
        e, a = p["e"], p["e"].get("attrs") or {}
        sp = set(e.get("species") or [])
        if not (sp & ROD): continue
        rows.append({"bioproject": acc, "streams": ";".join(sorted(p["streams"])), "terms": ";".join(sorted(p["terms"])), "title": e.get("title") or "",
                     "description": re.sub(r"\s+", " ", a.get("Description") or e.get("description") or "")[:3000], "species": ";".join(sorted(sp)),
                     "data_type": a.get("DataType", ""), "gsa": ";".join(a.get("CrasAcc") or []), "organization": a.get("Organization", ""),
                     "release_date": a.get("ReleaseDate", ""), "n_samples": len(a.get("SamplesAcc") or [])})
    with open(OUT + "GSA_rodent_projects.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    with open(OUT + "gsa_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("native PRJCA:", len(P), "| rodent:", len(rows), file=sys.stderr)
