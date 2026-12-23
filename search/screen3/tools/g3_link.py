# Group 3 paper linking: GEO SOFT headers (contributors, dates, pubmed) + Europe PMC / PubMed accession search for records without a PMID.
import csv, json, os, re, sys, time, hashlib, urllib.parse, urllib.request
SP = sys.argv[1]; REPO = sys.argv[2]
C = os.path.join(SP, "s3cache"); G = os.path.join(C, "geo"); os.makedirs(G, exist_ok=True)
ids = [r["Record_ID"] for r in csv.DictReader(open(os.path.join(C, "g3_ids.tsv")), delimiter="\t")]
import gzip
series = {r["GSE"]: r for r in csv.DictReader(open(os.path.join(REPO, "search/screen2/geo_series.tsv")), delimiter="\t")}
def fetch(url, path=None, js=False, tries=4):
    if path and os.path.exists(path) and os.path.getsize(path):
        b = open(path, "rb").read(); return json.loads(b) if js else b.decode("utf-8", "ignore")
    err = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: b = r.read()
            if path: open(path, "wb").write(b)
            return json.loads(b) if js else b.decode("utf-8", "ignore")
        except Exception as e:
            err = e; time.sleep(2 * (i + 1))
    print("FAIL", url[:120], err, flush=True); return {} if js else ""
out = {}
for n, rid in enumerate(ids):
    acc = re.match(r"^(GSE\d+|PRJ[A-Z]+\d+|E-MTAB-\d+|CNP\d+|CRA\d+)", rid)
    acc = acc.group(1) if acc else rid
    rec = {"acc": acc, "pmid_geo": [], "soft": {}, "search": []}
    if acc.startswith("GSE"):
        s = fetch(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief", os.path.join(G, acc + ".soft"))
        time.sleep(0.34)
        get = lambda k: [l.split(" = ", 1)[1].strip() for l in s.splitlines() if l.startswith(f"!Series_{k} = ")]
        rec["soft"] = {"title": (get("title") or [""])[0], "submitted": (get("submission_date") or [""])[0], "contrib": get("contributor")[:6],
                       "institute": (get("contact_institute") or [""])[0], "pubmed": get("pubmed_id"), "design": " ".join(get("overall_design"))[:600]}
        rec["pmid_geo"] = sorted(set(rec["soft"]["pubmed"]) | set(p.strip() for p in series.get(acc, {}).get("pubmed", "").split(";") if p.strip()))
    if not rec["pmid_geo"]:
        q = f'"{acc}"'
        d = fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 15}),
                  os.path.join(C, "q_" + hashlib.md5(q.encode()).hexdigest() + "_g3.json"), js=True)
        for h in (d.get("resultList", {}) or {}).get("result", []):
            rec["search"].append([h.get("pmid", ""), h.get("pmcid", ""), h.get("pubYear", ""), h.get("authorString", "")[:120], h.get("title", "")[:160]])
        time.sleep(0.3)
    out[rid] = rec
    if n % 25 == 0: print(n, rid, len(rec["pmid_geo"]), len(rec["search"]), flush=True)
json.dump(out, open(os.path.join(C, "g3", "links.json"), "w"), indent=0)
print("done", len(out))
