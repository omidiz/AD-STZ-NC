# Find papers that cite repository accessions (Europe PMC full-text search + PubMed), cache JSON results.
# Usage: python3 -I s3_find_papers.py CACHE_DIR OUT_JSON "REC=ACC1,ACC2" ["REC2=ACC3"] ...
import json, os, sys, time, urllib.parse, urllib.request, hashlib
CACHE, OUT = sys.argv[1], sys.argv[2]
def get(url, tries=4):
    key = os.path.join(CACHE, "q_" + hashlib.md5(url.encode()).hexdigest() + ".json")
    if os.path.exists(key): return json.load(open(key))
    err = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: d = json.loads(r.read().decode())
            json.dump(d, open(key, "w")); return d
        except Exception as e:
            err = e; time.sleep(2 * (i + 1))
    return {"error": str(err)}
out = {}
for arg in sys.argv[3:]:
    rec, _, accs = arg.partition("=")
    hits = []
    for acc in accs.split(","):
        q = f'"{acc}"'
        d = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 25}))
        for h in d.get("resultList", {}).get("result", []):
            hits.append((acc, h.get("pmid", ""), h.get("pmcid", ""), h.get("source", ""), h.get("pubYear", ""), h.get("title", "")[:140]))
        if "error" in d: hits.append((acc, "ERR", d["error"][:80], "", "", ""))
        time.sleep(0.4)
        e = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "pubmed", "term": acc, "retmode": "json"}))
        for p in e.get("esearchresult", {}).get("idlist", []): hits.append((acc, p, "", "PubMed-esearch", "", ""))
        time.sleep(0.4)
    out[rec] = hits
    print("==", rec); [print("   ", h) for h in hits[:8]]
json.dump(out, open(OUT, "w"), indent=1)
