# Find papers linked to accessions (Europe PMC full-text search + PubMed), cache JSON results.
import json, os, sys, time, urllib.parse, urllib.request, hashlib
CACHE = sys.argv[1]
def get(url, tries=4):
    key = os.path.join(CACHE, "q_" + hashlib.md5(url.encode()).hexdigest() + ".json")
    if os.path.exists(key): return json.load(open(key))
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: d = json.loads(r.read().decode())
            json.dump(d, open(key, "w")); return d
        except Exception as e:
            err = e; time.sleep(2 * (i + 1))
    return {"error": str(err)}
Q = {"GSE303257": ['"GSE303257"', '"PRJNA1294624"'], "GSE142400": ['"GSE142400"'], "GSE319475": ['"GSE319475"', '"PRJNA1423509"'],
     "GSE291083": ['"GSE291083"'], "GSE280272": ['"GSE280272"'], "GSE59927": ['"GSE59927"'],
     "PRJCA024389": ['"PRJCA024389"'], "PRJCA018156": ['"PRJCA018156"'], "CRA007157": ['"CRA007157"', '"PRJCA009953"'],
     "PRJCA074229": ['"PRJCA074229"', '"CRA050070"'], "CRA016632": ['"CRA016632"', '"PRJCA026298"'],
     "PRJNA1521358": ['"PRJNA1521358"'], "PRJNA1533848": ['"PRJNA1533848"'], "SUPP:eLife24771-HIP": ['DOI:"10.7554/eLife.24771"']}
out = {}
for rec, qs in Q.items():
    hits = []
    for q in qs:
        d = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 25}))
        for h in d.get("resultList", {}).get("result", []):
            hits.append((q, h.get("pmid", ""), h.get("pmcid", ""), h.get("source", ""), h.get("pubYear", ""), h.get("title", "")[:150]))
        if "error" in d: hits.append((q, "ERR", d["error"][:80], "", "", ""))
        e = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "pubmed", "term": q.replace("DOI:", ""), "retmode": "json"}))
        for p in e.get("esearchresult", {}).get("idlist", []): hits.append((q, p, "", "PubMed-esearch", "", ""))
        time.sleep(0.4)
    out[rec] = hits
    print("==", rec); [print("   ", h) for h in hits]
json.dump(out, open(os.path.join(CACHE, "linked_papers.json"), "w"), indent=1)
