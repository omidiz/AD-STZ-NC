# esummary (gds) for many GSE accessions -> JSON list. Usage: python3 -I gds_summaries.py LIST OUT.json
import sys, json, time, urllib.request, urllib.parse
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u):
    for i in range(6):
        try: return json.loads(urllib.request.urlopen(u, timeout=120).read().decode())
        except Exception: time.sleep(2 ** (i + 1))
    return {}
accs = [l.strip() for l in open(sys.argv[1]) if l.strip()]; rows = []
for i in range(0, len(accs), 100):
    ch = accs[i:i + 100]
    x = get(E + "esearch.fcgi?" + urllib.parse.urlencode({"db": "gds", "term": "(" + " OR ".join(a + "[ACCN]" for a in ch) + ") AND gse[ETYP]", "retmode": "json", "retmax": 500}))
    ids = x.get("esearchresult", {}).get("idlist", []); time.sleep(0.4)
    for k in range(0, len(ids), 200):
        j = get(E + "esummary.fcgi?" + urllib.parse.urlencode({"db": "gds", "id": ",".join(ids[k:k + 200]), "retmode": "json"})); time.sleep(0.4)
        for u in j.get("result", {}).get("uids", []):
            r = j["result"][u]
            if r.get("entrytype") != "GSE": continue
            rows.append({"GSE": r["accession"], "title": r["title"], "taxon": r["taxon"], "type": r["gdstype"], "n_samples": r["n_samples"],
                         "platform": "GPL" + r.get("gpl", "").replace(";", ";GPL"), "pubdate": r.get("pdat", ""),
                         "pubmed": ";".join(map(str, r.get("pubmedids", []))), "summary": r.get("summary", "").replace("\n", " ").replace("\t", " ")})
    print("done", i + len(ch), len(rows), flush=True)
json.dump(rows, open(sys.argv[2], "w")); print("total", len(rows))
