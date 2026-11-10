import json, sys, time, urllib.parse, urllib.request
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    for i in range(4):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode()
        except Exception as e:
            time.sleep(2 ** i)
    raise RuntimeError(url)
def esearch(db, term, retmax=500):
    u = E + "esearch.fcgi?" + urllib.parse.urlencode({"db": db, "term": term, "retmax": retmax, "retmode": "json"})
    j = json.loads(get(u))["esearchresult"]
    return int(j["count"]), j["idlist"]
def esummary(db, ids):
    out = []
    for i in range(0, len(ids), 100):
        u = E + "esummary.fcgi?" + urllib.parse.urlencode({"db": db, "id": ",".join(ids[i:i+100]), "retmode": "json"})
        j = json.loads(get(u))["result"]
        out += [j[k] for k in j["uids"]]
        time.sleep(0.4)
    return out
if __name__ == "__main__":
    label, term = sys.argv[1], sys.argv[2]
    n, ids = esearch("gds", term)
    rows = esummary("gds", ids) if ids else []
    res = [{"acc": r.get("accession"), "title": r.get("title"), "taxon": r.get("taxon"), "n": r.get("n_samples"), "type": r.get("gdstype"), "pdat": r.get("pdat"), "pmids": r.get("pubmedids"), "summary": r.get("summary", "")[:600]} for r in rows]
    json.dump({"label": label, "term": term, "count": n, "results": res}, open(f"geo_{label}.json", "w"), indent=1)
    print(label, n)
