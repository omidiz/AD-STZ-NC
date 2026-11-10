# PubMed keyword search: top hits with year, first author, title. Usage: python3 -I pmsearch.py "LABEL=query" ...
import sys, time, json, urllib.request, urllib.parse
def get(u):
    for i in range(4):
        try: return json.load(urllib.request.urlopen(u, timeout=60))
        except urllib.error.HTTPError as e:
            if e.code != 429: raise
            time.sleep(2 * (i + 1))
    raise RuntimeError('NCBI rate limit')
for arg in sys.argv[1:]:
    lab, q = arg.split("=", 1)
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "pubmed", "term": q, "retmax": 6, "retmode": "json", "sort": "relevance"})
    ids = get(u)["esearchresult"]["idlist"]; time.sleep(0.4)
    print(f"== {lab}: {q} -> {len(ids)}")
    if not ids: continue
    s = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids), "retmode": "json"}))["result"]
    for i in ids:
        r = s[i]; print(f"   {i} {r.get('pubdate','')[:4]} {(r.get('authors') or [{}])[0].get('name','')} | {r.get('source','')} | {r.get('title','')[:120]}")
    time.sleep(0.4)
