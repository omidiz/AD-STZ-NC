"""Fetch GEO series summaries (esummary) for one search stream; write a TSV for screening."""
import sys, json, time, re, csv, urllib.parse, urllib.request
sys.path.insert(0, ".")
from run_geo_counts import Q

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url, params):
    u = url + "?" + urllib.parse.urlencode(params)
    for i in range(5):
        try: return urllib.request.urlopen(u, timeout=120).read().decode()
        except Exception: time.sleep(2 ** (i + 1))
    raise RuntimeError(u)

stream, out = sys.argv[1], sys.argv[2]
x = get(E + "esearch.fcgi", {"db": "gds", "term": Q[stream], "usehistory": "y", "retmax": 0})
n = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
we = re.search(r"<WebEnv>(\S+)</WebEnv>", x).group(1); qk = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
rows = []
for start in range(0, n, 100):
    for _try in range(4):
        j = json.loads(get(E + "esummary.fcgi", {"db": "gds", "query_key": qk, "WebEnv": we, "retstart": start, "retmax": 100, "retmode": "json"}))
        if "result" in j: break
        time.sleep(3 * (_try + 1))
    for uid in j["result"]["uids"]:
        r = j["result"][uid]
        rows.append({"GSE": "GSE" + r.get("gse", ""), "stream": stream, "title": r.get("title", ""),
                     "taxon": r.get("taxon", ""), "type": r.get("gdstype", ""), "n_samples": r.get("n_samples", ""),
                     "platform": "GPL" + r.get("gpl", "").replace(";", ";GPL"), "pubdate": r.get("pdat", ""),
                     "pubmed": ";".join(map(str, r.get("pubmedids", []))), "summary": r.get("summary", "").replace("\n", " ")})
    time.sleep(0.5)
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
print(stream, n, len(rows))
