# Fetch PubMed XML (batched), Europe PMC core metadata (batched) and open full text (Europe PMC, then NCBI PMC efetch) for PMIDs.
# Cache: CACHE/papers/pm_<pmid>.xml, epmc_<pmid>.json, ft_<pmid>.xml. Usage: python3 -I s3_fetch_papers.py CACHE PMID1,PMID2,...
import json, os, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
CACHE = os.path.join(sys.argv[1], "papers"); os.makedirs(CACHE, exist_ok=True)
PMIDS = [p for p in sys.argv[2].split(",") if p]

def get(url, tries=3, retry500=False):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r: return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (404, 500) and not retry500: return b""
            time.sleep(3 * (i + 1))
        except Exception:
            time.sleep(3 * (i + 1))
    return None

todo = [p for p in PMIDS if not os.path.exists(f"{CACHE}/pm_{p}.xml")]
for i in range(0, len(todo), 100):          # PubMed, 100 per request
    chunk = todo[i:i + 100]
    b = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=" + ",".join(chunk), retry500=True)
    if not b: print("PubMed batch failed", chunk[:3], flush=True); continue
    for art in ET.fromstring(b).findall("PubmedArticle"):
        pm = art.findtext(".//PMID")
        open(f"{CACHE}/pm_{pm}.xml", "wb").write(b'<?xml version="1.0"?><PubmedArticleSet>' + ET.tostring(art) + b"</PubmedArticleSet>")
    time.sleep(0.5)
print("pubmed done", flush=True)
todo = [p for p in PMIDS if not os.path.exists(f"{CACHE}/epmc_{p}.json")]
for i in range(0, len(todo), 50):           # Europe PMC core metadata, 50 per request
    chunk = todo[i:i + 50]
    q = "(" + " OR ".join(f"EXT_ID:{p}" for p in chunk) + ") AND SRC:MED"
    b = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "core", "pageSize": 100}), retry500=True)
    if not b: print("EPMC batch failed", chunk[:3], flush=True); continue
    res = {r.get("pmid"): r for r in json.loads(b).get("resultList", {}).get("result", [])}
    for p in chunk:
        json.dump({"resultList": {"result": [res[p]] if p in res else []}}, open(f"{CACHE}/epmc_{p}.json", "w"))
    time.sleep(0.5)
print("epmc done", flush=True)
n_ft = 0
for p in PMIDS:                             # open-access full text only
    f = f"{CACHE}/ft_{p}.xml"
    if os.path.exists(f) and os.path.getsize(f) > 2000: n_ft += 1; continue
    try: r = (json.load(open(f"{CACHE}/epmc_{p}.json")).get("resultList", {}).get("result") or [{}])[0]
    except Exception: r = {}
    pmc = r.get("pmcid", "")
    if not pmc or r.get("isOpenAccess") != "Y": continue
    b = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML", tries=1)
    if not b or b"<body" not in b:
        b = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&retmode=xml&id={pmc[3:]}", tries=2)
        time.sleep(0.4)
    if b and b"<body" in b: open(f, "wb").write(b); n_ft += 1
    time.sleep(0.25)
print("done", len(PMIDS), "pmids;", n_ft, "full texts", flush=True)
