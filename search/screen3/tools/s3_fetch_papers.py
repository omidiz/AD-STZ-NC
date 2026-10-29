# Fetch PubMed XML + Europe PMC core metadata + full-text XML (OA) for a list of PMIDs; cache under CACHE/papers/.
import json, os, sys, time, urllib.parse, urllib.request
CACHE = os.path.join(sys.argv[1], "papers"); os.makedirs(CACHE, exist_ok=True)
PMIDS = sys.argv[2].split(",")
def fetch(url, path, binary=False, tries=4):
    if os.path.exists(path): return open(path, "rb").read()
    err = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r: b = r.read()
            open(path, "wb").write(b); return b
        except urllib.error.HTTPError as e:
            if e.code == 404: open(path, "wb").write(b""); return b""
            err = e; time.sleep(3 * (i + 1))
        except Exception as e:
            err = e; time.sleep(3 * (i + 1))
    print("FAIL", url, err); return None
for p in PMIDS:
    fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id={p}", f"{CACHE}/pm_{p}.xml")
    core = fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": f"EXT_ID:{p} AND SRC:MED", "format": "json", "resultType": "core"}), f"{CACHE}/epmc_{p}.json")
    r = (json.loads(core or b"{}").get("resultList", {}).get("result") or [{}])[0]
    pmc = r.get("pmcid", ""); oa = r.get("isOpenAccess", ""); inpmc = r.get("inPMC", "")
    ft = b""
    if pmc:
        ft = fetch(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML", f"{CACHE}/ft_{p}.xml") or b""
    print(p, "|", r.get("journalInfo", {}).get("journal", {}).get("medlineAbbreviation", ""), r.get("pubYear", ""), "| pmc", pmc, "oa", oa, "inPMC", inpmc, "| fulltext bytes", len(ft), "|", r.get("title", "")[:90])
    time.sleep(0.35)
