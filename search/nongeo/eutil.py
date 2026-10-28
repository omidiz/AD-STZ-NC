"""Small NCBI E-utilities helper (JSON; retries; polite rate)."""
import json, time, urllib.parse, urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def call(tool, **params):
    params.setdefault("retmode", "json")
    url = E + tool + ".fcgi?" + urllib.parse.urlencode(params)
    for i in range(5):
        try:
            time.sleep(0.35)
            raw = urllib.request.urlopen(url, timeout=90).read().decode()
            return json.loads(raw) if params["retmode"] == "json" else raw
        except Exception as e:
            err = e; time.sleep(2 ** i)
    raise RuntimeError(f"{tool} failed: {err}")

def search_all(db, term, batch=500):
    """Return (count, idlist) for a query, paging through results."""
    r = call("esearch", db=db, term=term, retmax=0)["esearchresult"]
    n = int(r["count"]); ids = []
    for start in range(0, n, batch):
        ids += call("esearch", db=db, term=term, retmax=batch, retstart=start)["esearchresult"]["idlist"]
    return n, ids

def summaries(db, ids, batch=200):
    out = {}
    for i in range(0, len(ids), batch):
        r = call("esummary", db=db, id=",".join(ids[i:i + batch]))["result"]
        out.update({k: v for k, v in r.items() if k != "uids"})
    return out
