# BioProject title/description via NCBI E-utilities (metadata only). Usage: python3 bpdesc.py PRJ... 
import sys, time, json, urllib.request, urllib.parse
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(2 ** i)
for acc in sys.argv[1:]:
    ids = json.loads(get(E + "esearch.fcgi?" + urllib.parse.urlencode(dict(db="bioproject", term=acc, retmode="json"))))["esearchresult"]["idlist"]
    time.sleep(0.4)
    if not ids: print(f"== {acc}: not found"); continue
    s = json.loads(get(E + "esummary.fcgi?" + urllib.parse.urlencode(dict(db="bioproject", id=",".join(ids), retmode="json"))))["result"]
    time.sleep(0.4)
    for i in ids:
        d = s[i]
        print(f"== {acc} ({d.get('project_acc')}): {d.get('project_title')}\n   org={d.get('organism_name')} | submitter={d.get('submitter_organization')} | reg={d.get('registration_date')}\n   {d.get('project_description','')[:1500]}")
