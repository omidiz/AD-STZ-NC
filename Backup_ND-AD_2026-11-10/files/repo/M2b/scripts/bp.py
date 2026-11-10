import json, sys, time, urllib.parse, urllib.request
sys.path.insert(0, '.')
from geo import get, E
def run(db, term, label):
    u = E + "esearch.fcgi?" + urllib.parse.urlencode({"db": db, "term": term, "retmax": 300, "retmode": "json"})
    j = json.loads(get(u))["esearchresult"]; ids = j["idlist"]
    out = []
    for i in range(0, len(ids), 100):
        u = E + "esummary.fcgi?" + urllib.parse.urlencode({"db": db, "id": ",".join(ids[i:i+100]), "retmode": "json"})
        r = json.loads(get(u))["result"]; out += [r[k] for k in r["uids"]]; time.sleep(0.4)
    json.dump({"term": term, "count": j["count"], "results": out}, open(f"{db}_{label}.json", "w"), indent=1)
    print(db, label, j["count"])
run("bioproject", '(streptozotocin OR streptozocin OR STZ) AND (intracerebroventricular OR icv OR alzheimer OR hippocampus OR hippocampal)', "STZ")
run("bioproject", 'nicotine AND (hippocampus OR hippocampal)', "NIC_hip")
run("bioproject", 'PRJNA1533848 OR PRJNA1521358 OR PRJNA1149930 OR PRJNA1185735', "check")
