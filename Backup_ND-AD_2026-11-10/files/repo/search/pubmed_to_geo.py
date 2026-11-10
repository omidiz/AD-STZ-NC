"""PubMed search -> linked GEO series (elink pubmed->gds), for datasets whose GEO text lacks model/exposure terms."""
import sys, re, time, json, csv, urllib.parse, urllib.request
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u, p):
    for i in range(5):
        try: return urllib.request.urlopen(u + "?" + urllib.parse.urlencode(p), timeout=120).read().decode()
        except Exception: time.sleep(2 ** (i + 1))
    raise RuntimeError(u)
PQ = {
 "PM_E_ICV_STZ": '(streptozotocin[tiab]) AND (intracerebroventricular[tiab] OR icv[tiab] OR "i.c.v."[tiab]) AND (transcriptom*[tiab] OR "RNA-seq"[tiab] OR "RNA sequencing"[tiab] OR microarray[tiab] OR "gene expression profil*"[tiab])',
 "PM_F_nicotine_rodent": '(nicotine[tiab]) AND (mice[tiab] OR mouse[tiab] OR rat[tiab] OR rats[tiab]) AND (brain[tiab] OR hippocamp*[tiab] OR cortex[tiab] OR accumbens[tiab] OR striatum[tiab] OR habenula[tiab] OR "ventral tegmental"[tiab] OR amygdala[tiab]) AND (transcriptom*[tiab] OR "RNA-seq"[tiab] OR "RNA sequencing"[tiab] OR microarray[tiab] OR "gene expression profil*"[tiab])',
}
if __name__ == "__main__":
    out = sys.argv[1]; rows = []
    for k, q in PQ.items():
        x = get(E + "esearch.fcgi", {"db": "pubmed", "term": q, "retmax": 10000})
        pm = re.findall(r"<Id>(\d+)</Id>", x); time.sleep(0.4)
        gds = set()
        for i in range(0, len(pm), 200):
            y = get(E + "elink.fcgi", {"dbfrom": "pubmed", "db": "gds", "id": ",".join(pm[i:i+200]), "retmode": "json"})
            for ls in json.loads(y).get("linksets", []):
                for db in ls.get("linksetdbs", []): gds.update(db.get("links", []))
            time.sleep(0.4)
        gse = set()
        ids = sorted(gds)
        for i in range(0, len(ids), 300):
            j = json.loads(get(E + "esummary.fcgi", {"db": "gds", "id": ",".join(ids[i:i+300]), "retmode": "json"}))
            for u in j["result"]["uids"]:
                r = j["result"][u]
                if r.get("entrytype") == "GSE": rows.append({"stream": k, "GSE": "GSE" + r["gse"], "taxon": r.get("taxon",""), "type": r.get("gdstype",""), "n_samples": r.get("n_samples",""), "title": r.get("title",""), "pubmed": ";".join(map(str, r.get("pubmedids", []))), "summary": r.get("summary","").replace("\n"," ")}); gse.add(r["gse"])
            time.sleep(0.4)
        print(k, "pubmed:", len(pm), "linked GSE:", len(gse))
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
