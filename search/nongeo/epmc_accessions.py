# Search completion (2026-10-29), Europe PMC accession mining (S-74 re-run). Run with python3 -I; output stays outside the repository.
# Europe PMC accession mining (S-74 re-run). Usage: python3 -I epmc_accessions.py OUTDIR
# 1) search queries -> article list (cursorMark paging); 2) annotations API (Accession Numbers) per article; 3) TSV of accessions.
import sys, os, json, time, re, urllib.request, urllib.parse, datetime
out = sys.argv[1]
B = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
A = "https://www.ebi.ac.uk/europepmc/annotations_api/annotationsByArticleIds?"
def get(u, tries=6):
    for i in range(tries):
        try: return json.loads(urllib.request.urlopen(u, timeout=90).read())
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(2 ** (i + 1))
def ta(x): return f"(TITLE:{x} OR ABSTRACT:{x})"
ACC = "(ACCESSION_TYPE:geo OR ACCESSION_TYPE:arrayexpress OR ACCESSION_TYPE:bioproject OR ACCESSION_TYPE:gen OR ACCESSION_TYPE:biosample)"
ROD = "(mouse OR mice OR rat OR rats OR murine OR rodent*)"
BR = ('(brain OR hippocamp* OR cortex OR cortical OR prefrontal OR accumbens OR striatum OR striatal OR "ventral tegmental" OR habenula '
      'OR amygdala OR hypothalam* OR cerebell* OR microglia OR astrocyte*)')
OM = ('(transcriptom* OR "RNA-seq" OR "RNA sequencing" OR microarray OR "gene expression profil*" OR "single-cell" OR "single-nucleus" '
      'OR scRNA OR snRNA OR miRNA OR microRNA)')
SMOKE = '("cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vaping OR "smoke exposure")'
AD = ('(Alzheimer* OR "APP/PS1" OR APPswe OR 5xFAD OR 5XFAD OR 3xTg OR "3xTg-AD" OR Tg2576 OR tauopathy OR P301S OR P301L OR PS19 '
      'OR rTg4510 OR "NL-G-F" OR APPPS1 OR "amyloid beta" OR "amyloid-beta" OR "beta-amyloid")')
Q = {
 "EPMC_F_nicotine": f"nicotine AND {ROD} AND {BR} AND {OM} AND {ACC}",
 "EPMC_F2_smoke_vapour": f"{SMOKE} AND {ROD} AND {BR} AND {OM} AND {ACC}",
 "EPMC_E2_ICV_STZ": f'streptozotocin AND (intracerebroventricular OR icv OR "i.c.v." OR "sporadic Alzheimer*") AND {ROD} AND {OM} AND {ACC}',
 "EPMC_E_AD_models_TA": f"{ta(AD)} AND {ta(ROD)} AND {OM} AND {ACC}",
}
now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
arts, log = {}, []
for name, q in Q.items():
    cur, n, hit = "*", 0, None
    while True:
        j = get(B + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 1000, "resultType": "lite", "cursorMark": cur}))
        hit = j.get("hitCount")
        res = j.get("resultList", {}).get("result", [])
        for r in res:
            k = ("MED:" + r["pmid"]) if r.get("pmid") else ("PMC:" + r["pmcid"]) if r.get("pmcid") else (r.get("source", "") + ":" + r.get("id", ""))
            a = arts.setdefault(k, {"title": r.get("title", ""), "year": r.get("pubYear", ""), "pmid": r.get("pmid", ""), "pmcid": r.get("pmcid", ""), "queries": set()})
            a["queries"].add(name)
        n += len(res)
        nxt = j.get("nextCursorMark")
        if not res or not nxt or nxt == cur: break
        cur = nxt; time.sleep(0.3)
    log.append((name, now, hit, n, q)); print(name, hit, n, flush=True)
json.dump({k: {**v, "queries": sorted(v["queries"])} for k, v in arts.items()}, open(os.path.join(out, "articles.json"), "w"))
with open(os.path.join(out, "search_log.tsv"), "w") as w:
    w.write("stream\tdate_run\thitCount\tretrieved\tquery\n")
    for r in log: w.write("\t".join(map(str, r)) + "\n")
keys = sorted(arts); rows = []
for i in range(0, len(keys), 8):
    chunk = keys[i:i + 8]
    try:
        j = get(A + urllib.parse.urlencode({"articleIds": ",".join(chunk), "type": "Accession Numbers", "format": "JSON"}))
    except Exception as e:
        print("annot fail", chunk, e, flush=True); continue
    for art in j:
        k = f'{art.get("source")}:{art.get("extId")}'
        for an in art.get("annotations", []):
            uri = ";".join(t.get("uri", "") for t in an.get("tags", []))
            rows.append((k, art.get("pmcid", "") or "", an.get("exact", ""), uri, (an.get("section") or "").split(" (")[0]))
    if (i // 8) % 50 == 0: print("annot", i, len(rows), flush=True)
    time.sleep(0.15)
with open(os.path.join(out, "accessions.tsv"), "w") as w:
    w.write("article\tpmcid\texact\turi\tsection\n")
    for r in rows: w.write("\t".join(x.replace("\t", " ").replace("\n", " ") for x in r) + "\n")
print("done articles", len(arts), "annotations", len(rows), flush=True)
