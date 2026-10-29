# Pick the probable primary paper among accession-search hits (records without a GEO PMID). Rule: an author surname matches a GEO
# contributor and the paper is not older than the submission year - 1; for non-GEO records, a single hit that is not a re-analysis.
import json, os, re, sys
C = os.path.join(sys.argv[1], "s3cache")
links = json.load(open(os.path.join(C, "g3", "links.json")))
REANAL = re.compile(r"bioinformatic|meta-analys|machine learning|hub gene|integrat\w* analys|network analys|identif\w+ (of )?(key|hub|potential|diagnostic)|"
                    r"database|signature|deconvolution|in silico|drug repurpos|systematic review|re-?analys|benchmark", re.I)
chosen, report = {}, []
for rid, L in links.items():
    if L.get("pmid_geo") or not L.get("search"): continue
    so = L.get("soft", {}); sub = re.search(r"(\d{4})", so.get("submitted", "")); yr = int(sub.group(1)) if sub else 0
    surn = {c.split(",")[-1].strip().lower() for c in so.get("contrib", []) if c.split(",")[-1].strip()}
    picks = []
    for pm, pmc, y, au, ti in L["search"]:
        if not pm: continue
        y = int(y) if str(y).isdigit() else 0
        au_l = au.lower()
        if surn and any(re.search(r"\b" + re.escape(s) + r"\b", au_l) for s in surn) and y >= yr - 1 and not REANAL.search(ti): picks.append(pm)
    if not surn and len([h for h in L["search"] if h[0]]) == 1 and not REANAL.search(L["search"][0][4]): picks.append(L["search"][0][0])
    if picks: chosen[rid] = picks[:2]
    report.append((rid, picks[:2], [(h[0], h[2], h[4][:70]) for h in L["search"][:3]]))
json.dump(chosen, open(os.path.join(C, "g3", "chosen.json"), "w"), indent=0)
print(len(chosen), "records with a chosen paper;", sum(1 for r in report if not r[1]), "with hits but none chosen")
for rid, p, h in report:
    if not p: print("  none chosen:", rid, h)
