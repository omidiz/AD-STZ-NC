"""Literature route (protocol Appendix A, E/F-lit), extended beyond GEO: PubMed papers on rodent ICV-STZ,
nicotine and smoke/vapour transcriptomics -> linked BioProjects (elink pubmed->bioproject).
-> ../2026-10-28_scoping/PM_rodent_bioprojects.tsv (+ pm_counts.csv)
"""
import csv, re, sys
from datetime import datetime, timezone
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from eutil import call, search_all, summaries
from sra_search import parse, OUT, J

OM = '(transcriptom*[tiab] OR "RNA-seq"[tiab] OR "RNA sequencing"[tiab] OR microarray[tiab] OR "gene expression profil*"[tiab] OR "single-cell"[tiab] OR "single-nucleus"[tiab] OR miRNA[tiab] OR microRNA[tiab])'
ROD = '(mice[tiab] OR mouse[tiab] OR rat[tiab] OR rats[tiab])'
BR = '(brain[tiab] OR hippocamp*[tiab] OR cortex[tiab] OR prefrontal[tiab] OR accumbens[tiab] OR striatum[tiab] OR habenula[tiab] OR "ventral tegmental"[tiab] OR amygdala[tiab])'
PQ = {
 "PMBP_E_ICV_STZ": f'(streptozotocin[tiab] OR STZ[tiab]) AND (intracerebroventricular[tiab] OR icv[tiab] OR "i.c.v."[tiab] OR "sporadic Alzheimer*"[tiab]) AND {OM}',
 "PMBP_F_nicotine": f'nicotine[tiab] AND {ROD} AND {BR} AND {OM}',
 "PMBP_F2_smoke_vapour": f'("cigarette smoke"[tiab] OR "tobacco smoke"[tiab] OR "e-cigarette*"[tiab] OR "electronic cigarette*"[tiab] OR vaping[tiab] OR vapor[tiab] OR vapour[tiab]) AND {ROD} AND {BR} AND {OM}',
}

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    have = set()
    for f in ["SRA_rodent_projects.tsv", "BP_rodent_projects.tsv"]:
        have |= {r["bioproject"] for r in csv.DictReader(open(OUT + f), delimiter="\t")}
    links, counts = {}, []
    for stream, q in PQ.items():
        n, pm = search_all("pubmed", q)
        nb = 0
        for i in range(0, len(pm), 200):
            r = call("elink", dbfrom="pubmed", db="bioproject", id=",".join(pm[i:i + 200]), cmd="neighbor")
            for ls in r.get("linksets", []):
                src = ls.get("ids", [""])[0]
                for d in ls.get("linksetdbs", []):
                    for l in d.get("links", []):
                        links.setdefault(l, {"pmids": set(), "streams": set()}); links[l]["pmids"].add(src); links[l]["streams"].add(stream); nb += 1
        counts.append({"stream": stream, "database": "PubMed → BioProject (elink)", "date_run": now, "filters": "[tiab]; linked BioProjects only",
                       "count": f"{n} papers; {nb} links", "query": q})
        print(stream, n, nb, file=sys.stderr)
    bps = summaries("bioproject", list(links)) if links else {}
    rows = []
    for uid, d in sorted(bps.items(), key=lambda x: x[1]["project_acc"]):
        acc = d["project_acc"]
        n, ids = search_all("sra", f"{acc}[BioProject]")
        exps = [parse(s["expxml"]) for s in summaries("sra", ids[:60]).values()] if ids else []
        gds = [l for ls in call("elink", dbfrom="bioproject", db="gds", id=uid).get("linksets", []) for x in ls.get("linksetdbs", []) for l in x.get("links", [])]
        rows.append({"bioproject": acc, "streams": J(links[uid]["streams"]), "pubmed": ";".join(sorted(links[uid]["pmids"])), "title": d.get("project_title", ""),
                     "description": re.sub(r"\s+", " ", d.get("project_description", ""))[:3000], "organisms": J({e["organism"] for e in exps}),
                     "strategies": J({e["strategy"] for e in exps}), "n_experiments": n, "geo_linked": "yes" if gds else "",
                     "already_found": "yes" if acc in have else "", "registration_date": d.get("registration_date", "")[:10],
                     "example_experiments": " | ".join(sorted({e["exp_title"] for e in exps})[:6])})
    with open(OUT + "PM_rodent_bioprojects.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    with open(OUT + "pm_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("linked BioProjects:", len(rows), "| not GEO, not already found:", sum(1 for r in rows if not r["geo_linked"] and not r["already_found"]), file=sys.stderr)
