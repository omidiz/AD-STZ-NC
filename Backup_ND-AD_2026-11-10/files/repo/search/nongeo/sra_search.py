"""Rodent transcriptomic data outside GEO: NCBI SRA (INSDC — includes ENA and DDBJ submissions).

SRA is searched instead of BioProject because many SRA-only BioProjects carry no organism
(e.g. PRJNA1175674 is registered as 'Multispecies / Genome'); sample organism and library
strategy are reliable in SRA. GEO-linked experiments are removed with NOT sra_gds[Filter].
Hits (SRX) are grouped by BioProject; one BioProject = one record for screening.
Usage: python3 sra_search.py  ->  ../2026-10-28_scoping/SRA_rodent_projects.tsv (+ sra_counts.csv)
"""
import csv, re, sys
from datetime import datetime, timezone
from xml.etree import ElementTree as ET
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from eutil import call, search_all, summaries

ROD = '("Mus musculus"[Organism] OR "Rattus norvegicus"[Organism])'
STRAT = '("rna seq"[Strategy] OR "mirna seq"[Strategy] OR "ncrna seq"[Strategy])'
BRAIN = '(brain OR hippocamp* OR cortex OR prefrontal OR accumbens OR striatum OR "ventral tegmental" OR habenula OR amygdala OR midbrain)'
NOGEO = "NOT sra_gds[Filter]"
Q = {
 "SRA_E_AD_models": f'(Alzheimer* OR "APP/PS1" OR APPswe OR 5xFAD OR 3xTg OR Tg2576 OR "NL-G-F" OR P301S OR P301L OR PS19 OR rTg4510 OR tauopathy OR tau OR "amyloid beta" OR "beta-amyloid" OR Abeta) AND {ROD} AND {STRAT} {NOGEO}',
 "SRA_E2_STZ": f'streptozotocin AND {ROD} AND {STRAT} {NOGEO}',
 "SRA_F_nicotine_smoke": f'(nicotine OR "nicotine withdrawal" OR "nicotine self-administration" OR tobacco OR "cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vape OR vaping) AND {ROD} AND {STRAT} {NOGEO}',
 "SRA_F2_CPP_aerosol_brain": f'("conditioned place preference" OR aerosol) AND {BRAIN} AND {ROD} AND {STRAT} {NOGEO}',
}
OUT = __file__.rsplit("/", 2)[0] + "/2026-10-28_scoping/"
J = lambda xs: ";".join(sorted(x for x in xs if x))

def parse(expxml):
    x = ET.fromstring("<r>" + expxml + "</r>")
    g = lambda path, attr=None: (x.find(path).get(attr) if attr else (x.find(path).text or "")) if x.find(path) is not None else ""
    return {"exp_title": g("Summary/Title"), "center": g("Submitter", "center_name"), "study": g("Study", "acc"), "study_name": g("Study", "name"),
            "organism": g("Organism", "ScientificName"), "strategy": g("Library_descriptor/LIBRARY_STRATEGY"), "bioproject": g("Bioproject"),
            "platform": g("Summary/Platform", "instrument_model")}

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    P, counts = {}, []
    for stream, q in Q.items():
        n, ids = search_all("sra", q)
        counts.append({"stream": stream, "database": "SRA (NCBI; INSDC incl. ENA/DDBJ)", "date_run": now, "filters": "rodent organism + RNA strategies; NOT sra_gds", "count": n, "query": q})
        print(stream, n, file=sys.stderr)
        for uid, s in summaries("sra", ids).items():
            e = parse(s["expxml"]); bp = e["bioproject"] or e["study"]
            p = P.setdefault(bp, {"bioproject": bp, "streams": set(), "studies": set(), "study_names": set(), "organisms": set(), "strategies": set(),
                                  "centers": set(), "n_exp": set(), "exp_titles": []})
            p["streams"].add(stream); p["studies"].add(e["study"]); p["study_names"].add(e["study_name"]); p["organisms"].add(e["organism"])
            p["strategies"].add(e["strategy"]); p["centers"].add(e["center"]); p["n_exp"].add(uid)
            if len(p["exp_titles"]) < 6 and e["exp_title"] not in p["exp_titles"]: p["exp_titles"].append(e["exp_title"])
    # BioProject details, GEO and PubMed links
    acc2uid = {}
    accs = [a for a in P if a.startswith("PRJ")]
    for i in range(0, len(accs), 100):
        term = " OR ".join(f"{a}[Project Accession]" for a in accs[i:i + 100])
        for uid in search_all("bioproject", term)[1]: acc2uid[uid] = None
    bps = summaries("bioproject", list(acc2uid))
    by_acc = {d["project_acc"]: (uid, d) for uid, d in bps.items()}
    def links(uid, db):
        r = call("elink", dbfrom="bioproject", db=db, id=uid)
        return [l for ls in r.get("linksets", []) for d in ls.get("linksetdbs", []) for l in d.get("links", [])]
    rows = []
    for acc, p in sorted(P.items()):
        uid, d = by_acc.get(acc, ("", {}))
        gds = links(uid, "gds") if uid else []
        gse = []
        if gds:
            gs = summaries("gds", gds)
            gse = sorted({v.get("accession", "") for v in gs.values() if v.get("accession", "").startswith("GSE")})
        pm = links(uid, "pubmed") if uid else []
        rows.append({"bioproject": acc, "streams": J(p["streams"]), "title": d.get("project_title", "") or "; ".join(sorted(x for x in p["study_names"] if x)),
                     "description": re.sub(r"\s+", " ", d.get("project_description", ""))[:3000], "organisms": J(p["organisms"]),
                     "strategies": J(p["strategies"]), "n_experiments": len(p["n_exp"]), "sra_studies": J(p["studies"]),
                     "submitter": d.get("submitter_organization", "") or J(p["centers"]), "registration_date": d.get("registration_date", "")[:10],
                     "project_data_type": d.get("project_data_type", ""), "linked_GSE": ";".join(gse), "pubmed": ";".join(pm),
                     "example_experiments": " | ".join(p["exp_titles"])})
    with open(OUT + "SRA_rodent_projects.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    with open(OUT + "sra_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("projects:", len(rows), "| with GEO link:", sum(1 for r in rows if r["linked_GSE"]), file=sys.stderr)
