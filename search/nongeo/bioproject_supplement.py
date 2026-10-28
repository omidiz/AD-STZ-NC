"""Supplement to sra_search.py: BioProject text search for projects whose SRA metadata does not name
the model or exposure (e.g. PRJNA1029816: SRA titles 'DSS_1', 'M_5'; ICV-STZ only in the BioProject
description). BioProject organism is often empty, so rodent words are searched in the text instead.
Projects already found through SRA are skipped; the rest are kept only if their SRA runs are rodent
RNA-seq / miRNA-seq / ncRNA-seq.  ->  ../2026-10-28_scoping/BP_rodent_projects.tsv (+ bp_counts.csv)
"""
import csv, re, sys
from datetime import datetime, timezone
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from eutil import call, search_all, summaries
from sra_search import parse, OUT, J

RW = '(mouse OR mice OR rat OR rats OR murine OR "Mus musculus" OR "Rattus norvegicus")'
F = "AND bioproject_sra[Filter] NOT bioproject_gds[Filter]"
Q = {
 "BP_E_AD_models": f'(Alzheimer* OR "APP/PS1" OR APPswe OR 5xFAD OR 3xTg OR Tg2576 OR "NL-G-F" OR P301S OR P301L OR PS19 OR rTg4510 OR tauopathy OR "amyloid beta" OR "beta-amyloid" OR Abeta) AND {RW} {F}',
 "BP_E2_STZ": f'(STZ OR streptozotocin) AND (intracerebroventricular OR icv OR "i.c.v." OR intracerebral OR Alzheimer* OR dementia OR "cognitive impairment") AND {RW} {F}',
 "BP_F_nicotine_smoke": f'(nicotine OR tobacco OR "cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vape OR vaping) AND {RW} {F}',
}
SRA_EXTRA = ("SRA_E2b_STZ_abbrev", '(STZ OR streptozotocin) AND (Alzheimer* OR intracerebroventricular OR icv OR "i.c.v." OR hippocamp* OR cognitive OR dementia) '
             'AND ("Mus musculus"[Organism] OR "Rattus norvegicus"[Organism]) AND ("rna seq"[Strategy] OR "mirna seq"[Strategy] OR "ncrna seq"[Strategy]) NOT sra_gds[Filter]')
RNA = {"RNA-Seq", "miRNA-Seq", "ncRNA-Seq"}

if __name__ == "__main__":
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    have = {r["bioproject"] for r in csv.DictReader(open(OUT + "SRA_rodent_projects.tsv"), delimiter="\t")}
    counts, cand = [], {}
    for stream, q in Q.items():
        n, ids = search_all("bioproject", q)
        counts.append({"stream": stream, "database": "BioProject (NCBI; INSDC)", "date_run": now, "filters": "text rodent words; bioproject_sra NOT bioproject_gds", "count": n, "query": q})
        for uid, d in summaries("bioproject", ids).items():
            c = cand.setdefault(d["project_acc"], {"uid": uid, "d": d, "streams": set()}); c["streams"].add(stream)
    n, ids = search_all("sra", SRA_EXTRA[1])
    counts.append({"stream": SRA_EXTRA[0], "database": "SRA (NCBI; INSDC incl. ENA/DDBJ)", "date_run": now, "filters": "rodent organism + RNA strategies; NOT sra_gds", "count": n, "query": SRA_EXTRA[1]})
    for uid, s in summaries("sra", ids).items():
        bp = parse(s["expxml"])["bioproject"]
        if bp and bp not in cand:
            r = search_all("bioproject", f"{bp}[Project Accession]")[1]
            if r: cand[bp] = {"uid": r[0], "d": summaries("bioproject", r)[r[0]], "streams": set()}
        if bp in cand: cand[bp]["streams"].add(SRA_EXTRA[0])
    rows = []
    for acc, c in sorted(cand.items()):
        if acc in have: continue
        n, ids = search_all("sra", f"{acc}[BioProject]")
        exps = [parse(s["expxml"]) for s in summaries("sra", ids[:60]).values()] if ids else []
        strat = {e["strategy"] for e in exps}; org = {e["organism"] for e in exps}
        if not (strat & RNA) or not (org & {"Mus musculus", "Rattus norvegicus"}): continue
        pm = [l for ls in call("elink", dbfrom="bioproject", db="pubmed", id=c["uid"]).get("linksets", []) for x in ls.get("linksetdbs", []) for l in x.get("links", [])]
        d = c["d"]
        rows.append({"bioproject": acc, "streams": J(c["streams"]), "title": d.get("project_title", ""), "description": re.sub(r"\s+", " ", d.get("project_description", ""))[:3000],
                     "organisms": J(org), "strategies": J(strat), "n_experiments": n, "sra_studies": J({e["study"] for e in exps}),
                     "submitter": d.get("submitter_organization", ""), "registration_date": d.get("registration_date", "")[:10], "project_data_type": d.get("project_data_type", ""),
                     "linked_GSE": "", "pubmed": ";".join(pm), "example_experiments": " | ".join(sorted({e["exp_title"] for e in exps})[:6])})
    with open(OUT + "BP_rodent_projects.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    with open(OUT + "bp_counts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0])); w.writeheader(); w.writerows(counts)
    print("candidates:", len(cand), "| new rodent RNA projects:", len(rows), file=sys.stderr)
