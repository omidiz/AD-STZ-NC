"""H0f - human arm, phase P0 (protocol 14): sequencing cohorts in SRA that have NO GEO series (metadata only).
Some projects deposit reads in SRA with sample attributes in BioSample but never make a GEO series, so H0 cannot see them.
Search: NCBI BioSample, human samples linked to SRA and NOT to GEO, whose record mentions smoking or Alzheimer's disease.
Every sample's attributes are classified with the H0 rules (H0_feasibility.describe); samples are grouped by BioProject; for every
BioProject that reaches >= 2 v 2 in brain or blood, the SRA library strategy is read (RNA-seq or not).
No reads or expression data are downloaded.
Run from the repository root:   python analysis/human/H0f_sra_biosample.py
Outputs (commit): analysis/human/H0f_projects.tsv (BioProjects with counts and library strategies) and H0f_summary.txt."""
import collections, json, os, re, sys, time, urllib.parse
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE); sys.path.insert(0, HERE + "../../search")
import H0_feasibility as H  # noqa: E402

E = H.E
QUERIES = {"smoking": '(smoking OR smoker OR smokers OR nonsmoker OR tobacco OR cigarette OR nicotine) AND "Homo sapiens"[Organism] '
                      'AND biosample sra[filter] NOT biosample gds[filter]',
           "AD": '(alzheimer OR alzheimers OR "mild cognitive impairment") AND "Homo sapiens"[Organism] AND biosample sra[filter] NOT biosample gds[filter]'}


def search_ids(term):
    x = H.get(E + "esearch.fcgi", {"db": "biosample", "term": term, "usehistory": "y", "retmax": 0})
    n = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
    we = re.search(r"<WebEnv>(\S+)</WebEnv>", x).group(1); qk = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
    return n, we, qk


def summaries(we, qk, n):
    for start in range(0, n, 400):
        for t in range(10):
            try:
                j = json.loads(H.get(E + "esummary.fcgi", {"db": "biosample", "query_key": qk, "WebEnv": we, "retstart": start, "retmax": 400,
                                                           "retmode": "json"}))
                yield from (j["result"][u] for u in j["result"]["uids"]); break
            except Exception:  # noqa: BLE001
                time.sleep(3 * (t + 1))
        time.sleep(0.4)


def parse(rec):
    """BioSample docsum -> (bioproject, sample dict in the H0 format)."""
    try:
        x = ET.fromstring(rec.get("sampledata", ""))
    except ET.ParseError:
        return "", None
    ch = [((a.get("attribute_name") or a.get("harmonized_name") or "").lower().replace("_", " "), (a.text or "").strip()) for a in x.iter("Attribute")]
    bp = next((l.get("label") or l.text for l in x.iter("Link") if l.get("target") == "bioproject"), "") or ""
    title = (x.findtext("Description/Title") or rec.get("title", "") or "")
    src = next((v for k, v in ch if k in ("tissue", "cell type", "source name", "isolation source", "organism part", "body site")), "")
    desc = " ".join(p.text or "" for p in x.iter("Paragraph"))[:400]
    return bp, {"uid": rec.get("uid", ""), "org_name": rec.get("organization", ""), "gsm": rec.get("accession", ""), "title": title + " " + (rec.get("infraspecies", "") or ""), "source": src, "desc": desc,
                "org": "Homo sapiens", "platform": "", "strategy": "", "molecule": "", "char": ch}


def strategies(bp):
    """Library strategies and sources of the SRA runs of a BioProject (from up to 200 experiments)."""
    try:
        x = H.get(E + "esearch.fcgi", {"db": "sra", "term": f"{bp}[BioProject]", "retmax": 200})
        ids = re.findall(r"<Id>(\d+)</Id>", x)
        n = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
        if not ids:
            return 0, ""
        j = json.loads(H.get(E + "esummary.fcgi", {"db": "sra", "id": ",".join(ids), "retmode": "json"}))
        c = collections.Counter()
        for u in j["result"]["uids"]:
            e = j["result"][u].get("expxml", "")
            s = re.search(r"<LIBRARY_STRATEGY>([^<]*)", e); so = re.search(r"<LIBRARY_SOURCE>([^<]*)", e)
            c[f"{s.group(1) if s else '?'}/{so.group(1) if so else '?'}"] += 1
        return n, "; ".join(f"{k}({v})" for k, v in c.most_common(4))
    except Exception as e:  # noqa: BLE001
        return -1, f"ERROR {str(e)[:50]}"


def main():
    proj = collections.defaultdict(list); title = {}
    for name, q in QUERIES.items():
        n, we, qk = search_ids(q)
        got = 0
        for rec in summaries(we, qk, n):
            got += 1
            bp, s = parse(rec)
            if s is not None and s["gsm"] not in {x["gsm"] for x in proj[bp]}:
                proj[bp].append(s)
        print(f"{name}: {n} BioSamples ({got} retrieved); BioProjects so far {len(proj)}", flush=True)
    # samples whose docsum has no BioProject link: ask elink (biosample -> bioproject), 200 samples a call; if still none,
    # group by submitting organisation so that the samples are not lost
    loose = proj.pop("", [])
    print(f"samples without a BioProject link in the docsum: {len(loose)}", flush=True)
    for i in range(0, len(loose), 50):
        part = loose[i:i + 50]
        if i % 2000 == 0:
            print(f"  elink {i} / {len(loose)}", flush=True)
        try:
            x = H.get(E + "elink.fcgi?dbfrom=biosample&db=bioproject&linkname=biosample_bioproject&" + "&".join(f"id={s['uid']}" for s in part),
                      tries=3, timeout=90)
            link = {}
            for ls in ET.fromstring(x).iter("LinkSet"):
                sid = ls.findtext("IdList/Id"); pid = ls.findtext("LinkSetDb/Link/Id")
                if sid and pid:
                    link[sid] = pid
            if link:  # BioProject uid -> accession
                j = json.loads(H.get(E + "esummary.fcgi", {"db": "bioproject", "id": ",".join(sorted(set(link.values()))), "retmode": "json"}))
                acc = {u: j["result"][u].get("project_acc", "") for u in j["result"].get("uids", [])}
                link = {k: acc.get(v, "") for k, v in link.items()}
        except Exception:  # noqa: BLE001
            link = {}
        for s in part:
            proj[link.get(s["uid"]) or f"(no BioProject) {s['org_name'][:40]}"].append(s)
        time.sleep(0.4)
    rows = []
    for bp, S in proj.items():
        kv = collections.defaultdict(set)
        for s in S:
            for k, v in s["char"]:
                kv[k].add(v)
        D = [H.describe(s, kv) for s in S]
        for tclass in ("brain", "blood"):
            d = [x for x in D if x[1] == tclass]
            if not d:
                continue
            sm = collections.Counter(x[2] for x in d); dx = collections.Counter(x[3] for x in d)
            rows.append({"bioproject": bp or "(none)", "tissue_class": tclass, "n_samples": len(d),
                         "tissues": "; ".join(f"{t}({k})" for t, k in collections.Counter(x[0] for x in d).most_common(3)),
                         "current": sm["current"], "never": sm["never"], "non": sm["non"], "former": sm["former"], "ever": sm["ever"],
                         "smoking_from_text": sum(1 for x in d if x[5] == "text"), "AD": dx["AD"], "MCI": dx["MCI"], "control": dx["control"],
                         "other_disease": dx["other_disease"],
                         "smoking_keys": "; ".join(sorted({k for s in S for k, _ in s["char"] if H.K_SMOKE.search(k)}))[:80],
                         "example_title": S[0]["title"][:80]})
    cand = [r for r in rows if not r["bioproject"].startswith("(no BioProject)") and
            ((r["current"] + r["ever"] >= 2 and r["never"] + r["non"] >= 2) or (r["AD"] >= 2 and r["control"] >= 2))]
    print(f"brain/blood project rows: {len(rows)}; with >= 2 v 2: {len(cand)}", flush=True)
    for i, r in enumerate(cand):
        r["sra_experiments"], r["library_strategies"] = strategies(r["bioproject"]); time.sleep(0.4)
    for r in rows:
        r.setdefault("sra_experiments", ""); r.setdefault("library_strategies", "")
    rows.sort(key=lambda r: (-(min(r["current"], r["never"] + r["non"]) + min(r["AD"], r["control"]))))
    cols = list(rows[0]) if rows else []
    with open(HERE + "H0f_projects.tsv", "w") as f:
        f.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]).replace("\t", " ") for c in cols) + "\n" for r in rows))
    lines = [f"H0f SRA BioSample projects without GEO: {len(rows)} BioProject x tissue rows in brain/blood; {len(cand)} with >= 2 v 2", ""]
    for r in cand[:60]:
        lines.append(f"  {r['bioproject']} {r['tissue_class']} n {r['n_samples']} | smoking cur {r['current']} ever {r['ever']} never/non {r['never'] + r['non']} "
                     f"former {r['former']} | AD {r['AD']} ctl {r['control']} | {r['library_strategies']} | {r['tissues'][:40]} | {r['example_title'][:40]}")
    open(HERE + "H0f_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
