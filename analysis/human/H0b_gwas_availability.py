"""H0b - human arm, phase P0 (protocol 14): which GWAS summary statistics are openly available for the genetics layer
(protocol O5, H5: MAGMA, TWAS; also genetic correlation and Mendelian randomisation).
Source: NHGRI-EBI GWAS Catalog, REST API v2 (https://www.ebi.ac.uk/gwas/rest/api/v2/studies). Only metadata is read;
no summary statistics are downloaded.
Revised 2026-12-23 after review: the API's `disease_trait` parameter matches the reported trait EXACTLY, so the first version
(search by reported-trait words) missed studies such as GSCAN 2019 cigarettes per day (GCST007459) and smoking initiation (GCST007474).
Studies are now found by ontology trait (`efo_trait`, with child traits), and each study is put in a group by its reported trait.
Gene-by-environment studies and traits that only use smoking as an interaction or adjustment are flagged and left out of the summary.
First author, year and journal come from the API's publication records, not from memory.
Output (commit): analysis/human/H0b_gwas_studies.tsv (every study found) and analysis/human/H0b_gwas_summary.txt.
Run from the repository root:   python analysis/human/H0b_gwas_availability.py"""
import datetime, json, os, re, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/"
# ontology traits searched (child traits included); names checked against the API on 2026-12-23 (each returns >= 1 study)
EFO_TRAITS = ["Alzheimer disease", "family history of Alzheimer’s disease",
              "nicotine dependence", "cigarettes per day measurement", "smoking initiation", "smoking cessation", "age at initiation of smoking",
              "smoking behavior", "smoking status measurement", "pack-years measurement", "smoking behavior trait",
              "alcohol dependence", "alcohol use disorder measurement", "cannabis dependence", "cocaine dependence", "opiate dependence",
              "opioid use disorder", "substance abuse", "substance-related disorder", "drug dependence"]
GROUPS = [  # first match on the reported trait
    ("not_primary", r"\bx\b|×|interaction|adjusted for|in (current|ever|never|former|non)[- ]?smokers|stratified|by smoking|smoking[- ]?(status )?(adjusted|interaction)"),
    ("AD", r"alzheimer"),
    ("ND_dependence", r"nicotine dependence|tobacco use disorder|fagerstr|\bftnd\b|heaviness of smoking|time to first cigarette|nicotine.*(depend|withdrawal)|cotinine"),
    ("ND_smoking", r"smok|cigarette|tobacco|pack.?year|nicotine"),
    ("S1_other_SUD", r"alcohol|opioid|opiate|heroin|cannabis|marijuana|cocaine|stimulant|amphetamine|substance|drug (use|dependence|abuse)|problematic"),
]


def get(path, params, tries=6):
    u = API + path + "?" + urllib.parse.urlencode(params)
    err = None
    for i in range(tries):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "gwas-metadata-screen"}), timeout=120).read())
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(2 ** (i + 1))
    raise RuntimeError(f"{err}: {u[:140]}")


def n_total(text):
    """Total N from the initial-sample-size text (sum of all numbers followed by a population word)."""
    return sum(int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*)\s+(?:[A-Za-z]|$)", text or ""))


def group_of(trait):
    t = (trait or "").lower()
    return next((g for g, rx in GROUPS if re.search(rx, t)), "unrelated")


def main():
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    rows = {}
    for term in EFO_TRAITS:
        page, total = 0, None
        while True:
            j = get("studies", {"efo_trait": term, "show_child_trait": "true", "size": 200, "page": page})
            for s in j.get("_embedded", {}).get("studies", []):
                a = s["accession_id"]
                if a in rows:
                    rows[a]["search_term"] = ";".join(sorted(set(rows[a]["search_term"].split(";")) | {term})); continue
                rows[a] = {"group": group_of(s.get("disease_trait", "")), "accession": a, "trait": s.get("disease_trait", ""),
                           "efo": ";".join(t.get("efo_trait", "") for t in s.get("efo_traits", []) or []),
                           "full_sumstats": bool(s.get("full_summary_stats_available")), "pubmed": str(s.get("pubmed_id", "") or ""),
                           "n_initial": n_total(s.get("initial_sample_size", "")), "initial_sample": s.get("initial_sample_size", ""),
                           "ancestry": "; ".join(s.get("discovery_ancestry", []) or []), "snp_count": s.get("snp_count", ""),
                           "gxe": bool(s.get("gxe")), "license": s.get("terms_of_license", "") or "", "ftp": s.get("full_summary_stats", "") or "",
                           "search_term": term}
            pg = j.get("page", {}); total = pg.get("totalElements", 0)
            page += 1
            if page >= pg.get("totalPages", 0):
                break
            time.sleep(0.25)
        print(f"{term}: {total} studies; total distinct so far {len(rows)}", flush=True)
    # publications (first author, year, journal) for every PubMed id of a study in a primary group
    pubs = {}
    want = sorted({r["pubmed"] for r in rows.values() if r["pubmed"] and r["group"] in ("AD", "ND_dependence", "ND_smoking", "S1_other_SUD")})
    for i, pm in enumerate(want):
        try:
            p = get("publications", {"pubmed_id": pm}).get("_embedded", {}).get("publications", [{}])[0]
            pubs[pm] = (p.get("first_author", {}).get("full_name", ""), (p.get("publication_date") or "")[:4], p.get("journal", ""), p.get("title", ""))
        except Exception:  # noqa: BLE001
            pubs[pm] = ("", "", "", "")
        time.sleep(0.2)
        if (i + 1) % 100 == 0:
            print(f"  publications {i + 1} / {len(want)}", flush=True)
    for r in rows.values():
        a, y, jn, t = pubs.get(r["pubmed"], ("", "", "", ""))
        r.update({"first_author": a, "year": y, "journal": jn, "pub_title": t})
    cols = ["group", "accession", "trait", "efo", "full_sumstats", "gxe", "n_initial", "first_author", "year", "journal", "pubmed", "ancestry",
            "snp_count", "license", "ftp", "search_term", "initial_sample", "pub_title"]
    R = sorted(rows.values(), key=lambda r: (r["group"], not r["full_sumstats"], -r["n_initial"]))
    with open(HERE + "H0b_gwas_studies.tsv", "w") as h:
        h.write("\t".join(cols) + "\n")
        for r in R:
            h.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    lines = [f"H0b GWAS availability (GWAS Catalog API v2, search by ontology trait with child traits), run {now}",
             f"studies found: {len(R)}; per group: " + ", ".join(f"{g} {sum(r['group'] == g for r in R)}" for g in
                                                               ("AD", "ND_dependence", "ND_smoking", "S1_other_SUD", "not_primary", "unrelated")), ""]
    for group in ("AD", "ND_dependence", "ND_smoking", "S1_other_SUD"):
        g = [r for r in R if r["group"] == group and not r["gxe"]]
        ok = sorted([r for r in g if r["full_sumstats"]], key=lambda r: -r["n_initial"])
        lines.append(f"{group}: {len(g)} studies (no GxE), {len(ok)} with open full summary statistics; largest 15 open:")
        lines += [f"  {r['accession']} N~{r['n_initial']:,} | {r['trait'][:60]} | {r['first_author']} {r['year']} {r['journal']} | PMID {r['pubmed']} | "
                  f"{r['ancestry'][:50]}" for r in ok[:15]]
        big = [r for r in sorted(g, key=lambda r: -r["n_initial"]) if not r["full_sumstats"]][:8]
        if big:
            lines.append("  largest WITHOUT open summary statistics in the Catalog (may be on a consortium site or on request):")
            lines += [f"    {r['accession']} N~{r['n_initial']:,} | {r['trait'][:60]} | {r['first_author']} {r['year']} | PMID {r['pubmed']}" for r in big]
        lines.append("")
    open(HERE + "H0b_gwas_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
