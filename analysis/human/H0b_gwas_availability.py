"""H0b - human arm, phase P0 (protocol 14): which GWAS summary statistics are openly available for the genetics layer
(protocol O5, H5: MAGMA, TWAS; also genetic correlation and Mendelian randomisation).
Source: NHGRI-EBI GWAS Catalog, REST API v2 (https://www.ebi.ac.uk/gwas/rest/api/v2/studies), searched by reported trait.
Only metadata is read; no summary statistics are downloaded.
Output (commit): analysis/human/H0b_gwas_studies.tsv (every study found, with the flag full_summary_stats_available)
                 and analysis/human/H0b_gwas_summary.txt (per trait: studies with open full summary statistics, largest first).
Run from the repository root:   python analysis/human/H0b_gwas_availability.py"""
import datetime, json, os, re, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies"
# trait group -> reported-trait search terms (the API matches the reported trait as a substring)
TRAITS = {
    "AD": ["Alzheimer's disease", "Alzheimer disease", "Alzheimer's disease or family history of Alzheimer's disease", "late-onset Alzheimer"],
    "ND_dependence": ["nicotine dependence", "Fagerstrom", "tobacco use disorder", "nicotine dependence symptom"],
    "ND_smoking": ["cigarettes smoked per day", "cigarettes per day", "smoking initiation", "smoking cessation", "age of smoking initiation",
                   "pack-years", "smoking status", "ever smoker", "current smoker", "smoking behavior", "smoking behaviour"],
    "S1_other_SUD": ["alcohol use disorder", "alcohol dependence", "opioid use disorder", "opioid dependence", "cannabis use disorder", "cocaine dependence"],
}


def get(params, tries=5):
    u = API + "?" + urllib.parse.urlencode(params)
    for i in range(tries):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "gwas-metadata-screen"}), timeout=120).read())
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(2 ** (i + 1))
    raise RuntimeError(f"{err}: {u[:120]}")


def n_total(text):
    """Total N from the initial-sample-size text (sum of all numbers followed by a population word)."""
    return sum(int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*)\s+(?:[A-Za-z]|$)", text or ""))


def main():
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    rows = {}
    for group, terms in TRAITS.items():
        for term in terms:
            page = 0
            while True:
                j = get({"disease_trait": term, "size": 200, "page": page})
                for s in j.get("_embedded", {}).get("studies", []):
                    a = s["accession_id"]
                    if a in rows:
                        rows[a]["group"] = ";".join(sorted(set(rows[a]["group"].split(";")) | {group})); continue
                    rows[a] = {"group": group, "accession": a, "trait": s.get("disease_trait", ""), "efo": ";".join(t["efo_trait"] for t in s.get("efo_traits", [])),
                               "full_sumstats": s.get("full_summary_stats_available"), "pubmed": s.get("pubmed_id", ""),
                               "n_initial": n_total(s.get("initial_sample_size", "")), "initial_sample": s.get("initial_sample_size", ""),
                               "ancestry": "; ".join(s.get("discovery_ancestry", [])), "snp_count": s.get("snp_count", ""),
                               "gxe": s.get("gxe", ""), "license": s.get("terms_of_license", "") or "", "ftp": s.get("full_summary_stats", "") or "", "search_term": term}
                pg = j.get("page", {})
                page += 1
                if page >= pg.get("totalPages", 0):
                    break
                time.sleep(0.3)
            print(f"{group} | {term}: total so far {len(rows)}", flush=True)
    cols = ["group", "accession", "trait", "efo", "full_sumstats", "n_initial", "pubmed", "ancestry", "snp_count", "gxe", "license", "ftp", "search_term", "initial_sample"]
    R = sorted(rows.values(), key=lambda r: (r["group"], not r["full_sumstats"], -r["n_initial"]))
    with open(HERE + "H0b_gwas_studies.tsv", "w") as h:
        h.write("\t".join(cols) + "\n")
        for r in R:
            h.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    lines = [f"H0b GWAS availability (GWAS Catalog API v2), run {now}", f"studies found: {len(R)}; with open full summary statistics: {sum(bool(r['full_sumstats']) for r in R)}", ""]
    for group in TRAITS:
        g = [r for r in R if group in r["group"].split(";")]
        ok = [r for r in g if r["full_sumstats"] and not r["gxe"]]
        lines.append(f"{group}: {len(g)} studies, {len(ok)} with open full summary statistics (no GxE); largest 12:")
        lines += [f"  {r['accession']} N~{r['n_initial']:,} | {r['trait'][:55]} | PMID {r['pubmed']} | {r['ancestry'][:60]}" for r in sorted(ok, key=lambda r: -r["n_initial"])[:12]]
        big = [r for r in sorted(g, key=lambda r: -r["n_initial"]) if not r["full_sumstats"]][:5]
        if big:
            lines.append("  largest WITHOUT open summary statistics in the Catalog (may be on a consortium site or on request):")
            lines += [f"    {r['accession']} N~{r['n_initial']:,} | {r['trait'][:55]} | PMID {r['pubmed']}" for r in big]
        lines.append("")
    open(HERE + "H0b_gwas_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
