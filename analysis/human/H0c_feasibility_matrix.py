"""H0c - human arm, phase P0: feasibility matrix of protocol 5.3 from the outputs of H0_feasibility.py (metadata only, no expression data).
1. Data kind of every cohort (series x platform), from the GEO platform title and technology (cached in H0c_platforms.tsv; missing
   platforms are fetched from GEO) and, for sequencing, from the library strategy, molecule and title of the series:
     bulk expression (arrays, RNA-seq) = primary; single-cell/nucleus and small RNA (miRNA) = separate layers;
     targeted panel = supporting; DNA methylation, genotyping, protein, circRNA/lncRNA arrays = not usable (not mRNA expression).
2. Compartment (brain region or blood type) from the tissue words.
3. Gate (protocol 5.3), counted on bulk expression only, in BOTH conditions (smoking: current v never/non; AD: AD v control):
     Level 2 = >= 2 series with >= 2 per group, at least one of them with >= 20 in the smaller group (donor overlap still to be checked);
     Level 1 = >= 1 cohort with >= 20 in the smaller group; else below Level 1.
Categories are a first pass from the depositors' words (H0) and are checked by hand (H0_REPORT_FA.md) before any cohort is used.
Run from the repository root after H0:   python analysis/human/H0c_feasibility_matrix.py
Outputs: analysis/human/H0c_cohorts.tsv (every cohort with its kind and compartment), H0c_matrix.tsv (the gate), H0c_platforms.tsv (cache)"""
import collections, csv, gzip, os, re, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
RULES = [
    ("brain: nucleus accumbens", r"accumbens|\bnac\b"),
    ("brain: hippocampus", r"hippocamp|\bca1\b|\bca3\b|dentate|subicul"),
    ("brain: entorhinal cortex", r"entorhinal"),
    ("brain: prefrontal / frontal cortex", r"prefrontal|dlpfc|frontal|\bba ?(8|9|10|11|44|45|46|47)\b|\bpfc\b|orbitofrontal|\bfc\b"),
    ("brain: temporal cortex", r"temporal|fusiform|\bba ?(20|21|22|36|38)\b|\bstg\b|\bmtg\b|\bitg\b"),
    ("brain: parietal / occipital / cingulate / insula", r"parietal|occipital|cingul|precuneus|insula|visual cortex|postcentral|post-central|\bba ?(7|17|23|24|25|32|39|40)\b"),
    ("brain: striatum (caudate, putamen)", r"striat|caudate|putamen"),
    ("brain: VTA / midbrain / substantia nigra", r"ventral tegmental|\bvta\b|nigra|nigral|midbrain"),
    ("brain: cerebellum", r"cerebell|\bcb\b"),
    ("brain: amygdala", r"amygdal"),
    ("brain: other or unstated", r"."),
    ("blood: PBMC / leukocyte subsets", r"pbmc|mononuclear|monocyte|lymphocyte|t.?cell|cd4|cd8|cd14|neutrophil|b.?cell|leu[ck]ocyte|nk cell"),
    ("blood: plasma / serum (extracellular RNA)", r"plasma|serum|exosom|vesicle"),
    ("blood: whole blood", r"."),
]
PLAT_KIND = [  # first match on the platform title
    ("not usable: DNA methylation", r"methylation|charm|bisulfite"),
    ("not usable: genotyping", r"\bsnp\b|genomewidesnp|exome|omni|genotyp"),
    ("not usable: protein / peptide", r"peptide|protein|antibody"),
    ("small RNA (miRNA)", r"mirna|microrna|\bmir\b|mirvana|mircury"),
    ("not usable: circRNA / lncRNA array", r"circrna|lncrna"),
    ("targeted panel", r"nanostring|ncounter|splice array|\badchip|taqman|fireplex|codeset|panel"),
]
SC = re.compile(  # single-cell words; perturb-seq / CRISPR screens are also not cohorts
    r"single[- ]?cell|single[- ]?nucle|\bsnrna|\bscrna|snRNA-seq|scRNA-seq|10x genomics|spatial", re.I)


def platforms(needed):
    cache = {}
    if os.path.exists(HERE + "H0c_platforms.tsv"):
        with open(HERE + "H0c_platforms.tsv") as h:
            cache = {r["platform"]: r for r in csv.DictReader(h, delimiter="\t")}
    for p in sorted(set(needed) - set(cache)):
        title = tech = ""
        for i in range(4):
            try:
                x = urllib.request.urlopen(urllib.request.Request(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={p}&targ=self&form=text&view=brief",
                                                                  headers={"User-Agent": "geo-metadata-screen"}), timeout=60).read().decode("utf-8", "replace")
                m1, m2 = re.search(r"!Platform_title = (.*)", x), re.search(r"!Platform_technology = (.*)", x)
                title, tech = (m1.group(1).strip() if m1 else ""), (m2.group(1).strip() if m2 else ""); break
            except Exception:  # noqa: BLE001
                time.sleep(3 * (i + 1))
        cache[p] = {"platform": p, "title": title, "technology": tech}; time.sleep(0.4)
    with open(HERE + "H0c_platforms.tsv", "w") as h:
        h.write("platform\ttitle\ttechnology\n" + "".join(f"{p}\t{r['title']}\t{r['technology']}\n" for p, r in sorted(cache.items())))
    return cache


def kind(plat, ser):
    t = plat.get("title", "").lower()
    for k, rx in PLAT_KIND:
        if re.search(rx, t):
            return k
    text = f"{ser.get('title', '')} {ser.get('summary', '')}"
    st, mol = ser.get("strategy", ""), ser.get("molecule", "")
    if "sequencing" in plat.get("technology", ""):
        if mol and "RNA" not in mol:
            return "not usable: DNA (no RNA)"
        if st and "RNA-Seq" not in st and "ssRNA" not in st:
            return "small RNA (miRNA)" if re.search(r"miRNA|ncRNA", st) else "not usable: " + st
        if st and "RNA-Seq" not in st.split(";") and re.search(r"miRNA", st):
            return "small RNA (miRNA)"
        if re.search(r"\bmi(cro)?rna|small rna|\bsrna", ser.get("title", ""), re.I) and not re.search(r"\bmrna", ser.get("title", ""), re.I):
            return "small RNA (miRNA)"
    if SC.search(text) or re.search(r"perturb-seq|crispr", text, re.I):
        return "single-cell / single-nucleus"
    return "bulk expression"


def compartment(tclass, tissue):
    t = (tissue or "").lower()
    for name, rx in RULES:
        if name.startswith(tclass) and re.search(rx, t):
            return name
    return tclass + ": other or unstated"


def read(name):
    with open(HERE + name) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def main():
    sm, ad = read("H0_gate_smoking.tsv"), read("H0_gate_AD.tsv")
    with gzip.open(HERE + "H0_series.tsv.gz", "rt") as h:
        ser = {r["GSE"]: r for r in csv.DictReader(h, delimiter="\t")}
    P = platforms({r["platform"] for r in sm + ad})
    coh = []
    for cond, rows in (("smoking", sm), ("AD", ad)):
        for r in rows:
            s = ser.get(r["GSE"], {})
            if cond == "smoking":
                a, b = r["current"], int(r["never"]) + int(r["non_smoker"])
                note = (f"former {r['former']}; current/non-smokers among AD {r['current_in_AD']}/{r['nonsmokers_in_AD']}, among controls "
                        f"{r['current_in_controls']}/{r['nonsmokers_in_controls']}; smoking field: {r['smoking_keys']}")
            else:
                a, b = r["AD"], r["control"]
                note = f"MCI {r['MCI']}; smoking recorded: {r['current_smokers']} current, {r['non_smokers']} non/never"
            coh.append({"condition": cond, "compartment": compartment(r["tissue_class"], r["tissue"]), "kind": kind(P.get(r["platform"], {}), s),
                        "GSE": r["GSE"], "platform": r["platform"], "platform_title": P.get(r["platform"], {}).get("title", "")[:60],
                        "tissue": r["tissue"], "group_a": a, "group_b": b, "smaller_group": int(r["smaller_group"]), "note": note,
                        "found_by": r["found_by"], "title": s.get("title", "") or r["title"]})
    coh.sort(key=lambda c: (c["compartment"], c["condition"], c["kind"], -c["smaller_group"]))
    cols = ["compartment", "condition", "kind", "GSE", "platform", "platform_title", "tissue", "group_a", "group_b", "smaller_group", "note", "found_by", "title"]
    with open(HERE + "H0c_cohorts.tsv", "w") as h:
        h.write("\t".join(cols) + "\n" + "".join("\t".join(str(c[k]).replace("\t", " ") for k in cols) + "\n" for c in coh))
    m = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in coh:
        m[c["compartment"]][(c["condition"], c["kind"])].append(c)
    rows = []
    for comp in sorted(m):
        s, a = m[comp][("smoking", "bulk expression")], m[comp][("AD", "bulk expression")]
        s20, a20 = [c for c in s if c["smaller_group"] >= 20], [c for c in a if c["smaller_group"] >= 20]
        ns, na = len({c["GSE"] for c in s}), len({c["GSE"] for c in a})
        lvl = "Level 2 (to confirm)" if ns >= 2 and na >= 2 and s20 and a20 else "Level 1 (to confirm)" if s20 and a20 else "below Level 1"
        best = lambda L: "; ".join(f"{c['GSE']}({c['group_a']}v{c['group_b']})" for c in L[:5])
        other = lambda cond, k: len({c["GSE"] for c in m[comp][(cond, k)]})
        rows.append((comp, ns, len(s20), best(s), na, len(a20), best(a), lvl,
                     other("smoking", "single-cell / single-nucleus"), other("AD", "single-cell / single-nucleus"),
                     other("smoking", "small RNA (miRNA)"), other("AD", "small RNA (miRNA)"),
                     sum(len({c["GSE"] for c in v}) for (cond, k), v in m[comp].items() if k.startswith("not usable"))))
    hdr = ["compartment", "smoking_series", "smoking_cohorts_20plus", "smoking_largest", "AD_series", "AD_cohorts_20plus", "AD_largest", "gate_bulk",
           "smoking_single_cell_series", "AD_single_cell_series", "smoking_miRNA_series", "AD_miRNA_series", "not_usable_series"]
    with open(HERE + "H0c_matrix.tsv", "w") as h:
        h.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    print(collections.Counter(c["kind"] for c in coh))
    for r in rows:
        print(f"{r[0]:<50} smoking {r[1]:>3} series ({r[2]} cohorts >=20) | AD {r[4]:>3} series ({r[5]} >=20) | {r[7]} | sc {r[8]}/{r[9]} miRNA {r[10]}/{r[11]}")


if __name__ == "__main__":
    sys.exit(main())
