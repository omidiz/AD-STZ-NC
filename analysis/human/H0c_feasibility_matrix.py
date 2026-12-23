"""H0c - human arm, phase P0: feasibility matrix of protocol 5.3 (metadata only, no expression data).
Inputs: H0_samples.tsv.gz (GEO, sample level; the gate rows are rebuilt here by compartment), H0e gate tables (ArrayExpress, if present), H0f_projects.tsv (SRA without GEO, if present),
H0_series.tsv.gz, H0_samples.tsv.gz (sample-level categories, for overlap) and H0c_curation.tsv (hand decisions, with reasons).
1. Data kind of every cohort (GEO: platform title and technology, cached in H0c_platforms.tsv, plus library strategy and series title;
   ArrayExpress: study type; SRA: library strategy): bulk expression (arrays, RNA-seq) = primary; single-cell / single-nucleus and
   small RNA = separate layers; targeted panel = supporting; DNA methylation, genotyping, protein, circRNA / lncRNA = not usable.
2. Compartment (brain region or blood type) from the tissue words.
3. Hand curation (H0c_curation.tsv): exclusions, corrected counts, diagnosis maps, study focus (the disease a smoking cohort was
   designed for) and notes.
4. Independence: cohorts of one condition and compartment that share >= 50% of the smaller cohort's GEO samples (SuperSeries and
   SubSeries, reused samples), that are the same series (several regions or cell types of one donor set, or two platforms), or that
   carry the same hand 'group' label (same donors under different sample IDs), form one independence group.
   Donor overlap without shared sample IDs (e.g. the same brain bank) is in the notes and must be checked by hand.
5. Gate (protocol 5.3), bulk expression only, counted in INDEPENDENCE GROUPS, in both conditions:
     smoking: current v never/non-smokers (strict); 'ever' smokers (current or former not told apart) are shown apart (broad);
     AD: AD v control.
     Level 2 = >= 2 groups per condition with >= 2 per arm, at least one group per condition with >= 20 in the smaller arm;
     Level 1 = >= 1 group per condition with >= 20 in the smaller arm; else below Level 1.
Run from the repository root after H0 (and H0e, H0f):   python analysis/human/H0c_feasibility_matrix.py
6. Disposition: every GEO series read by H0 is listed once in H0c_disposition.tsv, as in the gate, out with the reason, or flagged
   for hand review, so that no series is dropped without a recorded reason.
Outputs: analysis/human/H0c_cohorts.tsv (every cohort), H0c_matrix.tsv (the gate), H0c_disposition.tsv (every series),
H0c_platforms.tsv and H0c_series_info.tsv (caches of GEO platform and series records)."""
import collections, csv, gzip, os, re, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
RULES = [
    ("brain: nucleus accumbens", r"accumbens|\bnac\b"),
    ("brain: hippocampus", r"hippocamp|\bca1\b|\bca3\b|dentate|subicul|\bhip\b"),
    ("brain: entorhinal cortex", r"entorhinal"),
    ("brain: prefrontal / frontal cortex", r"prefrontal|dlpfc|frontal|\bba ?(8|9|10|11|44|45|46|47)\b|\bpfc\b|orbitofrontal|\bfc\b|\bgfs\b|\bsfg\b"),
    ("brain: temporal cortex", r"temporal|fusiform|\bba ?(20|21|22|36|38)\b|\bstg\b|\bmtg\b|\bitg\b|\btcx\b"),
    ("brain: parietal / occipital / cingulate / insula", r"parietal|occipital|cingul|precuneus|insula|visual cortex|postcentral|post-central|"
                                                         r"\bba ?(7|17|23|24|25|32|39|40)\b|\bpcx\b|\blps\b"),
    ("brain: striatum (caudate, putamen)", r"striat|caudate|putamen"),
    ("brain: VTA / midbrain / substantia nigra", r"ventral tegmental|\bvta\b|nigra|nigral|midbrain"),
    ("brain: cerebellum", r"cerebell|\bcb\b|\bcr\b"),
    ("brain: amygdala", r"amygdal"),
    ("brain: white matter", r"white matter|\bfwm\b"),
    ("brain: other or unstated", r"."),
    ("blood: PBMC / leukocyte subsets", r"pbmc|mononuclear|monocyte|lymphocyte|t.?cell|cd4|cd8|cd14|neutrophil|b.?cell|leu[ck]ocyte|nk cell"),
    ("blood: plasma / serum (extracellular RNA)", r"plasma|serum|exosom|vesicle"),
    ("blood: whole blood", r"."),
]
PLAT_KIND = [  # first match on the platform title
    ("not usable: DNA methylation", r"methylation|charm|bisulfite"),
    ("not usable: genotyping", r"\bsnp\b|genomewidesnp|exome|omni|genotyp"),
    ("not usable: protein / peptide", r"peptide|protein|antibody|protoarray|somascan|olink"),
    ("not usable: DNA resequencing / CpG array", r"mitochip|cpg 12k|resequenc"),
    ("small RNA (miRNA)", r"mirna|microrna|\bmir\b|mirvana|mircury"),
    ("not usable: circRNA / lncRNA array", r"circrna|lncrna"),
    ("targeted panel", r"nanostring|ncounter|splice array|\badchip|taqman|fireplex|codeset|panel"),
]
SC = re.compile(r"single[- ]?cell|single[- ]?nucle|\bsnrna|\bscrna|snRNA-seq|scRNA-seq|10x genomics|spatial|perturb-seq|crispr", re.I)


def platforms(needed):
    cache = {}
    if os.path.exists(HERE + "H0c_platforms.tsv"):
        with open(HERE + "H0c_platforms.tsv") as h:
            cache = {r["platform"]: r for r in csv.DictReader(h, delimiter="\t")}
    for p in sorted(x for x in set(needed) - set(cache) if re.fullmatch(r"GPL\d+", x)):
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


def kind_geo(plat, ser):
    t = plat.get("title", "").lower()
    for k, rx in PLAT_KIND:
        if re.search(rx, t):
            return k
    title = ser.get("title", "")
    st, mol = ser.get("strategy", ""), ser.get("molecule", "")
    if "sequencing" in plat.get("technology", ""):
        if mol and "RNA" not in mol:
            return "not usable: DNA (no RNA)"
        if st and "RNA-Seq" not in st and "ssRNA" not in st:
            return "small RNA (miRNA)" if re.search(r"miRNA|ncRNA", st) else "not usable: " + st
        if st and "RNA-Seq" not in st.split(";") and re.search(r"miRNA", st):
            return "small RNA (miRNA)"
        if re.search(r"\bmi(cro)?rna|small rna|\bsrna", title, re.I) and not re.search(r"\bmrna", title, re.I):
            return "small RNA (miRNA)"
    if SC.search(title):
        return "single-cell / single-nucleus"
    return "bulk expression"


def kind_text(text, title):
    t = (text or "").lower()
    if re.search(r"mirna|microrna|non-coding|ncrna|small rna", t):
        return "small RNA (miRNA)"
    if re.search(r"single.?cell|single.?nucle", t) or SC.search(title or ""):
        return "single-cell / single-nucleus"
    if re.search(r"transcription|rna-seq|transcriptomic", t):
        return "bulk expression"
    return "not usable: " + (text or "unknown")[:30]


def geo_rows(samples, cur, ser):
    """GEO gate rows built from the sample table, grouped by series, platform and COMPARTMENT (not by the raw tissue string:
    many series write the diagnosis into the source name, e.g. GSE15222 'Alzheimer's disease frozen cortical tissue' v
    'neuropathologically normal frozen temporal cortex', which split AD and controls into different 'tissues').
    Hand curation applied per sample: exclude, compartment, dx_map."""
    groups = collections.defaultdict(list)
    for r in samples:
        if r["tissue_class"] not in ("brain", "blood"):
            continue
        comp, dx, skip = compartment(r["tissue_class"], r["tissue"]), r["diagnosis"], False
        for c in cur.get(r["GSE"], []):
            if not re.search(c["tissue_regex"], r["tissue"], re.I):
                continue
            if c["field"] == "compartment":
                comp = c["value"]
            elif c["field"] == "dx_map":
                dx = dict(x.split("=") for x in c["value"].split(";")).get(dx, dx)
        groups[(r["GSE"], r["platform"], comp)].append(dict(r, diagnosis=dx))
    # Within one series and compartment, a tissue string that holds both arms by itself is one region of a multi-region donor set
    # (e.g. GSE84422 BA9 and BA10, GSE181982 caudate and putamen): it stays its own row, so that donors are not counted twice.
    # Samples whose tissue string holds only one arm (the diagnosis or a label is written into the source name) are pooled.
    ok = lambda L, a, b: (sum(x["smoking"] in ("current", "ever") for x in L) >= 2 and sum(x["smoking"] in ("never", "non") for x in L) >= 2) or (
        sum(x["diagnosis"] == "AD" for x in L) >= 2 and sum(x["diagnosis"] == "control" for x in L) >= 2)
    units = []
    for key, L in groups.items():
        by = collections.defaultdict(list)
        for x in L:
            by[x["tissue"]].append(x)
        rest = []
        for t, T in by.items():
            (units.append((key, T)) if ok(T, 0, 0) else rest.extend(T))
        if rest:
            units.append((key, rest))
    sm, ad = [], []
    for (g, p, comp), L in units:
        S = collections.Counter(x["smoking"] for x in L); D = collections.Counter(x["diagnosis"] for x in L)
        pair = collections.Counter((x["smoking"], x["diagnosis"]) for x in L)
        nonsm = lambda d: pair[("never", d)] + pair[("non", d)]
        base = {"tissue_class": comp.split(":")[0], "GSE": g, "platform": p, "compartment": comp,
                "tissue": "; ".join(f"{t}({n})" for t, n in collections.Counter(x["tissue"] for x in L).most_common(3))[:120],
                "n_samples": len(L), "source": "GEO", "found_by": ser.get(g, {}).get("found_by", ""), "title": ser.get(g, {}).get("title", ""),
                "gsms": {x["GSM"] for x in L}, "smoking_keys": ser.get(g, {}).get("smoking_keys", "")}
        if S["current"] + S["ever"] >= 2 and S["never"] + S["non"] >= 2:
            sm.append(dict(base, current=S["current"], never=S["never"], non_smoker=S["non"], former=S["former"], ever_smoker_unclear=S["ever"],
                           smoking_from_text=sum(x["smoking_source"] in ("text", "value") for x in L), coded_unclear_or_conflict=S["coded_unclear"] + S["conflict"],
                           current_in_controls=pair[("current", "control")], nonsmokers_in_controls=nonsm("control"),
                           current_in_AD=pair[("current", "AD")], nonsmokers_in_AD=nonsm("AD")))
        if D["AD"] >= 2 and D["control"] >= 2:
            ad.append(dict(base, AD=D["AD"], control=D["control"], MCI=D["MCI"], other_disease=D["other_disease"], ambiguous=D["ambiguous"],
                           current_smokers=pair[("current", "AD")] + pair[("current", "control")], non_smokers=nonsm("AD") + nonsm("control"),
                           dx_note=("diagnosis map: " + "; ".join(c["value"] for c in cur.get(g, []) if c["field"] == "dx_map")) if any(
                               c["field"] == "dx_map" for c in cur.get(g, [])) else ""))
    return sm, ad


def series_info(ids):
    """Title, type and SuperSeries/SubSeries links of GEO series (cached in H0c_series_info.tsv)."""
    f, cache = HERE + "H0c_series_info.tsv", {}
    if os.path.exists(f):
        with open(f) as h:
            cache = {r["GSE"]: r for r in csv.DictReader(h, delimiter="\t")}
    todo = sorted(set(ids) - set(cache))
    for n, g in enumerate(todo):
        rec = {"GSE": g, "title": "", "type": "", "relation": "", "design": ""}
        for i in range(4):
            try:
                x = urllib.request.urlopen(urllib.request.Request(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=brief",
                                                                  headers={"User-Agent": "geo-metadata-screen"}), timeout=60).read().decode("utf-8", "replace")
                grab = lambda k: [m.strip() for m in re.findall(rf"^!Series_{k} = (.*)$", x, re.M)]
                rec.update(title=" ".join(grab("title"))[:200], type="; ".join(grab("type"))[:120],
                           relation="; ".join(r for r in grab("relation") if re.match(r"(SuperSeries|SubSeries|Alternative|Reanalys)", r))[:300],
                           design=" ".join(grab("overall_design"))[:300].replace("\t", " "))
                break
            except Exception:  # noqa: BLE001
                time.sleep(3 * (i + 1))
        cache[g] = rec; time.sleep(0.35)
        if n % 100 == 0:
            print(f"  series info {n} / {len(todo)}", flush=True)
    with open(f, "w") as h:
        h.write("GSE\ttitle\ttype\trelation\tdesign\n" + "".join("\t".join(r[k].replace("\t", " ").replace("\n", " ") for k in ("GSE", "title", "type", "relation", "design")) + "\n"
                                                         for _, r in sorted(cache.items())))
    return cache


def disposition(ser, coh, info, cur):
    """Every GEO series read by H0 gets one line: in the gate, or out with the reason, or flagged for hand review."""
    ing = collections.defaultdict(set)
    for c in coh:
        if c["source"] == "GEO":
            ing[c["id"]].add(f"{c['condition']}:{c['kind']}")
    out = []
    for g, r in sorted(ser.items()):
        I = lambda k: int(r.get(k) or 0)
        bb = I("brain") + I("blood")
        reasons, review = [], []
        excl = [x["value"] for x in cur.get(g, []) if x["field"] == "exclude"]
        if r["status"] != "ok":
            reasons.append("read error: " + r["status"]); review.append("re-read")
        elif excl:
            reasons.append("excluded by hand: " + "; ".join(excl))
        elif ing[g]:
            reasons.append("in gate table: " + ", ".join(sorted(ing[g])))
        elif bb == 0:
            reasons.append(f"no brain or blood samples (other tissue {I('other_tissue')})")
        else:
            sm = I("current") + I("ever"); ns = I("never") + I("non")
            if r["smoking_keys"]:
                if sm >= 2 and ns >= 2:
                    reasons.append("smoking groups present but not in the gate (check tissue class)"); review.append("smoking")
                else:
                    reasons.append(f"smoking field but too few in one arm (current+ever {sm}, never+non {ns}, former {I('former')})")
                for k, why in (("smoking_coded_unclear", "unclear smoking codes"), ("smoking_conflict", "conflicting smoking fields"),
                               ("smoking_numeric", "smoking dose only (e.g. pack-years) without status"), ("smoking_other", "unparsed smoking values")):
                    if I(k) >= 10:
                        review.append(f"{why} ({I(k)})")
                if I("smoking_exposure_other") and not sm + ns:
                    reasons.append(f"only other exposures (maternal, passive, e-cigarette, cannabis: {I('smoking_exposure_other')})")
            ad, ct = I("AD"), I("control")
            if ad or ct or I("pathology_only") or I("ambiguous") or I("AD_mixed"):
                if ad >= 2 and ct >= 2:
                    reasons.append("AD and control groups present but not in the gate (check tissue class)"); review.append("AD")
                else:
                    reasons.append(f"AD {ad} v control {ct} (MCI {I('MCI')}, other disease {I('other_disease')})")
                for k, why in (("pathology_only", "pathology fields only, no diagnosis"), ("ambiguous", "ambiguous diagnosis values"),
                               ("AD_mixed", "AD mixed with another disease")):
                    if I(k) >= 10:
                        review.append(f"{why} ({I(k)})")
            if not reasons:
                reasons.append("no smoking field and no AD/control labels")
                if I("diag_other") >= 40 and re.search(r"A_human_AD|C1_human_AD|GSM_AD", r["found_by"]):
                    review.append(f"found by an AD search but no AD/control label ({I('diag_other')} samples)")
        t = r["title"] or info.get(g, {}).get("title", "")
        out.append({"GSE": g, "found_by": r["found_by"], "n_human": r["n_human_read"], "brain": r["brain"], "blood": r["blood"],
                    "decision": " | ".join(reasons), "hand_review": "; ".join(review), "relation": info.get(g, {}).get("relation", ""), "title": t,
                    "curation": " | ".join(f"{x['field']}: {x['value']}" for x in cur.get(g, []))})
    cols = ["GSE", "found_by", "n_human", "brain", "blood", "decision", "hand_review", "curation", "relation", "title"]
    with open(HERE + "H0c_disposition.tsv", "w") as h:
        h.write("\t".join(cols) + "\n" + "".join("\t".join(str(o[k]).replace("\t", " ") for k in cols) + "\n" for o in out))
    return out


def compartment(tclass, tissue):
    t = (tissue or "").lower()
    for name, rx in RULES:
        if name.startswith(tclass) and re.search(rx, t):
            return name
    return tclass + ": other or unstated"


def read(name):
    if not os.path.exists(HERE + name):
        return []
    op = gzip.open if name.endswith(".gz") else open
    with op(HERE + name, "rt") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def main():
    ser = {r["GSE"]: r for r in read("H0_series.tsv.gz")}
    ae = {r["accession"]: r for r in read("H0e_studies.tsv")}
    cur = collections.defaultdict(list)
    for r in read("H0c_curation.tsv"):
        cur[r["id"]].append(r)
    sm, ad = geo_rows(read("H0_samples.tsv.gz"), cur, ser)
    sm += [dict(r, source="ArrayExpress") for r in read("H0e_gate_smoking.tsv")]
    ad += [dict(r, source="ArrayExpress") for r in read("H0e_gate_AD.tsv")]
    sra = read("H0f_projects.tsv")
    for r in sra:
        if r["bioproject"].startswith("(no BioProject)"):
            continue
        base = {"tissue_class": r["tissue_class"], "GSE": r["bioproject"], "platform": "SRA", "tissue": r["tissues"].split("(")[0], "source": "SRA",
                "found_by": "SRA BioSample", "title": r["example_title"], "library": r["library_strategies"]}
        cu, ev, non = int(r["current"]), int(r["ever"]), int(r["never"]) + int(r["non"])
        if cu + ev >= 2 and non >= 2:
            sm.append(dict(base, current=cu, never=r["never"], non_smoker=r["non"], former=r["former"], smaller_group=min(cu, non), ever_smoker_unclear=ev,
                           current_in_controls=0, nonsmokers_in_controls=0, current_in_AD=0, nonsmokers_in_AD=0, smoking_keys=r["smoking_keys"]))
        if int(r["AD"]) >= 2 and int(r["control"]) >= 2:
            ad.append(dict(base, AD=r["AD"], control=r["control"], MCI=r["MCI"], smaller_group=min(int(r["AD"]), int(r["control"])), current_smokers=0,
                           non_smokers=0))
    P = platforms({r["platform"] for r in sm + ad if r["source"] == "GEO"})
    info = series_info([g for g, r in ser.items() if not r["title"]] + [r["GSE"] for r in sm + ad if r["source"] == "GEO"])
    for g, r in ser.items():
        if not r["title"]:
            r["title"] = info.get(g, {}).get("title", "")
    coh = []
    for cond, rows in (("smoking", sm), ("AD", ad)):
        for r in rows:
            s = ser.get(r["GSE"], {})
            if r["source"] == "GEO":
                k = kind_geo(P.get(r["platform"], {}), s); ptitle = P.get(r["platform"], {}).get("title", "")[:60]
            elif r["source"] == "ArrayExpress":
                k = kind_text(ae.get(r["GSE"], {}).get("type", ""), r.get("title", "")); ptitle = r["platform"]
            else:
                k = kind_text(r.get("library", ""), r.get("title", "")); ptitle = r.get("library", "")[:60]
            c = {"condition": cond, "compartment": r.get("compartment") or compartment(r["tissue_class"], r["tissue"]), "kind": k, "id": r["GSE"], "source": r["source"],
                 "platform": r["platform"], "platform_title": ptitle, "tissue": r["tissue"], "study_focus": "", "notes": "", "found_by": r.get("found_by", ""),
                 "title": s.get("title", "") or r.get("title", ""), "group_label": "", "gsms": r.get("gsms", set())}
            if cond == "smoking":
                cu, ev, non = int(r["current"]), int(r.get("ever_smoker_unclear", 0) or 0), int(r["never"]) + int(r["non_smoker"])
                c.update(group_a=cu, group_b=non, smaller=min(cu, non), ever=ev, smaller_broad=min(cu + ev, non), former=r["former"],
                         within_controls=min(int(r["current_in_controls"]), int(r["nonsmokers_in_controls"])),
                         extra=(f"current/non among controls {r['current_in_controls']}/{r['nonsmokers_in_controls']}, among AD {r['current_in_AD']}/"
                                f"{r['nonsmokers_in_AD']}; from sample text {r.get('smoking_from_text', 0)}; unclear codes {r.get('coded_unclear_or_conflict', 0)}; "
                                f"field: {r.get('smoking_keys', '')}"))
            else:
                a, b = int(r["AD"]), int(r["control"])
                c.update(group_a=a, group_b=b, smaller=min(a, b), ever="", smaller_broad="", former="", within_controls="",
                         extra=(f"MCI {r['MCI']}; other disease {r.get('other_disease', 0)}; ambiguous {r.get('ambiguous', 0)}; smoking recorded "
                                f"{r['current_smokers']} current / {r['non_smokers']} non; {r.get('dx_note', '')}"))
            for cu_ in cur.get(r["GSE"], []):
                if not re.search(cu_["tissue_regex"], r["tissue"], re.I):
                    continue
                f, v = cu_["field"], cu_["value"]
                if f == "exclude":
                    c["kind"] = "excluded: " + v
                elif f == "counts_smoking" and cond == "smoking":
                    a_, b_ = map(int, v.split(";")); c.update(group_a=a_, group_b=b_, smaller=min(a_, b_), smaller_broad=min(a_, b_))
                    c["notes"] += f"counts set by hand: {cu_['reason']}; "
                elif f == "counts_AD" and cond == "AD":
                    a_, b_ = map(int, v.split(";")); c.update(group_a=a_, group_b=b_, smaller=min(a_, b_))
                    c["notes"] += f"counts set by hand: {cu_['reason']}; "
                elif f == "study_focus":
                    c["study_focus"] = v
                elif f == "note":
                    c["notes"] += v + "; "
                elif f == "group":
                    c["group_label"] = v
                elif f == "compartment":
                    c["compartment"] = v
            coh.append(c)
    # independence groups (union-find on shared GEO samples; same series + tissue on two platforms = one group)
    par = list(range(len(coh)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    idx = collections.defaultdict(list)
    for i, c in enumerate(coh):
        idx[(c["condition"], c["compartment"])].append(i)
    for L in idx.values():
        for x in range(len(L)):
            for y in range(x + 1, len(L)):
                a, b = coh[L[x]], coh[L[y]]
                # same series in one compartment = same donors (several regions or cell types of one donor set); a hand 'group' label also joins
                same = a["id"] == b["id"] or (bool(a["group_label"]) and a["group_label"] == b["group_label"])
                if not same and a["source"] == b["source"] == "GEO":
                    A, B = a["gsms"], b["gsms"]
                    same = bool(A and B) and len(A & B) >= 0.5 * min(len(A), len(B))
                if same:
                    par[find(L[x])] = find(L[y])
    names = {}
    for i, c in enumerate(coh):
        names.setdefault(find(i), []).append(c["id"])
    for i, c in enumerate(coh):
        ids = sorted(set(names[find(i)]))
        c["independence_group"] = "+".join(ids[:4]) + ("+..." if len(ids) > 4 else "")
    coh.sort(key=lambda c: (c["compartment"], c["condition"], c["kind"], -c["smaller"]))
    cols = ["compartment", "condition", "kind", "id", "source", "platform", "platform_title", "tissue", "group_a", "group_b", "smaller", "ever", "smaller_broad",
            "former", "within_controls", "independence_group", "study_focus", "notes", "extra", "found_by", "title"]
    with open(HERE + "H0c_cohorts.tsv", "w") as h:
        h.write("\t".join(cols) + "\n" + "".join("\t".join(str(c[k]).replace("\t", " ") for k in cols) + "\n" for c in coh))
    m = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in coh:
        m[c["compartment"]][(c["condition"], c["kind"])].append(c)

    def groups(L, key="smaller"):
        g = {}
        for c in L:
            v = c[key] if c[key] != "" else 0
            if c["independence_group"] not in g or v > g[c["independence_group"]][0]:
                g[c["independence_group"]] = (v, c)
        return sorted(g.values(), key=lambda x: -x[0])
    rows = []
    for comp in sorted(m):
        s, a = m[comp][("smoking", "bulk expression")], m[comp][("AD", "bulk expression")]
        gs, ga, gsb = groups(s), groups(a), groups(s, "smaller_broad")
        gs = [x for x in gs if x[0] >= 2]; gsb = [x for x in gsb if x[0] >= 2]; ga = [x for x in ga if x[0] >= 2]
        s20, a20 = [x for x in gs if x[0] >= 20], [x for x in ga if x[0] >= 20]
        lvl = ("Level 2 (to confirm)" if len(gs) >= 2 and len(ga) >= 2 and s20 and a20 else "Level 1 (to confirm)" if s20 and a20 else "below Level 1")
        lvl_b = ("Level 2 (to confirm)" if len(gsb) >= 2 and len(ga) >= 2 and [x for x in gsb if x[0] >= 20] and a20 else
                 "Level 1 (to confirm)" if [x for x in gsb if x[0] >= 20] and a20 else "below Level 1")
        wc = groups(s, "within_controls"); wc20 = [x for x in wc if x[0] >= 20]
        best = lambda G: "; ".join(f"{c['id']}({c['group_a']}v{c['group_b']})" for _, c in G[:6])
        other = lambda cond, k: len({c["independence_group"] for c in m[comp][(cond, k)]})
        rows.append((comp, len(gs), len(s20), best(gs), len(ga), len(a20), best(ga), lvl, lvl_b, len(wc20),
                     other("smoking", "single-cell / single-nucleus"), other("AD", "single-cell / single-nucleus"),
                     other("smoking", "small RNA (miRNA)"), other("AD", "small RNA (miRNA)")))
    hdr = ["compartment", "smoking_groups", "smoking_groups_20plus", "smoking_largest", "AD_groups", "AD_groups_20plus", "AD_largest", "gate_strict",
           "gate_broad_incl_ever", "smoking_groups_20plus_within_controls", "smoking_single_cell_groups", "AD_single_cell_groups", "smoking_miRNA_groups",
           "AD_miRNA_groups"]
    with open(HERE + "H0c_matrix.tsv", "w") as h:
        h.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    disp = disposition(ser, coh, info, cur)
    print(collections.Counter(c["kind"] for c in coh))
    print(f"disposition: {len(disp)} series; in gate {sum(o['decision'].startswith('in gate') for o in disp)}; "
          f"flagged for hand review {sum(bool(o['hand_review']) for o in disp)}")
    for r in rows:
        print(f"{r[0]:<48} smoking {r[1]:>3} groups ({r[2]} >=20; {r[9]} >=20 within controls) | AD {r[4]:>3} groups ({r[5]} >=20) | {r[7]} | broad {r[8]}")


if __name__ == "__main__":
    sys.exit(main())
