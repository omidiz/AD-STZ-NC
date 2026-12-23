"""H0 - human arm, phase P0 (protocol 14): feasibility from metadata only. No expression data are read and no test is made.
Question: in which human tissues do BOTH conditions (smoking / nicotine phenotype and Alzheimer's disease) have analysable cohorts,
so that the two-level gate of protocol 5.3 can be assessed before any differential expression?
The smoking side is looked at first and most widely, because it is the scarce side (lesson of the rodent arm, 2026-11-15).
Steps:
  1  GEO series of the human search streams of the protocol (search/run_geo_counts.py: A AD brain, B smoking brain, C1 AD blood,
     C2 smoking blood, D other substance use, H1 miRNA), with today's counts.
  2  Sample-level search: human GEO samples whose own record mentions smoking (smoker, tobacco, nicotine, cotinine ...) together with
     a brain or a blood term. Their series are added: smoking status is often a covariate of series on another topic (alcohol,
     psychiatric, ageing), which the series-level search does not find (protocol 6.2).
  3  For every series of 1 and 2 (and the series named in Appendix B): the sample records (title, source, characteristics) from GEO.
     Per sample: tissue (as written, and brain / blood / other), smoking field and category (current / never / former /
     non-smoker = never or former not told apart / numeric / other), diagnosis field and category (AD / MCI / control / other).
  4  Tables for the gate: series x tissue with smokers and non-smokers; series x tissue with AD and controls.
Categories come from regular expressions on the depositors' words; they are a first pass for screening and are checked by hand
before any cohort is used.
Run (Kaggle or any machine with internet), from the repository root:   python analysis/human/H0_feasibility.py
Outputs (commit): analysis/human/H0_streams.tsv, H0_series.tsv.gz, H0_cells.tsv.gz, H0_fields.tsv.gz, H0_gate_smoking.tsv,
                  H0_gate_AD.tsv and H0_summary.txt."""
import collections, datetime, gzip, json, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE + "../../search")
from run_geo_counts import Q  # noqa: E402  the search strings logged in the Search_Log

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
STREAMS = ["A_human_AD_brain", "B_human_smoking_brain", "C1_human_AD_blood", "C2_human_smoking_blood", "D_human_other_SUD_brain", "H1_miRNA_human"]
HS = '"Homo sapiens"[Organism]'
SMOKE = '(smoker OR smokers OR smoking OR nonsmoker OR "non-smoker" OR tobacco OR cigarette OR nicotine OR cotinine)'
GSM_Q = {"GSM_smoking_brain": f'{SMOKE} AND (brain OR cortex OR prefrontal OR hippocampus OR accumbens OR striatum OR postmortem OR "post-mortem" OR cerebellum OR amygdala) AND {HS} AND gsm[ETYP]',
         "GSM_smoking_blood": f"{SMOKE} AND (blood OR PBMC OR leukocyte OR leukocytes OR monocyte OR monocytes OR lymphocyte) AND {HS} AND gsm[ETYP]"}
MIN_GSM = {"GSM_smoking_brain": 4, "GSM_smoking_blood": 10}  # matched samples a series needs to be taken from the sample-level search
KNOWN = ["GSE171936", "GSE20568", "GSE84422", "GSE30272", "GSE44456", "GSE181804"]  # protocol, Appendix B

K_SMOKE = re.compile(r"smok|tobacco|nicotin|cotinin|cigar|pack.?year", re.I)
K_TISSUE = re.compile(r"tissue|region|brain|cell.?type|sample.?type|source|organ\b", re.I)
K_DIAG = re.compile(r"diagnos|disease|status|group|condition|phenotype|braak|cerad|dementia|alzheimer|case|control|cdr|cognit|patholog", re.I)
K_KEEP = re.compile(r"smok|tobacco|nicotin|cotinin|cigar|pack|tissue|region|brain|cell.?type|diagnos|disease|status|group|condition|phenotype|braak|cerad|"
                    r"dementia|alzheimer|cdr|cognit|alcohol|drug|substance|sex|gender|age|pmi|post.?mortem|rin\b|ph\b|cause|race|ethnic|batch|apoe", re.I)
BRAIN = re.compile(r"brain|cortex|cortical|hippocamp|accumbens|striatum|caudate|putamen|amygdal|cerebell|frontal|temporal|parietal|occipital|cingulate|"
                   r"entorhinal|thalam|nigra|dlpfc|\bba ?\d+|gyrus|midbrain|neuron|astrocyte|microglia|white matter|grey matter|gray matter|pons|medulla", re.I)
NOT_BRAIN = re.compile(r"kidney|renal|adrenal|liver|hepat|lung|bronch|airway|nasal|skin|muscle|heart|cardiac|adipose|colon|intestin|stomach|"
                       r"pancrea|breast|prostate|placenta|cord blood|tumou?r|cancer|carcinoma|glioma|glioblastoma|cell line|ipsc|organoid", re.I)  # fix of 2026-12-23
BLOOD = re.compile(r"blood|pbmc|leu[ck]ocyte|monocyte|lymphocyte|neutrophil|plasma|serum|t.?cell|cd4|cd8|cd14|buffy", re.I)


def get(url, params=None, tries=5, timeout=300):
    u = url + ("?" + urllib.parse.urlencode(params) if params else "")
    err = None
    for i in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "geo-metadata-screen"}), timeout=timeout).read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(2 ** (i + 1))
    raise RuntimeError(f"{err}: {u[:120]}")


def search(term):
    """All gds records of a search: list of esummary dicts."""
    x = get(E + "esearch.fcgi", {"db": "gds", "term": term, "usehistory": "y", "retmax": 0})
    n = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
    we = re.search(r"<WebEnv>(\S+)</WebEnv>", x).group(1); qk = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
    out = []
    for start in range(0, n, 500):
        for t in range(5):
            try:
                j = json.loads(get(E + "esummary.fcgi", {"db": "gds", "query_key": qk, "WebEnv": we, "retstart": start, "retmax": 500, "retmode": "json"}))
                if "result" in j:
                    out += [j["result"][u] for u in j["result"]["uids"]]; break
            except Exception:  # noqa: BLE001
                pass
            time.sleep(3 * (t + 1))
        time.sleep(0.4)
    return n, out


def smoke_cat(key, val):
    v = val.lower().strip()
    if re.search(r"pack|cotinin|per day|years|amount|number", key.lower()) or re.fullmatch(r"[\d.]+", v):
        return "numeric"
    if re.search(r"smok|tobacco|nicotin", key.lower()) and re.fullmatch(r"cases?", v):  # e.g. GSE171936 "current smoking status: case" (fix of 2026-12-23)
        return "current"
    if re.search(r"smok|tobacco|nicotin", key.lower()) and re.fullmatch(r"controls?", v):
        return "non"
    if re.search(r"never", v):
        return "never"
    if re.search(r"former|ex[- ]?smok|past|quit|previous", v):
        return "former"
    if re.search(r"non[- ]?smok|^no\b|^n$|negative|^0$|false|^none", v):
        return "non"
    if re.search(r"current|smoker|^yes\b|^y$|positive|^1$|true|^smoking$|^smoke$", v):
        return "current"
    return "other"


def diag_cat(text):
    t = text.lower()
    if re.search(r"mild cognitive|\bmci\b", t):
        return "MCI"
    if re.search(r"alzheimer|\bad\b|\bload\b|dementia", t) and not re.search(r"non[- ]?demented|no dementia|not ad|non[- ]?ad\b|without dementia", t):
        return "AD"
    if re.search(r"control|normal|healthy|non[- ]?demented|no dementia|\bctl\b|\bctrl\b|\bnd\b|unaffected|non[- ]?ad\b", t):
        return "control"
    return "other"


def samples_of(gse):
    """Sample records of a series (GEO SOFT, brief view): list of dicts for the human samples."""
    txt = get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi", {"acc": gse, "targ": "gsm", "form": "text", "view": "brief"})
    out, cur = [], None
    for line in txt.split("\n"):
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=")[-1].strip(), "title": "", "source": "", "org": "", "platform": "", "strategy": "", "molecule": "", "char": []}
            out.append(cur)
        elif cur is not None and line.startswith("!Sample_"):
            k, _, v = line.partition(" = "); k = k[8:]; v = v.strip()
            if k == "title": cur["title"] = v
            elif k in ("source_name_ch1", "source_name_ch2"):  # two-colour arrays often describe the sample in channel 2 (fix of 2026-12-23)
                cur["source"] = (cur["source"] + " / " + v) if cur["source"] else v
            elif k == "organism_ch1": cur["org"] = v
            elif k == "platform_id": cur["platform"] = v
            elif k == "library_strategy": cur["strategy"] = v
            elif k == "molecule_ch1": cur["molecule"] = v
            elif k in ("characteristics_ch1", "characteristics_ch2"):
                kk, sep, vv = v.partition(":")
                cur["char"].append((kk.strip().lower(), vv.strip()) if sep else ("", v))
    time.sleep(0.34)
    return [s for s in out if "Homo sapiens" in s["org"]]


def describe(s):
    """Tissue, smoking and diagnosis of one sample."""
    ch = s["char"]
    sm = [(k, v) for k, v in ch if K_SMOKE.search(k)]
    cats = [smoke_cat(k, v) for k, v in sm]
    cat = next((c for c in ("never", "former", "current", "non") if c in cats), ("numeric" if "numeric" in cats else "other") if sm else "none")
    # tissue: "tissue" / "region" keys first; never a key about a brain bank, source institution or cell sorting (fix of 2026-12-23)
    tk = [(k, v) for k, v in ch if K_TISSUE.search(k) and not K_SMOKE.search(k) and not re.search(r"bank|institut|site|center|centre|sort", k)
          and not re.fullmatch(r"[-\d.,\s]*|na|n/a|", v.lower())]  # numeric values (e.g. a brain pH field) are not a tissue
    tis = next((v for k, v in tk if re.search(r"tissue|region", k)), "") or next((v for k, v in tk), "") or s["source"]
    text = f"{tis} {s['source']}"
    tclass = "other" if NOT_BRAIN.search(text) else "brain" if BRAIN.search(text) else "blood" if BLOOD.search(text) else "other"
    dg = [(k, v) for k, v in ch if K_DIAG.search(k) and not K_SMOKE.search(k) and not K_TISSUE.search(k)]
    dtext = " | ".join(f"{k}: {v}" for k, v in dg[:3])
    cdr = [v for k, v in dg if re.search(r"\bcdr\b|clinical dementia rating", k)]
    # diagnosis from the VALUES of the diagnosis fields: a key name such as "clinical dementia rating" is not a diagnosis (fix of 2026-12-23);
    # a CDR value alone gives 0 = control, 0.5 = MCI, >= 1 = AD (dementia; pathology still to be checked by hand)
    dcat = diag_cat(" | ".join(v for _, v in dg)) if dg else diag_cat(f"{s['title']} {s['source']}")
    if cdr and dcat == "other":
        try:
            x = float(cdr[0]); dcat = "control" if x == 0 else "MCI" if x == 0.5 else "AD"
        except ValueError:
            pass
    return tis.lower()[:60], tclass, cat, dcat, dtext.lower()[:80]


def main():
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    found = collections.defaultdict(set); info = {}; streams = []
    for st in STREAMS:
        n, recs = search(Q[st])
        for r in recs:
            g = "GSE" + str(r.get("gse", "")).split(";")[0] if r.get("entrytype") != "GSE" else r.get("accession", "")
            found[g].add(st[:2].rstrip("_"))
            info[g] = {"title": r.get("title", ""), "type": r.get("gdstype", ""), "n_geo": r.get("n_samples", ""), "pdat": r.get("pdat", ""),
                       "pubmed": ";".join(map(str, r.get("pubmedids", []))), "taxon": r.get("taxon", "")}
        streams.append((st, n, len(recs), Q[st])); print(f"{st}: {n} series", flush=True)
    for st, q in GSM_Q.items():
        n, recs = search(q)
        per = collections.Counter()
        for r in recs:
            for g in str(r.get("gse", "")).split(";"):
                if g:
                    per["GSE" + g] += 1
        keep = [g for g, c in per.items() if c >= MIN_GSM[st]]
        for g in keep:
            found[g].add(st)
        streams.append((st, n, len(keep), q)); print(f"{st}: {n} samples in {len(per)} series; {len(keep)} series with >= {MIN_GSM[st]} matched samples", flush=True)
    for g in KNOWN:
        found[g].add("known")
    todo = sorted(found)
    print(f"series to read: {len(todo)}", flush=True)

    def one(g):
        try:
            return g, samples_of(g), ""
        except Exception as e:  # noqa: BLE001
            return g, [], f"ERROR {str(e)[:80]}"

    series, cells, fields = [], collections.Counter(), collections.Counter()
    done = 0
    with ThreadPoolExecutor(3) as ex:
        for g, S, err in ex.map(one, todo):
            done += 1
            if done % 200 == 0:
                print(f"  {done} / {len(todo)}", flush=True)
            D = [describe(s) for s in S]
            plat = collections.Counter(s["platform"] for s in S)
            for s, (tis, tclass, cat, dcat, dtext) in zip(S, D):
                cells[(g, s["platform"], tclass, tis, cat, dcat, dtext)] += 1
                for k, v in s["char"]:
                    if K_KEEP.search(k):
                        fields[(g, k[:50], v[:60])] += 1
            sm_keys = sorted({k for s in S for k, _ in s["char"] if K_SMOKE.search(k)})
            c_sm = collections.Counter(d[2] for d in D); c_t = collections.Counter(d[1] for d in D); c_d = collections.Counter(d[3] for d in D)
            top_t = collections.Counter(d[0] for d in D).most_common(4)
            i = info.get(g, {})
            series.append({"GSE": g, "found_by": ";".join(sorted(found[g])), "title": i.get("title", ""), "type": i.get("type", ""), "n_geo": i.get("n_geo", ""),
                           "n_human_read": len(S), "platforms": ";".join(f"{p}({n})" for p, n in plat.most_common(4)),
                           "strategy": ";".join(sorted({s["strategy"] for s in S if s["strategy"]})), "molecule": ";".join(sorted({s["molecule"] for s in S if s["molecule"]}))[:60],
                           "brain": c_t["brain"], "blood": c_t["blood"], "other_tissue": c_t["other"], "top_tissues": "; ".join(f"{t} ({n})" for t, n in top_t),
                           "smoking_keys": "; ".join(sm_keys)[:120], "current": c_sm["current"], "never": c_sm["never"], "non": c_sm["non"], "former": c_sm["former"],
                           "smoking_numeric": c_sm["numeric"], "smoking_other": c_sm["other"], "no_smoking_field": c_sm["none"],
                           "AD": c_d["AD"], "MCI": c_d["MCI"], "control": c_d["control"], "diag_other": c_d["other"],
                           "pubmed": i.get("pubmed", ""), "pdat": i.get("pdat", ""), "status": err or "ok"})

    def write(name, header, rows, gz=True):
        op = (lambda f: gzip.GzipFile(f, "wb", mtime=0)) if gz else (lambda f: open(f, "wb"))
        with op(HERE + name) as h:
            h.write(("\t".join(header) + "\n" + "".join("\t".join(str(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n" for r in rows)).encode())

    write("H0_streams.tsv", ["stream", "count", "taken", "date_run", "query"], [(s, n, k, now, q) for s, n, k, q in streams], gz=False)
    cols = list(series[0])
    write("H0_series.tsv.gz", cols, [[r[c] for c in cols] for r in series])
    write("H0_cells.tsv.gz", ["GSE", "platform", "tissue_class", "tissue", "smoking", "diagnosis", "diagnosis_text", "n"], [(*k, n) for k, n in sorted(cells.items())])
    nvals = collections.Counter((g, k) for g, k, _ in fields)
    write("H0_fields.tsv.gz", ["GSE", "key", "value", "n", "distinct_values_of_key"],
          [(g, k, v, n, nvals[(g, k)]) for (g, k, v), n in sorted(fields.items()) if nvals[(g, k)] <= 40])

    # gate tables: series x platform x tissue
    agg = collections.defaultdict(collections.Counter)
    for (g, p, tclass, tis, cat, dcat, _), n in cells.items():
        a = agg[(g, p, tclass, tis)]
        a["sm_" + cat] += n; a["dx_" + dcat] += n; a["n"] += n
        if cat in ("current",):
            a["cur_" + dcat] += n
        if cat in ("never", "non"):
            a["nonsm_" + dcat] += n
    meta = {r["GSE"]: r for r in series}
    sm_rows, ad_rows = [], []
    for (g, p, tclass, tis), a in agg.items():
        m = meta[g]; non = a["sm_never"] + a["sm_non"]
        if a["sm_current"] >= 2 and non >= 2 and tclass in ("brain", "blood"):
            sm_rows.append((tclass, g, p, tis, a["n"], a["sm_current"], a["sm_never"], a["sm_non"], a["sm_former"], min(a["sm_current"], non),
                            a["cur_control"], a["nonsm_control"], a["cur_AD"], a["nonsm_AD"], a["cur_other"], a["nonsm_other"],
                            m["type"], m["strategy"], m["found_by"], m["smoking_keys"], m["title"][:110]))
        if a["dx_AD"] >= 2 and a["dx_control"] >= 2 and tclass in ("brain", "blood"):
            ad_rows.append((tclass, g, p, tis, a["n"], a["dx_AD"], a["dx_control"], a["dx_MCI"], min(a["dx_AD"], a["dx_control"]),
                            a["sm_current"], non, m["type"], m["strategy"], m["found_by"], m["title"][:110]))
    sm_rows.sort(key=lambda r: (r[0], -r[9])); ad_rows.sort(key=lambda r: (r[0], -r[8]))
    write("H0_gate_smoking.tsv", ["tissue_class", "GSE", "platform", "tissue", "n_samples", "current", "never", "non_smoker", "former", "smaller_group",
                                  "current_in_controls", "nonsmokers_in_controls", "current_in_AD", "nonsmokers_in_AD", "current_other_dx", "nonsmokers_other_dx",
                                  "type", "strategy", "found_by", "smoking_keys", "title"], sm_rows, gz=False)
    write("H0_gate_AD.tsv", ["tissue_class", "GSE", "platform", "tissue", "n_samples", "AD", "control", "MCI", "smaller_group", "current_smokers", "non_smokers",
                             "type", "strategy", "found_by", "title"], ad_rows, gz=False)
    ok = [r for r in series if r["status"] == "ok"]
    lines = [f"H0 feasibility, run {now}", f"series read: {len(ok)} of {len(series)} (errors: {len(series) - len(ok)}); human samples: {sum(r['n_human_read'] for r in ok)}",
             f"series with a smoking field: {sum(1 for r in ok if r['smoking_keys'])}",
             f"series x tissue with >= 2 current and >= 2 non/never smokers: brain {sum(r[0] == 'brain' for r in sm_rows)}, blood {sum(r[0] == 'blood' for r in sm_rows)}",
             f"  of these with >= 20 per group: brain {sum(r[0] == 'brain' and r[9] >= 20 for r in sm_rows)}, blood {sum(r[0] == 'blood' and r[9] >= 20 for r in sm_rows)}",
             f"series x tissue with >= 2 AD and >= 2 controls: brain {sum(r[0] == 'brain' for r in ad_rows)}, blood {sum(r[0] == 'blood' for r in ad_rows)}",
             f"  of these with >= 20 per group: brain {sum(r[0] == 'brain' and r[8] >= 20 for r in ad_rows)}, blood {sum(r[0] == 'blood' and r[8] >= 20 for r in ad_rows)}", "",
             "brain, smoking (largest smaller group first):"]
    lines += [f"  {r[1]} {r[2]} | {r[3][:38]} | current {r[5]}, never {r[6]}, non {r[7]}, former {r[8]} | {r[20][:60]}" for r in sm_rows if r[0] == "brain"][:40]
    open(HERE + "H0_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]), flush=True)
    print(f"\nWritten: {HERE}H0_streams.tsv, H0_series.tsv.gz ({len(series)} series), H0_cells.tsv.gz, H0_fields.tsv.gz, H0_gate_smoking.tsv ({len(sm_rows)} rows), "
          f"H0_gate_AD.tsv ({len(ad_rows)} rows), H0_summary.txt")


if __name__ == "__main__":
    sys.exit(main())
