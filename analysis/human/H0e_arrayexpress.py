"""H0e - human arm, phase P0 (protocol 14): cohorts in ArrayExpress (BioStudies) that are NOT in GEO (metadata only).
H0 reads GEO only. ArrayExpress holds studies submitted directly to EBI (E-MTAB, E-MEXP, E-TABM, ...); E-GEOD studies are copies of
GEO series and are skipped. For every kept study the sample table (SDRF) is read and every sample is classified with the same rules
as H0 (tissue, smoking, diagnosis: H0_feasibility.describe). No expression data are downloaded.
Run from the repository root:   python analysis/human/H0e_arrayexpress.py
Outputs (commit): analysis/human/H0e_studies.tsv (every non-GEO study found, with counts), H0e_gate_smoking.tsv and H0e_gate_AD.tsv
(same columns as the H0 gate tables, so H0c can read them together)."""
import collections, gzip, csv, io, json, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE); sys.path.insert(0, HERE + "../../search")
import H0_feasibility as H  # noqa: E402  same classification rules as H0

SEARCH = "https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search"
QUERIES = ["smoking", "smoker", "smokers", "tobacco", "cigarette", "nicotine", "cotinine", "alzheimer", "alzheimers", "mild cognitive impairment",
           "dementia", "brain", "postmortem", "post-mortem", "cortex", "hippocampus", "nucleus accumbens", "blood", "whole blood", "PBMC",
           "leukocyte", "monocyte", "lymphocyte", "plasma", "serum"]
TOPIC = re.compile(r"smok|tobacco|cigarette|nicotin|cotinin|alzheimer|dementia|cognitive impairment", re.I)
TISSUE = re.compile(r"brain|cortex|cortical|hippocamp|accumbens|striatum|cerebell|amygdal|post.?mortem|blood|pbmc|leu[ck]ocyte|monocyte|"
                    r"lymphocyte|neutrophil|plasma|serum", re.I)
EXPR = re.compile(r"transcription profiling|rna-seq of coding rna|rna-seq of total rna|rna-seq|microrna profiling|non-coding rna profiling|"
                  r"single.?cell|single.?nucleus", re.I)


def get(url, params=None, tries=6, raw=False):
    u = url + ("?" + urllib.parse.urlencode(params) if params else "")
    err = None
    for i in range(tries):
        try:
            b = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "arrayexpress-metadata-screen"}), timeout=180).read()
            return b.decode("utf-8", "replace") if raw else json.loads(b)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e; time.sleep(2 ** (i + 1))
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(2 ** (i + 1))
    raise RuntimeError(f"{err}: {u[:140]}")


def hits():
    out = {}
    for q in QUERIES:
        page, n = 1, 0
        while True:
            j = get(SEARCH, {"query": q, "organism": "Homo sapiens", "pageSize": 100, "page": page})
            hs = j.get("hits", []) if j else []
            for h in hs:
                out.setdefault(h["accession"], {**h, "queries": set()})["queries"].add(q)
            n += len(hs)
            if not hs or n >= j.get("totalHits", 0):
                break
            page += 1; time.sleep(0.3)
        print(f"{q}: {n} hits; distinct {len(out)}", flush=True)
    return out


def samples(acc):
    """Samples of a study from its SDRF, in the H0 sample format (characteristics and factor values as key/value pairs)."""
    txt = get(f"https://www.ebi.ac.uk/biostudies/files/{acc}/{acc}.sdrf.txt", raw=True)
    if not txt:
        return None, ""
    rows = list(csv.reader(io.StringIO(txt), delimiter="\t"))
    if len(rows) < 2:
        return [], ""
    hdr = rows[0]
    geo = ""
    by = {}
    for r in rows[1:]:
        r += [""] * (len(hdr) - len(r))
        name = r[0]
        if name in by:
            continue
        ch, org, tech = [], "", ""
        for h, v in zip(hdr, r):
            m = re.match(r"(characteristics|factor ?value|comment)\s*\[(.+)\]", h.strip(), re.I)
            if m and v.strip():
                k = m.group(2).strip().lower()
                if k == "organism":
                    org = v
                elif re.search(r"geo|gsm|gse", k) or re.match(r"GS[EM]\d+", v):
                    geo = geo or v
                elif m.group(1).lower() != "comment":
                    ch.append((k, v.strip()))
            if h.strip().lower() == "technology type":
                tech = v
        by[name] = {"gsm": name, "title": name, "source": next((v for k, v in ch if k in ("organism part", "cell type", "sampling site")), ""),
                    "desc": "", "org": org, "platform": next((r[i] for i, h in enumerate(hdr) if h.strip().lower() == "array design ref" and r[i]), tech),
                    "strategy": "", "molecule": "", "char": ch}
    return [s for s in by.values() if "homo sapiens" in s["org"].lower()], geo


def collect():
    """The studies whose sample tables are read: search hits with an expression type and a topic or tissue word, plus the S2a accessions."""
    H_ = hits()
    expr = {a: h for a, h in H_.items() if not a.startswith("E-GEOD") and EXPR.search(h.get("content", "") or "")}
    # the sample tables are read for every study whose text names smoking, AD, or a brain or blood tissue
    keep = {a: h for a, h in expr.items() if TOPIC.search(h.get("content", "") or "") or TISSUE.search(h.get("content", "") or "")}
    xf = HERE + "stage2/S2_extra_accessions.tsv"  # stage 2: ArrayExpress accessions found by S2a (Europe PMC, Expression Atlas, OmicsDI)
    if os.path.exists(xf):
        with open(xf) as h:
            xs = [r["accession"] for r in csv.DictReader(h, delimiter="\t") if r["feed"] == "H0e"]
        for a in xs:
            keep.setdefault(a, {"title": "", "content": "added by stage-2 search (S2a)", "release_date": "", "queries": {"S2a"}})
        print(f"S2a extra accessions: {len(xs)}", flush=True)
    print(f"non-GEO expression studies: {len(expr)} of {len(H_)} hits; sample tables to read: {len(keep)}", flush=True)
    return keep


def read(keys):
    def one(acc):
        try:
            return acc, *samples(acc)
        except Exception as e:  # noqa: BLE001
            return acc, None, f"ERROR {str(e)[:60]}"
    got = {}
    with ThreadPoolExecutor(H.WORKERS) as ex:
        for i, (acc, S, geo) in enumerate(ex.map(one, sorted(keys))):
            got[acc] = (S, geo)
            if (i + 1) % 200 == 0:
                print(f"  {i + 1} / {len(keys)}", flush=True)
    return got


def main():
    """H0E_MODE=all (default); shard with SHARD / NSHARDS: read the sample tables of every NSHARDS-th study and save them with the study
    records (H0E_PARTS folder); merge with NSHARDS: classify the samples of all parts and write the outputs. The parts keep the raw
    sample tables, so a later round can re-classify them without new downloads."""
    mode, N, k = os.environ.get("H0E_MODE", "all"), int(os.environ.get("NSHARDS", "1") or 1), int(os.environ.get("SHARD", "0") or 0)
    pdir = os.environ.get("H0E_PARTS", HERE + "stage2/parts/H0e/").rstrip("/") + "/"
    if mode == "merge":
        keep, got = {}, {}
        for i in range(N):
            with gzip.open(pdir + f"part_{i}of{N}.json.gz", "rt") as h:
                d = json.load(h)
            for a, x in d["keep"].items():
                keep[a] = dict(x, queries=set(x["queries"]))
            got.update({a: tuple(v) for a, v in d["got"].items()})
        print(f"merged {N} parts: {len(keep)} studies", flush=True)
    else:
        keep = collect()
        if mode == "shard":
            keep = {a: h for j, (a, h) in enumerate(sorted(keep.items())) if j % N == k}
        got = read(keep)
        if mode == "shard":
            os.makedirs(pdir, exist_ok=True)
            with gzip.open(pdir + f"part_{k}of{N}.json.gz", "wt") as h:
                json.dump({"shard": k, "nshards": N, "keep": {a: dict(x, queries=sorted(x["queries"])) for a, x in keep.items()},
                           "got": got}, h)
            print(f"part written: {pdir}part_{k}of{N}.json.gz ({len(keep)} studies)", flush=True)
            return
    build(keep, got)


def build(keep, got):
    studies, cells = [], collections.Counter()
    for i, (acc, h) in enumerate(sorted(keep.items())):
        S, geo = got[acc]
        S = S or []
        kv = collections.defaultdict(set)
        for s in S:
            for k, v in s["char"]:
                kv[k].add(v)
        D = [H.describe(s, kv) for s in S]
        for s, (tis, tclass, cat, dcat, dtext, src) in zip(S, D):
            cells[(acc, s["platform"], tclass, tis, cat, dcat, src)] += 1
        c_sm, c_t, c_d = (collections.Counter(d[j] for d in D) for j in (2, 1, 3))
        m = re.search(EXPR, h.get("content", "") or ""); etype = m.group(0) if m else "added by stage-2 search (type not checked)"
        studies.append({"accession": acc, "title": h.get("title", ""), "type": etype, "release": h.get("release_date", ""), "n_samples": len(S),
                        "geo_link": geo, "brain": c_t["brain"], "blood": c_t["blood"], "other_tissue": c_t["other"],
                        "smoking_keys": "; ".join(sorted({k for s in S for k, _ in s["char"] if H.K_SMOKE.search(k)}))[:100],
                        "current": c_sm["current"], "never": c_sm["never"], "non": c_sm["non"], "former": c_sm["former"], "ever": c_sm["ever"],
                        "AD": c_d["AD"], "MCI": c_d["MCI"], "control": c_d["control"], "other_disease": c_d["other_disease"],
                        "queries": ";".join(sorted(h["queries"])), "status": "ok" if S else (geo or "no SDRF or no human samples")})
    cols = list(studies[0]) if studies else []
    with open(HERE + "H0e_studies.tsv", "w") as f:
        f.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]).replace("\t", " ") for c in cols) + "\n" for r in studies))
    agg = collections.defaultdict(collections.Counter)
    for (acc, p, tclass, tis, cat, dcat, src), n in cells.items():
        a = agg[(acc, p, tclass, tis)]; a["sm_" + cat] += n; a["dx_" + dcat] += n; a["n"] += n
        a["cur_" + dcat] += n if cat == "current" else 0; a["nonsm_" + dcat] += n if cat in ("never", "non") else 0
        a["sm_from_text"] += n if src == "text" else 0
    meta = {s["accession"]: s for s in studies}
    sm_rows, ad_rows = [], []
    for (acc, p, tclass, tis), a in agg.items():
        m = meta[acc]; non = a["sm_never"] + a["sm_non"]
        if a["sm_current"] + a["sm_ever"] >= 2 and non >= 2 and tclass in ("brain", "blood"):
            sm_rows.append((tclass, acc, p, tis, a["n"], a["sm_current"], a["sm_never"], a["sm_non"], a["sm_former"], min(a["sm_current"], non),
                            a["sm_ever"], a["sm_coded_unclear"] + a["sm_conflict"], a["sm_from_text"], a["cur_control"], a["nonsm_control"], a["cur_AD"],
                            a["nonsm_AD"], a["cur_other"], a["nonsm_other"], m["type"], "", "ArrayExpress", m["smoking_keys"], m["title"][:110]))
        if a["dx_AD"] >= 2 and a["dx_control"] >= 2 and tclass in ("brain", "blood"):
            ad_rows.append((tclass, acc, p, tis, a["n"], a["dx_AD"], a["dx_control"], a["dx_MCI"], min(a["dx_AD"], a["dx_control"]),
                            a["dx_other_disease"] + a["dx_AD_mixed"], a["dx_ambiguous"], a["sm_current"], non, m["type"], "", "ArrayExpress", m["title"][:110]))
    sm_hdr = "\t".join(["tissue_class", "GSE", "platform", "tissue", "n_samples", "current", "never", "non_smoker", "former", "smaller_group",
                        "ever_smoker_unclear", "coded_unclear_or_conflict", "smoking_from_text", "current_in_controls", "nonsmokers_in_controls",
                        "current_in_AD", "nonsmokers_in_AD", "current_other_dx", "nonsmokers_other_dx", "type", "strategy", "found_by", "smoking_keys",
                        "title"]) + "\n"  # the H0 gate columns (H0_feasibility.py); the GSE column holds the ArrayExpress accession
    ad_hdr = "\t".join(["tissue_class", "GSE", "platform", "tissue", "n_samples", "AD", "control", "MCI", "smaller_group", "other_disease",
                        "ambiguous", "current_smokers", "non_smokers", "type", "strategy", "found_by", "title"]) + "\n"
    for name, hdr, rows in (("H0e_gate_smoking.tsv", sm_hdr, sm_rows), ("H0e_gate_AD.tsv", ad_hdr, ad_rows)):
        with open(HERE + name, "w") as f:
            f.write(hdr + "".join("\t".join(str(x).replace("\t", " ") for x in r) + "\n" for r in sorted(rows, key=lambda r: (r[0], -r[9 if 'smoking' in name else 8]))))
    print(f"studies read: {len(studies)}; smoking gate rows {len(sm_rows)}; AD gate rows {len(ad_rows)}")
    for r in sorted(sm_rows, key=lambda r: -r[9])[:15]:
        print("  smoking", r[0], r[1], r[3][:30], f"current {r[5]} non/never {r[6] + r[7]} ever {r[10]}", r[-1][:60])
    for r in sorted(ad_rows, key=lambda r: -r[8])[:15]:
        print("  AD", r[0], r[1], r[3][:30], f"AD {r[5]} control {r[6]}", r[-1][:60])


if __name__ == "__main__":
    sys.exit(main())
