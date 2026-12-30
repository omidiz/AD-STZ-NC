"""Stage 2, Screen 2: full sample metadata of every cohort still in scope (S2_criteria.md sections 4-6). Runs on Kaggle.
No expression value is opened: the script reads sample records (GEO SOFT brief view, ArrayExpress SDRF), file lists and the header
rows of GEO series-matrix files. Of a matrix it reads the header and only COUNTS the data lines (to tell an empty matrix from a full
one); the values are not parsed or stored.
Scope: every record that S2_screen1.py leaves INCL or UNC (S2_screen1.tsv), or, if that file is missing, every H0c cohort with a usable
data kind (bulk, small RNA, single-cell, panel) plus the series flagged for hand review.
Outputs (analysis/human/stage2/):
  S2b_samples.tsv.gz   one row per sample: categories, age, sex, PMI, RIN, pH, cause of death, alcohol, psychiatric, race, donor ID,
                       time point, SRA link, sample files, all characteristics (for hand review)
  S2b_cohorts.tsv      one row per record x platform x compartment x analysis cell: donors and samples per arm, age and sex per arm,
                       covariate fields present, repeated samples, flags
  S2b_files.tsv        one row per record: supplementary files by type, series-matrix files (samples in header, data lines), SRA runs
  S2b_overlap.tsv      donor overlap between records: shared donor IDs and shared demographic tuples (age, sex, PMI, race)
  S2b_summary.txt
Run from the repository root:  python3 -I analysis/human/stage2/S2b_sample_audit.py   (S2B_TEST=5 reads only 5 records;
S2B_IDS=GSE1,GSE2 reads only those)"""
import collections, csv, gzip, json, os, re, statistics, sys, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
HUM = os.path.dirname(HERE.rstrip("/")) + "/"
sys.path.insert(0, HUM)
import H0_feasibility as H  # noqa: E402  classification rules of P0
import H0c_feasibility_matrix as C  # noqa: E402  compartments and curation of P0
import H0e_arrayexpress as AE  # noqa: E402  SDRF reader

CACHE = os.environ.get("S2_CACHE", "/kaggle/temp/s2_cache" if os.path.isdir("/kaggle") else "/tmp/s2_cache")
os.makedirs(CACHE, exist_ok=True)
TEST = int(os.environ.get("S2B_TEST", "0") or 0)
UA = {"User-Agent": "Mozilla/5.0 (systematic-review screening; ND-AD protocol)"}

F = {  # covariate fields (key regexes); the first matching key of a sample is used
    "age": re.compile(r"(^|[^a-z])(age|aod)([^a-z]|$)|age.?at.?death|age.?\(y|age_?years|^age", re.I),
    "sex": re.compile(r"\bsex\b|gender", re.I),
    "pmi": re.compile(r"\bpmi\b|post.?mortem.?(interval|delay)|autolysis", re.I),
    "rin": re.compile(r"\brin\b|rna.?integrity|\brqn\b", re.I),
    "ph": re.compile(r"(^|[^a-z])ph([^a-z]|$)|brain.?ph", re.I),
    "cause_of_death": re.compile(r"cause.?of.?death|manner.?of.?death|agonal|mode.?of.?death|\bcod\b|death.?cause", re.I),
    "alcohol": re.compile(r"alcohol|\baud\b|drink|ethanol", re.I),
    "psychiatric": re.compile(r"psychiat|schizo|bipolar|depress|\bmdd\b|axis|suicid|ptsd", re.I),
    "race": re.compile(r"race|ethnic|ancestr", re.I),
    "donor_id": re.compile(r"donor|subject|individual|patient|participant|brain.?(number|num|id)|\bbr.?num|case.?id|\bid\b|identifier|"
                           r"person", re.I),  # not 'pair' or 'family': those group several donors (round-2 review)
    "time_point": re.compile(r"time.?point|visit|\bday\b|week|month|baseline|follow.?up|\btime\b|wave", re.I),
}
NOT_AGE = re.compile(r"stage|passage|onset|diagnos|smok|start|stop|quit|menarche|gestation", re.I)
STRONG_DONOR = re.compile(r"donor|subject|individual|patient|participant|person|brain.?(number|num|id)|\bbr.?num|case.?id", re.I)


def donor_key(kv, n):
    """Donor-ID field of a series: the matching key with the most distinct values (not binary). A key named for the donor (patient,
    subject, donor, individual ...) needs at least 3 values and 5% of the samples, so that repeated designs are found (GSE97474:
    2714 samples of 190 patients); a generic key ('id', 'identifier') needs 30% of the samples."""
    cand = [(len(v), k) for k, v in kv.items() if F["donor_id"].search(k) and not NOT_DONOR.search(k) and len(v) >= 3
            and len(v) >= (0.05 if STRONG_DONOR.search(k) else 0.3) * n]
    return max(cand)[1] if cand else ""


NOT_DONOR = re.compile(r"has_value|indicator|flag|batch|plate|lane|chip|array|run|well|position|slide|sex|age|status|group", re.I)


def get(url, tries=5, timeout=120, binary=False):
    err = None
    for i in range(tries):
        H.THROTTLE.wait(url)  # per-host rate limit shared by all threads
        try:
            x = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()
            return x if binary else x.decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return b"" if binary else ""
            err = e; time.sleep(3 * (i + 1))
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(3 * (i + 1))
    raise RuntimeError(f"{url[:140]}: {err}")


def cached(name, fn):
    f = os.path.join(CACHE, name)
    if os.path.exists(f) and os.path.getsize(f) > 20:
        return open(f, encoding="utf-8").read()
    t = fn(); open(f, "w", encoding="utf-8").write(t)
    return t


def geo_samples(gse):
    """Sample records (brief view: no data tables) with supplementary files and relations."""
    txt = cached(f"{gse}_gsm.txt", lambda: get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"))
    out, cur = [], None
    for line in txt.split("\n"):
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=")[-1].strip(), "title": "", "source": "", "desc": "", "org": "", "platform": "", "strategy": "",
                   "molecule": "", "char": [], "files": [], "sra": ""}
            out.append(cur)
        elif cur is not None and line.startswith("!Sample_"):
            k, _, v = line.partition(" = "); k = k[8:]; v = v.strip()
            if k == "title": cur["title"] = v
            elif k in ("source_name_ch1", "source_name_ch2"): cur["source"] = (cur["source"] + " / " + v) if cur["source"] else v
            elif k == "organism_ch1": cur["org"] = v
            elif k == "description": cur["desc"] = (cur["desc"] + " " + v)[:400]
            elif k == "platform_id": cur["platform"] = v
            elif k == "library_strategy": cur["strategy"] = v
            elif k == "molecule_ch1": cur["molecule"] = v
            elif k.startswith("supplementary_file") and v and v.upper() != "NONE": cur["files"].append(v.rsplit("/", 1)[-1])
            elif k == "relation" and v.startswith("SRA:"): cur["sra"] = v.rsplit("=", 1)[-1]
            elif k in ("characteristics_ch1", "characteristics_ch2"):
                kk, sep, vv = v.partition(":")
                cur["char"].append((kk.strip().lower(), vv.strip()) if sep else ("", v))
    return [s for s in out if "Homo sapiens" in s["org"]]


def ftp_dir(gse, sub):
    n = gse[3:]; stub = ("GSE" + n[:-3] + "nnn") if len(n) > 3 else "GSEnnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/{sub}/"
    t = cached(f"{gse}_{sub}.html", lambda: get(url) or "none")
    return url, [n for n in re.findall(r'href="([^"?/][^"]*)"', t) if "://" not in n]


FILE_TYPES = [("CEL", r"\.cel(\.gz)?$"), ("IDAT", r"\.idat(\.gz)?$"), ("counts", r"count|htseq|featurecount|readcount|raw.?reads|\.rcc"),
              ("TPM/FPKM", r"tpm|fpkm|rpkm|cpm"), ("normalized", r"norm|rma|quantile|log2|processed|expr"),
              ("single-cell", r"\.h5$|\.mtx|barcodes|matrix\.mtx|\.loom|\.h5ad|\.rds"), ("archive", r"\.tar$|\.zip$"),
              ("non-normalized", r"non.?norm|unnorm|raw"), ("other", r".")]


def ftype(name):
    n = name.lower()
    return next(t for t, rx in FILE_TYPES if re.search(rx, n))


def matrix_info(gse):
    """Series-matrix files: number of samples in the header and number of data lines (values are not parsed)."""
    url, names = ftp_dir(gse, "matrix")
    res = []
    for nm in names:
        if not nm.endswith("_series_matrix.txt.gz"):
            continue
        key = os.path.join(CACHE, f"{nm}.info.json")
        if os.path.exists(key):
            res.append(json.load(open(key))); continue
        info = {"file": nm, "samples": 0, "data_lines": 0}
        try:
            H.THROTTLE.wait(url + nm)
            with urllib.request.urlopen(urllib.request.Request(url + nm, headers=UA), timeout=300) as r:
                z = gzip.GzipFile(fileobj=r); inside = False
                for raw in z:
                    if not inside:
                        if raw.startswith(b"!series_matrix_table_begin"):
                            inside = True; hdr = next(z, b""); info["samples"] = max(0, hdr.count(b"\t"))
                        continue
                    if raw.startswith(b"!series_matrix_table_end"):
                        break
                    info["data_lines"] += 1
        except Exception as e:  # noqa: BLE001
            info["error"] = str(e)[:80]
        json.dump(info, open(key, "w")); res.append(info)
    return res


def first_num(v):
    m = re.search(r"\d+(\.\d+)?", v or "")
    return float(m.group(0)) if m else None


def fields_of(char):
    out = {}
    for name, rx in F.items():
        if name == "donor_id":
            continue
        for k, v in char:
            if rx.search(k) and v and not H.MISSING.match(v.strip().lower()):
                if name == "age" and NOT_AGE.search(k):
                    continue
                if name in ("alcohol", "psychiatric") and H.K_SMOKE.search(k):
                    continue
                out[name] = (k, v); break
    return out


def scope():
    s1 = HERE + "S2_screen1.tsv"
    if os.path.exists(s1):
        with open(s1) as h:
            return sorted({r["id"] for r in csv.DictReader(h, delimiter="\t") if r["decision"] in ("INCL", "UNC")
                           and re.match(r"GSE\d|E-[A-Z]{4}-", r["id"])})
    ids = set()
    for r in C.read("H0c_cohorts.tsv"):
        if not r["kind"].startswith(("not usable", "excluded")):
            ids.add(r["id"])
    for r in C.read("H0c_disposition.tsv"):
        if r["hand_review"]:
            ids.add(r["GSE"])
    return sorted(i for i in ids if re.match(r"GSE\d|E-[A-Z]{4}-", i))


def one(acc, tries=4):
    """One record; a failed read (e.g. EBI refusing the connection, round 2) is tried again after 30, 60 and 120 seconds."""
    for i in range(tries):
        r = _one(acc)
        if not r[3] or i == tries - 1:
            return r
        time.sleep(30 * 2 ** i)


def _one(acc):
    try:
        if acc.startswith("GSE"):
            S = geo_samples(acc)
            _, sup = ftp_dir(acc, "suppl")
            files = {"supplementary": sup, "matrix": matrix_info(acc)}
        else:
            S, _ = AE.samples(acc)
            S = [dict(s, files=[], sra="") for s in (S or [])]
            files = {"supplementary": [], "matrix": []}
        return acc, S, files, ""
    except Exception as e:  # noqa: BLE001
        return acc, [], {"supplementary": [], "matrix": []}, f"ERROR {str(e)[:100]}"


def main():
    """S2B_MODE=all (default); S2B_MODE=shard with SHARD / NSHARDS: audit the records whose position in the scope list modulo NSHARDS is
    SHARD and save the part (parts/S2b/); S2B_MODE=merge with NSHARDS: join the parts and write the outputs."""
    mode, N, k = os.environ.get("S2B_MODE", "all"), int(os.environ.get("NSHARDS", "1") or 1), int(os.environ.get("SHARD", "0") or 0)
    cur = collections.defaultdict(list)
    for r in C.read("H0c_curation.tsv"):
        cur[r["id"]].append(r)
    pdir = os.environ.get("S2B_PARTS", HERE + "parts/S2b/").rstrip("/") + "/"  # round 2: parts/r2/S2b/
    if mode == "rebuild":  # no network: rebuild the cohort table and the overlap from S2b_samples.tsv.gz
        with gzip.open(HERE + "S2b_samples.tsv.gz", "rt") as h:
            samples = list(csv.DictReader(h, delimiter="\t"))
        # donor IDs again from the saved characteristics, with the current donor-key rule
        bys = collections.defaultdict(list)
        for x in samples:
            try:
                x["_ch"] = [tuple(p) for p in json.loads(x["characteristics"])]
            except Exception:  # noqa: BLE001  JSON cut at 1500 characters: the key/value pairs that are complete
                x["_ch"] = re.findall(r'\["((?:[^"\\]|\\.)*)", "((?:[^"\\]|\\.)*)"\]', x["characteristics"]) or None
            bys[x["id"]].append(x)
        for acc, L in bys.items():
            if any(x["_ch"] is None for x in L):
                continue
            kv = collections.defaultdict(set)
            for x in L:
                for k, v in x["_ch"]:
                    kv[k].add(v)
            dk = donor_key(kv, len(L))
            if dk and sum(1 for x in L if any(k == dk for k, _ in x["_ch"])) < 0.95 * len(L):
                continue  # the key is missing in cut records: keep what was found at audit time
            for x in L:
                v = next((v for k, v in x["_ch"] if k == dk), "") if dk else ""
                x["donor_id"], x["donor_key"] = (v[:60], dk[:40]) if v else ("", "")
        for x in samples:
            x.pop("_ch", None)
        cols = list(samples[0]) if samples else ["id"]
        with gzip.open(HERE + "S2b_samples.tsv.gz", "wt", newline="") as h:
            w = csv.DictWriter(h, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(samples)
        co = cohort_table(samples, cur); ov = overlap_table(samples)
        with open(HERE + "S2b_summary.txt", "a") as h:
            h.write(f"rebuilt {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())} without network (S2B_MODE=rebuild; rows split by blood cell type and, "
                    f"without donor IDs, by brain region; overlap by GSM, ArrayExpress copy, donor IDs, age-sex-PMI): cohort rows {len(co)}; overlap pairs {len(ov)}\n")
        print(f"rebuilt from {len(samples)} samples: cohort rows {len(co)}; overlap pairs {len(ov)}", flush=True)
        return
    if mode == "merge":
        samples, filerows, errors, nids = [], [], [], 0
        for i in range(N):
            with gzip.open(pdir + f"part_{i}of{N}.json.gz", "rt") as h:
                d = json.load(h)
            samples += d["samples"]; filerows += d["files"]; errors += [tuple(e) for e in d["errors"]]; nids += d["n_ids"]
        print(f"merged {N} parts: {nids} records, {len(samples)} samples", flush=True)
        return finish(samples, filerows, errors, nids, cur)
    ids = os.environ["S2B_IDS"].split(",") if os.environ.get("S2B_IDS") else scope()
    if TEST:
        ids = ids[:TEST]
    if N > 1:
        ids = [x for j, x in enumerate(ids) if j % N == k]
    print(f"records in scope: {len(ids)}" + (f" (shard {k} of {N})" if N > 1 else ""), flush=True)
    samples, filerows, errors = gather(ids, cur)
    if mode == "shard":
        os.makedirs(pdir, exist_ok=True)
        with gzip.open(pdir + f"part_{k}of{N}.json.gz", "wt") as h:
            json.dump({"shard": k, "nshards": N, "n_ids": len(ids), "samples": samples, "files": filerows, "errors": errors}, h)
        print(f"part written: {pdir}part_{k}of{N}.json.gz", flush=True)
        return
    finish(samples, filerows, errors, len(ids), cur)


def gather(ids, cur):
    samples, filerows, errors = [], [], []
    with ThreadPoolExecutor(H.WORKERS) as ex:  # parallel; GEO requests are rate-limited per host by H0's throttle
        for n, (acc, S, files, err) in enumerate(ex.map(one, ids), 1):
            if n % 50 == 0:
                print(f"  {n} / {len(ids)}", flush=True)
            if err:
                errors.append((acc, err))
            kv = collections.defaultdict(set)
            for s in S:
                for k, v in s["char"]:
                    kv[k].add(v)
            # donor-ID field of the series: the matching key with the most distinct values (at least 30% of the samples, not binary)
            dkey = donor_key(kv, len(S))
            minage = [float(c["value"]) for c in cur.get(acc, []) if c["field"] == "min_age"]
            for s in S:
                tis, tclass, sm, dx, dtext, src = H.describe(s, kv)
                comp = C.compartment(tclass, tis) if tclass in ("brain", "blood") else tclass
                for c in cur.get(acc, []):
                    if re.search(c["tissue_regex"], tis, re.I):
                        if c["field"] == "compartment":
                            comp = c["value"]
                        elif c["field"] == "dx_map":
                            dx = dict(x.split("=") for x in c["value"].split(";")).get(dx, dx)
                fo = fields_of(s["char"])
                if dkey:
                    v = next((v for k, v in s["char"] if k == dkey), "")
                    if v:
                        fo["donor_id"] = (dkey, v)
                if minage and (first_num(fo.get("age", ("", ""))[1]) is None or first_num(fo["age"][1]) < minage[0]):
                    continue  # curation 'min_age' (e.g. adults only in GSE30272)
                samples.append({"id": acc, "gsm": s["gsm"], "platform": s["platform"], "tissue_class": tclass, "compartment": comp, "tissue": tis[:80],
                                "smoking": sm, "smoking_source": src, "diagnosis": dx, "diagnosis_text": dtext[:60],
                                **{k: (fo[k][1][:60] if k in fo else "") for k in F}, "donor_key": fo.get("donor_id", ("", ""))[0][:40],
                                "sra": s.get("sra", ""), "sample_files": ";".join(sorted({ftype(f) for f in s.get("files", [])})),
                                "title": s["title"][:80], "characteristics": json.dumps(s["char"], ensure_ascii=False)[:1500]})
            sup = files["supplementary"]
            filerows.append({"id": acc, "n_samples": len(S), "sra_linked_samples": sum(1 for s in S if s.get("sra")),
                             "supplementary_types": "; ".join(f"{t}({n})" for t, n in collections.Counter(ftype(f) for f in sup).most_common()),
                             "supplementary_files": "; ".join(sup)[:600],
                             "sample_file_types": "; ".join(f"{t}({n})" for t, n in collections.Counter(ftype(f) for s in S for f in s.get("files", [])).most_common()),
                             "matrix": "; ".join(f"{m['file']}: {m['samples']} samples x {m['data_lines']} lines" + (f" (error {m['error']})" if m.get("error") else "")
                                                 for m in files["matrix"]),
                             "status": err or "ok"})
    return samples, filerows, errors


def finish(samples, filerows, errors, nids, cur):
    cols = list(samples[0]) if samples else ["id"]
    with gzip.open(HERE + "S2b_samples.tsv.gz", "wt", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(samples)
    with open(HERE + "S2b_files.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(filerows[0]) if filerows else ["id"], delimiter="\t"); w.writeheader(); w.writerows(filerows)
    cohorts = cohort_table(samples, cur)
    overlap = overlap_table(samples)
    with open(HERE + "S2b_summary.txt", "w") as h:
        h.write(f"Screen 2 sample audit, {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}\nrecords {nids}; read errors {len(errors)}; "
                f"samples {len(samples)}; cohort rows {len(cohorts)}; overlap pairs {len(overlap)}\n")
        for a, e in errors:
            h.write(f"  error {a}: {e}\n")
    print(open(HERE + "S2b_summary.txt").read(), flush=True)


ARMS = {  # cell -> (column, arm A categories, arm B categories)
    "SMK-CN": ("smoking", {"current"}, {"never"}), "SMK-CF": ("smoking", {"current"}, {"former"}), "SMK-CNC": ("smoking", {"current"}, {"non"}),
    "SMK-EN": ("smoking", {"current", "former", "ever"}, {"never"}), "AD-C": ("diagnosis", {"AD"}, {"control"}),
    "AD-MCI": ("diagnosis", {"MCI"}, {"control"}), "AD-PATH": ("diagnosis", {"pathology_only"}, set()),
}


CELLTYPE = [("CD4 T cells", r"\bcd4\b|cd4\+|helper t"), ("CD8 T cells", r"\bcd8\b|cd8\+|cytotoxic t"), ("T cells", r"\bt[- ]?cells?\b|\bcd3\b"),
            ("monocytes", r"monocyte|\bcd14\b|cd14\+"), ("B cells", r"\bb[- ]?cells?\b|\bcd19\b|cd19\+"), ("NK cells", r"\bnk\b|natural killer|\bcd56\b"),
            ("neutrophils", r"neutrophil|granulocyte"), ("platelets", r"platelet"), ("macrophages", r"macrophage"), ("dendritic cells", r"dendritic"),
            ("PBMC", r"pbmc|peripheral blood mononuclear|mononuclear")]
REGION = [("caudate", r"caudate"), ("putamen", r"putamen"), ("nucleus accumbens", r"accumbens|\bnac\b"), ("orbitofrontal", r"orbitofrontal|\bofc\b|\bba ?11\b"),
          ("dlpfc", r"dorsolateral|dlpfc|\bba ?(9|46)\b"), ("BA10", r"\bba ?10\b|frontal pole"), ("cingulate", r"cingulate|\bba ?(24|25|32)\b|\bcg25\b"),
          ("insula", r"insula"), ("subiculum", r"subiculum"), ("CA1", r"\bca1\b"), ("dentate gyrus", r"dentate"), ("hippocampus", r"hippocamp"),
          ("entorhinal", r"entorhinal"), ("amygdala", r"amygdala"), ("cerebellum", r"cerebell"), ("superior temporal", r"superior temporal|\bba ?22\b"),
          ("temporal", r"temporal"), ("parietal", r"parietal"), ("occipital", r"occipital|visual cortex|\bv1\b"), ("frontal", r"frontal|prefrontal")]


def subtype(s, has_donor):
    """Rows are split by blood cell type (always: different cell types are different assays) and, when the series has no donor ID,
    by brain region, so that one row holds about one sample per donor."""
    t = re.sub(r"[^a-z0-9+]+", " ", (s["tissue"] or "").lower())  # "pbmc_cd8" -> "pbmc cd8", so that word boundaries work
    if s["tissue_class"] == "blood" and s["compartment"].startswith("blood: PBMC"):
        return next((lab for lab, rx in CELLTYPE if re.search(rx, t)), "")
    if s["tissue_class"] == "brain" and not has_donor:
        return next((lab for lab, rx in REGION if re.search(rx, t)), "")
    return ""


def cohort_table(samples, cur):
    by0 = collections.defaultdict(list)
    for s in samples:
        if s["tissue_class"] in ("brain", "blood"):
            by0[(s["id"], s["platform"], s["compartment"])].append(s)
    by = collections.defaultdict(list)
    for (acc, plat, comp), L in by0.items():
        hd = any(s["donor_id"] for s in L)
        for s in L:
            by[(acc, plat, comp, subtype(s, hd))].append(s)
    rows = []
    for (acc, plat, comp, sub), L in sorted(by.items()):
        has_donor = any(s["donor_id"] for s in L)
        donor = lambda s: s["donor_id"] or s["gsm"]
        focus = "; ".join(c["value"] for c in cur.get(acc, []) if c["field"] == "study_focus")
        base = {"id": acc, "platform": plat, "compartment": comp, "subtype": sub, "n_samples": len(L), "n_donors": len({donor(s) for s in L}),
                "donor_field": collections.Counter(s["donor_key"] for s in L if s["donor_key"]).most_common(1)[0][0] if has_donor else "",
                "tissues": "; ".join(f"{t}({n})" for t, n in collections.Counter(s["tissue"] for s in L).most_common(3))[:120],
                **{f"has_{k}": sum(1 for s in L if s[k]) for k in ("age", "sex", "pmi", "rin", "ph", "cause_of_death", "alcohol", "psychiatric", "race", "time_point")},
                "smoking_from_text": sum(1 for s in L if s["smoking_source"] in ("text", "value")), "study_focus": focus}
        for cell, (col, A, B) in ARMS.items():
            yesno = cell == "SMK-CNC" and not any(s["smoking"] == "current" for s in L) and any(s["smoking"] == "ever" for s in L)
            if yesno:
                A = {"ever"}  # stage-2 fix (2026-12-30): 'smoker: yes / no' or 0/1 codes ('ever' v 'non') are SMK-CNC until Screen 3
            a = [s for s in L if s[col] in A]; b = [s for s in L if s[col] in B]
            if len(a) < 2 or (B and len(b) < 2):
                continue
            da, db = {donor(s) for s in a}, {donor(s) for s in b}
            ages = lambda X: [x for x in (first_num(s["age"]) for s in X) if x is not None]
            aa, ab = ages(a), ages(b)
            fmt = lambda X: f"{statistics.median(X):.0f} [{min(X):.0f}-{max(X):.0f}]" if X else ""
            sex = lambda X: "/".join(str(sum(1 for s in X if s["sex"][:1].lower() == c)) for c in ("m", "f"))
            flags = []
            if focus: flags.append("STUDYFOCUS")
            if len(a) + len(b) > len(da | db): flags.append("REPEAT")
            if not has_donor: flags.append("NO-DONOR-ID")
            if aa and ab and (min(aa) > max(ab) or min(ab) > max(aa) or abs(statistics.median(aa) - statistics.median(ab)) > 15): flags.append("AGE-GAP")
            if any(s["smoking_source"] in ("text", "value") for s in a + b): flags.append("TEXT")
            if yesno: flags.append("YESNO")
            within = ""
            if col == "smoking":
                wa = {donor(s) for s in a if s["diagnosis"] == "control"}; wb = {donor(s) for s in b if s["diagnosis"] == "control"}
                within = f"{len(wa)} v {len(wb)}" if wa or wb else ""
            rows.append({**base, "cell": cell, "donors_A": len(da), "donors_B": len(db), "samples_A": len(a), "samples_B": len(b),
                         "age_A": fmt(aa), "age_B": fmt(ab), "sex_A_m/f": sex(a), "sex_B_m/f": sex(b), "within_controls": within, "flags": " ".join(flags)})
    with open(HERE + "S2b_cohorts.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]) if rows else ["id"], delimiter="\t"); w.writeheader(); w.writerows(rows)
    return rows


def norm_id(v):
    x = re.sub(r"[^a-z0-9]", "", (v or "").lower())
    if re.fullmatch(r"(patient|pat|pt|subject|subj|sample|donor|case|control|ctrl|cont|ad|hc|nc|ci|mci|id|ind|individual|person|[a-z])\d{1,3}", x):
        return ""  # stage-2 fix (2026-12-30): generic labels such as 'patient11' or 'ad10' recur in unrelated series (false overlaps)
    return x if len(x) >= 4 and re.search(r"\d", x) and not re.fullmatch(r"\d{1,4}", x) else ""


def overlap_table(samples):
    """Pairs of records that hold the same donors or samples, by four signals:
    - shared GSM IDs (a SuperSeries and its SubSeries, or one series re-deposited);
    - an ArrayExpress copy of a GEO series (E-GEOD-n and GSEn);
    - shared normalized donor IDs (>= 3);
    - shared (age, sex, PMI, race) tuples (>= 3 and >= 20% of the smaller set).
    Tuples are used only when PMI is recorded: age and sex (with or without race) recur by chance in cohorts of similar age
    (first run: false pairs between unrelated blood cohorts)."""
    ids_by, tup_by, gsm_by = collections.defaultdict(set), collections.defaultdict(set), collections.defaultdict(set)
    cls = {}
    for s in samples:
        if s["tissue_class"] not in ("brain", "blood"):
            continue
        cls[s["id"]] = s["tissue_class"]
        if re.fullmatch(r"GSM\d+", s["gsm"] or ""):
            gsm_by[s["id"]].add(s["gsm"])
        d = norm_id(s["donor_id"])
        if d:
            ids_by[s["id"]].add(d)
        a, p = first_num(s["age"]), first_num(s["pmi"])
        if a is not None and s["sex"] and p is not None:
            tup_by[s["id"]].add((round(a), s["sex"][:1].lower(), round(p, 1), s["race"][:3].lower()))
    mirror = lambda x, y: re.fullmatch(r"E-GEOD-(\d+)", x) and y == "GSE" + x[7:] or re.fullmatch(r"E-GEOD-(\d+)", y) and x == "GSE" + y[7:]
    rows = []
    keys = sorted(set(ids_by) | set(tup_by) | set(gsm_by) | set(cls))
    for i, x in enumerate(keys):
        for y in keys[i + 1:]:
            if cls.get(x) != cls.get(y):
                continue
            sg = gsm_by[x] & gsm_by[y]; sid = ids_by[x] & ids_by[y]; stp = tup_by[x] & tup_by[y]
            small = min(len(tup_by[x]) or 1, len(tup_by[y]) or 1)
            basis = [b for b, ok in (("ArrayExpress copy", mirror(x, y)), ("shared GSM", len(sg) >= 1), ("donor IDs", len(sid) >= 3),
                                      ("age-sex-PMI", len(stp) >= 3 and len(stp) >= 0.2 * small)) if ok]
            if basis:
                rows.append({"record_1": x, "record_2": y, "tissue_class": cls[x], "basis": "; ".join(basis), "shared_gsm": len(sg),
                             "gsm_1": len(gsm_by[x]), "gsm_2": len(gsm_by[y]), "shared_donor_ids": len(sid),
                             "donor_ids_1": len(ids_by[x]), "donor_ids_2": len(ids_by[y]), "shared_age_sex_pmi_race": len(stp),
                             "tuples_1": len(tup_by[x]), "tuples_2": len(tup_by[y]), "examples": "; ".join(sorted(sid)[:5])})
    cols = ["record_1", "record_2", "tissue_class", "basis", "shared_gsm", "gsm_1", "gsm_2", "shared_donor_ids", "donor_ids_1", "donor_ids_2",
            "shared_age_sex_pmi_race", "tuples_1", "tuples_2", "examples"]
    with open(HERE + "S2b_overlap.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
    return rows


if __name__ == "__main__":
    sys.exit(main())
