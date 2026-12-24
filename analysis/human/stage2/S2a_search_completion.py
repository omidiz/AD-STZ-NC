"""Stage 2, step S2a: search completion for the human arm (protocol 7; S2_criteria.md section 1). Runs on Kaggle (network-heavy).
Sources not covered by P0:
  1. Europe PMC accession mining: human articles on smoking, AD or other substance use with transcriptome data that cite
     repository accessions (search API + annotations API "Accession Numbers").
  2. Expression Atlas: all human experiments whose description names smoking, nicotine, AD, MCI or dementia.
  3. OmicsDI: transcriptomics datasets on the same topics.
  4. CNCB-NGDC (BioProject / GSA, native PRJCA records) and CNGBdb (native CNP records) on the same topics.
  5. GEO SuperSeries and SubSeries of every series read by H0 (acc.cgi brief text).
  6. Human records handed over by the rodent screens (search/screen1, screen2, screen3: entries that name the human stream).
Outputs (analysis/human/stage2/):
  S2a_search_log.tsv       one row per query: route, database, date, query, hit count, retrieved
  S2a_records.tsv          every accession found, with routes, title, species and whether H0 / H0e / H0f already had it
  S2_extra_accessions.tsv  new GEO and ArrayExpress accessions, read by H0_feasibility.py and H0e_arrayexpress.py on their next run
                           (GEO only after a prefilter on species, data type and topic words; the reason is kept for every series)
Run from the repository root:  python3 -I analysis/human/stage2/S2a_search_completion.py   (S2A_TEST=1 for a short test run).
S2A_PART=epmc_smoking | epmc_ad | epmc_sud | other | georel runs one part (one Kaggle notebook each); S2A_PART=merge joins them."""
import csv, datetime, glob, gzip, json, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
HUM = os.path.dirname(HERE.rstrip("/")) + "/"
sys.path.insert(0, HUM)
import H0_feasibility as H  # noqa: E402  throttle, WORKERS and NCBI API key
ROOT = os.path.dirname(os.path.dirname(HUM.rstrip("/"))) + "/"
CACHE = os.environ.get("S2_CACHE", "/kaggle/temp/s2_cache" if os.path.isdir("/kaggle") else "/tmp/s2_cache")
TEST = bool(os.environ.get("S2A_TEST"))
os.makedirs(CACHE, exist_ok=True)
NOW = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
UA = {"User-Agent": "Mozilla/5.0 (systematic-review search; ND-AD protocol)"}
LOG = []

TOPIC = re.compile(r"smok|tobacco|cigarette|nicotin|cotinin|alzheimer|dementia|cognitive impairment|\bmci\b|alcohol use disorder|"
                   r"alcoholi|opioid|cocaine|cannabis", re.I)
ACC_RX = re.compile(r"\b(GSE\d{3,7}|E-[A-Z]{4}-\d+|PRJ(?:NA|EB|DB|CA)\d+|CNP\d{7}|HRA\d{6}|CRA\d{6}|phs\d{6}|syn\d{6,9}|EGAS\d{11})\b")


def get(url, tries=6, timeout=90, as_json=True):
    if H.NCBI_KEY and "eutils.ncbi.nlm.nih.gov" in url:
        url += "&api_key=" + H.NCBI_KEY
    err = None
    for i in range(tries):
        H.THROTTLE.wait(url)  # per-host rate limit shared by all threads (H0_feasibility.Throttle)
        try:
            x = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read().decode("utf-8", "replace")
            return json.loads(x) if as_json else x
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep(min(60, 2 ** (i + 1)))
    raise RuntimeError(f"{url[:160]}: {err}")


def log(route, db, query, hits, got, filters=""):
    LOG.append({"route": route, "database": db, "date_run": NOW, "filters": filters, "count": hits, "retrieved": got, "query": query})
    print(f"{route}: {hits} hits, {got} retrieved", flush=True)


REC = {}  # accession -> record


def add(acc, db, route, title="", species="", note=""):
    r = REC.setdefault(acc, {"accession": acc, "database": db, "routes": set(), "title": title, "species": species, "notes": set()})
    r["routes"].add(route)
    if title and not r["title"]:
        r["title"] = title
    if species and not r["species"]:
        r["species"] = species
    if note and len(r["notes"]) < 20:  # at most 20 notes per record (a GEO series can be cited by hundreds of articles)
        r["notes"].add(note)


# ---------- 1. Europe PMC ----------
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
ANN = "https://www.ebi.ac.uk/europepmc/annotations_api/annotationsByArticleIds?"
ACC = "(ACCESSION_TYPE:geo OR ACCESSION_TYPE:arrayexpress OR ACCESSION_TYPE:bioproject OR ACCESSION_TYPE:biosample OR ACCESSION_TYPE:gen)"
HUMW = '(human OR humans OR patient* OR participant* OR subject* OR donor* OR postmortem OR "post-mortem" OR individuals OR cohort)'
BR = ('(brain OR postmortem OR "post-mortem" OR cortex OR cortical OR prefrontal OR accumbens OR hippocamp* OR striatum OR amygdala OR '
      'cerebell* OR entorhinal OR temporal)')
BL = "(blood OR PBMC OR PBMCs OR leukocyte* OR leucocyte* OR monocyte* OR lymphocyte* OR neutrophil* OR plasma OR serum OR exosom*)"
OM = ('(transcriptom* OR "RNA-seq" OR "RNA sequencing" OR microarray OR "gene expression" OR "expression profil*" OR "single-cell" OR '
      '"single-nucleus" OR miRNA OR microRNA)')
EQ = {
    "EPMC_H_smoking": f'(smok* OR tobacco OR cigarette* OR nicotine OR "nicotine dependence" OR "tobacco use disorder") AND ({BR} OR {BL}) AND {OM} AND {HUMW} AND {ACC}',
    "EPMC_H_AD": f'(Alzheimer* OR "mild cognitive impairment") AND ({BR} OR {BL}) AND {OM} AND {HUMW} AND {ACC}',
    "EPMC_H_SUD": f'("alcohol use disorder" OR alcoholi* OR "opioid use disorder" OR cocaine OR cannabis) AND {BR} AND {OM} AND {HUMW} AND {ACC}',
}


def europe_pmc(names=None):
    arts = {}
    for name, q in EQ.items():
        if names and name not in names:
            continue
        cur, n, hit = "*", 0, None
        while True:
            j = get(EPMC + urllib.parse.urlencode({"query": q, "format": "json", "pageSize": 1000, "resultType": "lite", "cursorMark": cur}))
            hit = j.get("hitCount"); res = j.get("resultList", {}).get("result", [])
            for r in res:
                k = ("MED:" + r["pmid"]) if r.get("pmid") else ("PMC:" + r["pmcid"]) if r.get("pmcid") else (r.get("source", "") + ":" + r.get("id", ""))
                a = arts.setdefault(k, {"title": r.get("title", ""), "routes": set()}); a["routes"].add(name)
            n += len(res); nxt = j.get("nextCursorMark")
            if not res or not nxt or nxt == cur or (TEST and n >= 100):
                break
            cur = nxt; time.sleep(0.3)
        log(name, "Europe PMC (search API)", q, hit, n, "articles; accessions from the annotations API")
    keys = sorted(arts); found = 0
    chunks = [keys[i:i + 8] for i in range(0, len(keys), 8)]

    def ann(chunk):
        try:
            return chunk, get(ANN + urllib.parse.urlencode({"articleIds": ",".join(chunk), "type": "Accession Numbers", "format": "JSON"}))
        except Exception as e:  # noqa: BLE001
            print("annotations failed", chunk, e, flush=True); return chunk, []
    with ThreadPoolExecutor(H.WORKERS) as ex:  # requests in parallel; results are added in this thread only
        for n, (chunk, j) in enumerate(ex.map(ann, chunks), 1):
            for art in j:
                k = f'{art.get("source")}:{art.get("extId")}'
                a = arts.get(k, {"title": "", "routes": set()})
                for an in art.get("annotations", []):
                    text = an.get("exact", "") + " " + " ".join(t.get("uri", "") for t in an.get("tags", []))
                    for acc in set(ACC_RX.findall(text)):
                        found += 1
                        for rt in a["routes"]:
                            add(acc, db_of(acc), rt, note=f"cited by {k}")
            if n % 500 == 0:
                print(f"  annotations {n * 8} / {len(keys)}", flush=True)
    log("EPMC_annotations:" + ",".join(names or EQ), "Europe PMC (annotations API)", f"{len(keys)} articles", found, found, "Accession Numbers")


def db_of(acc):
    return ("GEO" if acc.startswith("GSE") else "ArrayExpress" if acc.startswith("E-") else "BioProject" if acc.startswith("PRJ")
            else "CNGBdb" if acc.startswith("CNP") else "GSA" if acc.startswith(("HRA", "CRA")) else "dbGaP" if acc.startswith("phs")
            else "Synapse" if acc.startswith("syn") else "EGA" if acc.startswith("EGA") else "other")


# ---------- 2. Expression Atlas ----------
def expression_atlas():
    j = get("https://www.ebi.ac.uk/gxa/json/experiments", timeout=300)
    ex = j.get("experiments", j if isinstance(j, list) else [])
    n = 0
    for e in ex:
        sp = e.get("species", "")
        text = " ".join(str(e.get(k, "")) for k in ("experimentDescription", "experimentalFactors", "experimentProjects"))
        if "Homo sapiens" in str(sp) and TOPIC.search(text):
            acc = e.get("experimentAccession", "")
            g = re.sub(r"^E-GEOD-", "GSE", acc)
            add(g, db_of(g), "EA_human_topic", e.get("experimentDescription", "")[:200], "Homo sapiens", f"Expression Atlas {acc}; {e.get('experimentType', '')}")
            n += 1
    log("EA_human_topic", "Expression Atlas (json/experiments)", "all experiments; species Homo sapiens; description matches the topic words", len(ex), n,
        "topic: " + TOPIC.pattern[:80])


# ---------- 3. OmicsDI ----------
OQ = ["smoking", "smokers", "tobacco", "cigarette", "nicotine", "alzheimer", "mild cognitive impairment", "dementia"]


def omicsdi():
    for t in OQ:
        start, n, total = 0, 0, None
        while True:
            q = f'{t} AND TAXONOMY:"9606" AND omics_type:"Transcriptomics"'
            try:
                j = get("https://www.omicsdi.org/ws/dataset/search?" + urllib.parse.urlencode({"query": q, "start": start, "size": 100}))
            except Exception as e:  # noqa: BLE001
                print("OmicsDI failed", t, e, flush=True); break
            total = j.get("count", 0); ds = j.get("datasets", [])
            for d in ds:
                acc = d.get("id", ""); src = d.get("source", "")
                acc = re.sub(r"^E-GEOD-", "GSE", acc)
                add(acc, db_of(acc) if db_of(acc) != "other" else f"OmicsDI:{src}", "OmicsDI", d.get("title", "")[:200], "Homo sapiens", f"OmicsDI source {src}")
            n += len(ds); start += 100
            if not ds or start >= total or (TEST and n >= 100):
                break
            time.sleep(0.5)
        log(f"OmicsDI:{t}", "OmicsDI (ws/dataset/search)", q, total, n)


# ---------- 4. NGDC and CNGBdb ----------
NG_TERMS = ["smoking", "smoker", "tobacco", "cigarette", "nicotine", "Alzheimer", "Alzheimers", "mild cognitive impairment", "dementia"]


def ngdc():
    api = "https://ngdc.cncb.ac.cn/search/api/specific?"
    for t in NG_TERMS:
        page, total, n = 1, None, 0
        while True:
            try:
                d = get(api + urllib.parse.urlencode({"db": "bioproject", "q": t, "start": (page - 1) * 100, "length": 100}))["result"]["data"]
            except Exception as e:  # noqa: BLE001
                print("NGDC failed", t, e, flush=True); break
            total = d["recordsTotal"]
            for e in d["data"]:
                a = e.get("attrs") or {}; acc = str(a.get("Accession", e.get("id", "")))
                sp = ";".join(e.get("species") or [])
                if acc.startswith("PRJCA") and "Homo sapiens" in sp:
                    add(acc, "BioProject (NGDC)", "NGDC_human", e.get("title") or "", sp, "GSA: " + ";".join(a.get("CrasAcc") or []) + "; " + str(a.get("DataType", "")))
            n += len(d["data"])
            if page * 100 >= total or not d["data"] or TEST:
                break
            page += 1; time.sleep(0.4)
        log(f"NGDC:{t}", "CNCB-NGDC BioProject (search API)", t, total, n, "native PRJCA; Homo sapiens")


def cngb():
    api = "https://db.cngb.org/search/ajax/project/?"
    for t in NG_TERMS:
        start, total, n = 0, None, 0
        while True:
            try:
                d = get(api + urllib.parse.urlencode({"q": t, "start": start}))["data"]
            except Exception as e:  # noqa: BLE001
                print("CNGB failed", t, e, flush=True); break
            total = d["total"]
            for r in d["result"]:
                acc = r.get("identifier", "")
                if acc.startswith("CNP"):
                    ttl = re.sub(r"<[^>]+>", "", (r.get("title") or {}).get("name", ""))
                    add(acc, "CNGBdb", "CNGB_topic", ttl, "", "data type: " + ";".join(r.get("data_type") or []))
            n += len(d["result"]); start += 10
            if start >= total or not d["result"] or (TEST and n >= 30):
                break
            time.sleep(1.5)
        log(f"CNGB:{t}", "CNGBdb project search", t, total, n, "native CNP records; species checked at Screen 1")


# ---------- 5. GEO SuperSeries / SubSeries ----------
def geo_relations(series):
    def one(g):
        f = os.path.join(CACHE, f"rel_{g}.txt")
        if os.path.exists(f) and os.path.getsize(f) > 30:
            return g, open(f).read()
        try:
            t = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=brief", as_json=False, timeout=60)
        except Exception as e:  # noqa: BLE001
            return g, f"ERROR {e}"
        keep = "\n".join(l for l in t.split("\n") if l.startswith(("!Series_relation", "!Series_title")))
        open(f, "w").write(keep or "none")
        return g, keep
    n, errs = 0, 0
    with ThreadPoolExecutor(H.WORKERS) as ex:
        for g, t in ex.map(one, series[:30] if TEST else series):
            errs += t.startswith("ERROR")
            for kind, acc in re.findall(r"!Series_relation = (SuperSeries of|SubSeries of): (GSE\d+)", t):
                n += 1
                add(acc, "GEO", "GEO_SuperSeries_links", note=f"{kind} {g}")
    log("GEO_SuperSeries_links", "GEO (acc.cgi brief text)", f"{len(series)} series read by H0", n, n, f"read errors {errs}")


# ---------- 6. hand-over from the rodent screens ----------
def handover():
    n = 0
    for f in sorted(glob.glob(ROOT + "search/screen*/*.py")):
        for line in open(f, encoding="utf-8"):
            if re.search(r"human (stream|streams|part|SubSeries)|\bHUM\(|Human AD|→ human|-> human", line, re.I):
                for acc in re.findall(r'"((?:GSE\d+|CNP\d{7}|PRJ(?:NA|EB|DB|CA)\d+|E-[A-Z]{4}-\d+))"', line):
                    n += 1
                    add(acc, db_of(acc), "rodent_screen_handover", note=f"{os.path.basename(f)}: {line.strip()[:120]}")
    log("rodent_screen_handover", "repository files search/screen1-3", "entries that name the human stream", n, n)


BRBL = re.compile(r"brain|cortex|cortical|hippocamp|accumbens|striat|amygdal|cerebell|frontal|temporal|postmortem|post-mortem|"
                  r"blood|pbmc|leu[ck]ocyte|monocyte|lymphocyte|neutrophil|plasma|serum|exosom", re.I)
EXPR_T = re.compile(r"expression profiling|non-coding rna profiling", re.I)


def geo_prefilter(accs):
    """GEO esummary of the new GEO accessions (uid = 200000000 + number), in batches of 200. A series goes to H0 if it has human
    samples, an expression data type and a topic word in its title or summary; every other series keeps its reason."""
    out = {}
    accs = sorted(accs)
    for i in range(0, len(accs), 200):
        part = accs[i:i + 200]
        ids = ",".join(str(200000000 + int(a[3:])) for a in part)
        try:
            j = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=" + ids, timeout=120)["result"]
        except Exception as e:  # noqa: BLE001
            for a in part:
                out[a] = ("H0", f"esummary failed ({str(e)[:40]}); sent to H0 unfiltered", "")
            continue
        for a in part:
            r = j.get(str(200000000 + int(a[3:])), {})
            if not r or r.get("error"):
                out[a] = ("", "not found in GEO esummary", ""); continue
            text = f"{r.get('title', '')} {r.get('summary', '')}"
            if "Homo sapiens" not in r.get("taxon", ""):
                why = f"no human samples (taxon: {r.get('taxon', '')[:40]})"; feed = ""
            elif not EXPR_T.search(r.get("gdstype", "")):
                why = f"not expression data ({r.get('gdstype', '')[:50]})"; feed = ""
            elif not TOPIC.search(text):
                # samples with smoking or AD words in brain or blood were already searched in every GEO series by the P0 sample-level
                # streams (GSM_smoking_*, GSM_AD_*), so a series without topic words adds only unlabelled samples
                why = ("human expression, no topic word in title or summary" + ("; brain/blood word present" if BRBL.search(text) else "")
                       + "; covered by the P0 sample-level search"); feed = ""
            else:
                why = "human expression; topic word in title or summary"; feed = "H0"
            out[a] = (feed, why, r.get("title", "")[:200])
        time.sleep(0.4)
        if (i // 200) % 20 == 0:
            print(f"  GEO prefilter {i} / {len(accs)}", flush=True)
    log("GEO_prefilter", "GEO (E-utilities esummary, db=gds)", f"{len(accs)} new GEO accessions", len(accs), sum(1 for v in out.values() if v[0]),
        "sent to H0: Homo sapiens + expression type + topic word in title or summary")
    return out


def bioproject_prefilter(accs):
    """INSDC BioProjects (PRJNA / PRJEB / PRJDB): E-utilities esearch by accession, then esummary. A project goes to hand screening if
    its organism is human and its title or description has a topic word; every other project keeps its reason."""
    out, accs = {}, sorted(accs)
    E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    for i in range(0, len(accs), 100):
        part = accs[i:i + 100]
        try:
            ids = get(E + "esearch.fcgi?" + urllib.parse.urlencode({"db": "bioproject", "retmode": "json", "retmax": 500,
                                                                     "term": " OR ".join(f"{a}[PRJA]" for a in part)}))["esearchresult"]["idlist"]
            j = get(E + "esummary.fcgi?db=bioproject&retmode=json&id=" + ",".join(ids), timeout=120)["result"] if ids else {}
        except Exception as e:  # noqa: BLE001
            for a in part:
                out[a] = ("hand screen", f"esummary failed ({str(e)[:40]})", "")
            continue
        by = {r.get("project_acc", ""): r for k, r in j.items() if k != "uids"}
        for a in part:
            r = by.get(a)
            if not r:
                out[a] = ("hand screen", "not found by esearch", ""); continue
            text = f"{r.get('project_title', '')} {r.get('project_description', '')}"
            if "Homo sapiens" not in r.get("organism_name", ""):
                out[a] = ("", f"not human ({r.get('organism_name', '')[:40]})", r.get("project_title", "")[:200])
            elif not TOPIC.search(text):
                out[a] = ("", "human, no topic word in title or description", r.get("project_title", "")[:200])
            else:
                out[a] = ("hand screen", "human; topic word in title or description", r.get("project_title", "")[:200])
        time.sleep(0.4)
    log("BioProject_prefilter", "BioProject (E-utilities esearch + esummary)", f"{len(accs)} new INSDC BioProjects", len(accs),
        sum(1 for v in out.values() if v[0]), "to hand screening: Homo sapiens + topic word")
    return out


PARTS = {  # S2A_PART -> sources; each part can run in its own Kaggle notebook at the same time; S2A_PART=merge joins them
    "epmc_smoking": [("Europe PMC smoking", lambda h0: europe_pmc(["EPMC_H_smoking"]))],
    "epmc_ad": [("Europe PMC AD", lambda h0: europe_pmc(["EPMC_H_AD"]))],
    "epmc_sud": [("Europe PMC SUD", lambda h0: europe_pmc(["EPMC_H_SUD"]))],
    "other": [("Expression Atlas", lambda h0: expression_atlas()), ("OmicsDI", lambda h0: omicsdi()), ("NGDC", lambda h0: ngdc()),
              ("CNGBdb", lambda h0: cngb()), ("hand-over", lambda h0: handover())],
    "georel": [("GEO relations", lambda h0: geo_relations(sorted(h0)))],
}


def main():
    h0 = {r["GSE"] for r in csv.DictReader(gzip.open(HUM + "H0_series.tsv.gz", "rt"), delimiter="\t")}
    h0e = {r["accession"] for r in csv.DictReader(open(HUM + "H0e_studies.tsv"), delimiter="\t")} if os.path.exists(HUM + "H0e_studies.tsv") else set()
    h0f = {r["bioproject"] for r in csv.DictReader(open(HUM + "H0f_projects.tsv"), delimiter="\t")} if os.path.exists(HUM + "H0f_projects.tsv") else set()
    part, pdir = os.environ.get("S2A_PART", ""), HERE + "parts/S2a/"
    if part == "merge":
        for name in PARTS:
            with open(pdir + f"{name}.json") as h:
                d = json.load(h)
            LOG.extend(d["log"])
            for acc, r in d["rec"].items():
                x = REC.setdefault(acc, {"accession": acc, "database": r["database"], "routes": set(), "title": "", "species": "", "notes": set()})
                x["routes"] |= set(r["routes"]); x["notes"] |= set(r["notes"])
                x["title"] = x["title"] or r["title"]; x["species"] = x["species"] or r["species"]
        print(f"merged {len(PARTS)} parts: {len(REC)} records", flush=True)
    else:
        for name, fn in (PARTS[part] if part else [x for v in PARTS.values() for x in v]):
            try:
                fn(h0)
            except Exception as e:  # noqa: BLE001  one failed source must not stop the others; the failure is logged
                log(f"FAILED:{name}", name, str(e)[:200], "", 0)
        if part:
            os.makedirs(pdir, exist_ok=True)
            with open(pdir + f"{part}.json", "w") as h:
                json.dump({"part": part, "date_run": NOW, "log": LOG, "rec": {a: dict(r, routes=sorted(r["routes"]), notes=sorted(r["notes"])) for a, r in REC.items()}}, h)
            print(f"part written: {pdir}{part}.json ({len(REC)} records)", flush=True)
            return
    rows, extra = [], []
    pre = geo_prefilter([a for a in REC if a.startswith("GSE") and a not in h0])
    pre.update(bioproject_prefilter([a for a in REC if re.match(r"PRJ(NA|EB|DB)", a) and a not in h0f]))
    for acc, r in sorted(REC.items()):
        known = "H0" if acc in h0 else "H0e" if acc in h0e else "H0f" if acc in h0f else ""
        feed = ""
        if not known and (acc.startswith("GSE") or re.match(r"PRJ(NA|EB|DB)", acc)):
            feed, why, ttl = pre.get(acc, ("H0" if acc.startswith("GSE") else "hand screen", "", ""))
            r["notes"].add("prefilter: " + why)
            if ttl and not r["title"]:
                r["title"] = ttl
            if not feed:
                rows.append({"accession": acc, "database": r["database"], "routes": ";".join(sorted(r["routes"])), "already_in": "",
                             "fed_to": "not screened further (prefilter)", "title": r["title"].replace("\t", " ")[:200], "species": r["species"],
                             "notes": " | ".join(sorted(r["notes"]))[:400].replace("\t", " ")})
                continue
        elif not known and re.match(r"E-(MTAB|MEXP|TABM|AFMX|MEXP|SMDB|NASC|ERAD|BAIR|CBIL|HGMP|JJRD|MIMR|NCMF|RUBN|TIGR|UMCU|WMIT)-", acc):
            feed = "H0e"
        if feed == "hand screen":
            feed = ""
        if not known and r["database"] in ("dbGaP", "Synapse", "EGA"):
            r["notes"].add("controlled access")
        if feed:
            extra.append({"accession": acc, "feed": feed, "routes": ";".join(sorted(r["routes"]))})
        rows.append({"accession": acc, "database": r["database"], "routes": ";".join(sorted(r["routes"])), "already_in": known,
                     "fed_to": feed or ("" if known else "controlled-access list" if r["database"] in ("dbGaP", "Synapse", "EGA") else "hand screen"), "title": r["title"].replace("\t", " ")[:200], "species": r["species"],
                     "notes": " | ".join(sorted(r["notes"]))[:400].replace("\t", " ")})

    def write(name, rows_, cols):
        with open(HERE + name, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows_)
    write("S2a_search_log.tsv", LOG, ["route", "database", "date_run", "filters", "count", "retrieved", "query"])
    write("S2a_records.tsv", rows, ["accession", "database", "routes", "already_in", "fed_to", "title", "species", "notes"])
    write("S2_extra_accessions.tsv", extra, ["accession", "feed", "routes"])
    c = {k: sum(1 for r in rows if r["fed_to"] == k) for k in ("H0", "H0e", "hand screen")}
    print(f"records {len(rows)}; already known {sum(1 for r in rows if r['already_in'])}; new for H0 {c['H0']}, for H0e {c['H0e']}, "
          f"for hand screening {c['hand screen']}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
