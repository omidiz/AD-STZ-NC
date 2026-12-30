#!/usr/bin/env python3
"""Stage 2, Screen 3 (S2_criteria.md, section 1): papers and files of the records still INCL / UNC after Screen 2.

For every record this script collects, without opening any expression value:
  1. its papers: the PubMed IDs that GEO or BioStudies link to the record; if there are none, the earliest papers that cite the
     accession in Europe PMC (link source 'mined', to be checked by hand);
  2. per paper (Europe PMC): title, journal, year, publication types (retractions are flagged), grants, affiliations; the open full
     text from the PMC Open Access data on AWS (Europe PMC for author manuscripts and preprints);
  3. sentences of the full text, abstract and record description on: smoking (definition and source of the status), diagnosis
     criteria, exclusions, cohort and donor overlap, and other substance use or psychiatric disease;
  4. tables of the paper that mention smoking or describe the donors (e.g. Table 1);
  5. a tobacco-industry check (D-25) over affiliations, grants, funding, conflict-of-interest and acknowledgement statements and the
     GEO / BioStudies contact institutes;
  6. supplementary files of the paper (PMC Open Access data on AWS, one file at a time with its size known) and phenotype-like
     supplementary files of the GEO series:
     the header rows of every table are searched for smoking columns; for such a column the value counts, and the counts by
     diagnosis or group when the same table has such a column, are kept. These are donor phenotype fields, not expression values.

The hand decisions of Screen 3 are made in the session from the outputs (S2_screen3_hand.tsv).

Modes (S3_MODE): all (default), shard (NSHARDS, SHARD; writes S3_PARTS/part_<k>of<N>.json.gz), merge (reads all the parts),
append (round 5: harvests only the records in scope that have no row in S3_papers.tsv yet, or the S3_ONLY list, and adds their rows to
the existing outputs; rows of the same records are replaced).
Outputs (stage2/): S3_papers.tsv, S3_snippets.tsv.gz, S3_tables.tsv.gz, S3_tobacco.tsv, S3_supp_tables.tsv, S3_statements.tsv,
S3_summary.txt.
Run with python3 -I. Downloaded files are read in memory only (zip members included); nothing is extracted to disk.
"""
import concurrent.futures as cf
import csv
import datetime
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OUT = os.environ.get("S3_OUT", HERE).rstrip("/") + "/"  # output folder (a scratch folder for tests)
sys.path.insert(0, HERE + "..")
import H0_feasibility as H  # noqa: E402  (throttle, WORKERS, get)

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
UA = {"User-Agent": "geo-metadata-screen"}
XLINK = "{http://www.w3.org/1999/xlink}href"
CAP_ZIP = int(os.environ.get("S3_CAP_ZIP_MB", "400")) << 20   # supplementary zip of one paper
CAP_FILE = int(os.environ.get("S3_CAP_FILE_MB", "60")) << 20  # one table file (zip member or GEO file)
MAX_ROWS = 20000
VERBOSE = os.environ.get("S3_VERBOSE", "") == "1"
BUDGET = int(os.environ.get("S3_BUDGET_S", "420"))  # seconds per download
csv.field_size_limit(1 << 30)

# ---- text categories
CAT = {
    "smoking": re.compile(r"smok|cigar|tobacco|nicotin|cotinin|pack.?years?|fagerstr|\bftnd\b|\bhsi\b|vap(e|ing)|e-cig", re.I),
    "diagnosis": re.compile(r"nincds|adrda|nia-?aa|nia.?reagan|mckhann|\bdsm\b|dsm-|cerad|braak|\bthal\b|abc score|mmse|mini.?mental|\bcdr\b|"
                            r"clinical dementia rating|neuropatholog|consensus diagnos|probable (ad|alzheimer)|possible (ad|alzheimer)|"
                            r"diagnos(is|ed) (of|with|as) (ad|alzheimer|dementia|mci)|criteria", re.I),
    "exclusion": re.compile(r"exclu|inclusion criteria|eligib|were removed|outlier", re.I),
    "overlap": re.compile(r"\bGSE\d{3,}|\bE-[A-Z]{4}-\d+|previously (described|published|reported)|same (cohort|subjects|donors|individuals|samples)|"
                          r"subset of|brain bank|biobank|tissue bank|rosmap|\bmsbb\b|mount sinai|\bmayo\b|banner|hbtrc|harvard brain|braincloud|"
                          r"\blibd\b|lieber|nimh|nabec|ukbec|sydney|new south wales|stanley|netherlands brain|copdgene|eclipse|framingham|cedar|"
                          r"\bkora\b|rotterdam|normative aging|\badni\b|addneuromed|\bnas\b|\bsapaldia\b|\bnhs\b|\bukb\b|uk biobank", re.I),
    "substance": re.compile(r"alcohol|ethanol|drink|\baud\b|opioid|heroin|cocaine|cannabis|marijuana|methamphetamine|substance|psychiatr|"
                            r"schizophren|depress|bipolar|suicid", re.I),
}
CAP_CAT = {"smoking": 60, "diagnosis": 30, "exclusion": 20, "overlap": 30, "substance": 20}
SEC_CLASS = [("methods", r"method|material|subject|participant|patient|sample|cohort|donor|tissue|population|design|procedure|experimental|"
                         r"clinical|recruit|brain bank|specimen"),
             ("results", r"result|finding"), ("discussion", r"discussion|conclusion|limitation"), ("introduction", r"introduction|background")]
SEC_RANK = {"methods": 0, "abstract": 1, "record": 2, "results": 3, "other": 4, "discussion": 5, "introduction": 6, "supplement": 7}
SENT = re.compile(r"(?<=[.!?;])\s+(?=[A-Z(\[0-9])")

# ---- tobacco-industry links (D-25). Bare 'PMI' (post-mortem interval) and 'BAT' are not used.
TOBACCO = re.compile(r"philip\s*morris|\bpmi\s*(r\s*&\s*d|research|science)|\baltria\b|british american tobacco|nicoventures|\bbat\s*\(?investments|"
                     r"japan tobacco|\bjti\b|jt international|imperial (tobacco|brands)|reynolds american|r\.?\s?j\.?\s?reynolds|\brjr\b|lorillard|"
                     r"swedish match|scandinavian tobacco|foundation for a smoke.?free world|global action to end smoking|"
                     r"council for tobacco research|tobacco research council|center for indoor air research|\bjuul\b|itg brands|kt\s?&\s?g|"
                     r"korea tobacco|china national tobacco|china tobacco|chinese tobacco|tobacco (company|companies|industry|monopoly)|fontem|"
                     r"liggett|brown\s*&\s*williamson|gallaher|rothmans|reemtsma|vector group", re.I)

# ---- supplementary tables
SMK_COL = re.compile(r"smok|tobacco|cigar|pack.?y|nicotin|cotinin|ftnd|fagerstr", re.I)
DEMO_COL = re.compile(r"^(age|sex|gender)\b|\bage\b|gender|\bsex\b|subject|donor|patient|participant|individual|^sample|case|\bid\b|"
                      r"diagnos|^group|status|\bpmi\b|\brin\b|race|ethnic|bmi", re.I)
DIAG_COL = re.compile(r"diagnos|^group|group$|status|disease|condition|phenotype|braak|^cdr|case|cohort|\bdx\b|^dx|class", re.I)
PHENO_NAME = re.compile(r"pheno|clinic|meta|demog|covar|sample.?info|sampleinfo|subject|donor|annot|character|trait|cohort|descript|"
                        r"patient|individual|info|table.?s?\d|supp", re.I)
NOT_PHENO_NAME = re.compile(r"count|matrix|expr|fpkm|tpm|rpkm|normali[sz]|_raw|raw_|signal|intensit|beta|cpm|quant|deg|differential|"
                            r"_rma|probe|idat|\.cel|\.bam|\.bw|\.bed|barcode|feature|peaks|fragment", re.I)
TABLE_EXT = re.compile(r"\.(xlsx|xlsm|xls|csv|tsv|txt|tab|docx|pdf)(\.gz)?$", re.I)


def norm(s):
    return " ".join(str(s or "").split())


def fetch_bytes(url, cap, tries=4, stop=(400, 403, 404, 410)):
    """Bytes of a URL, at most cap; (None, reason) when too large or not available."""
    t = time.time()
    b, st = _fetch(url, cap, tries, stop)
    if VERBOSE or time.time() - t > 30:
        print(f"    {time.time() - t:5.0f} s  {st[:40]:40} {url[-90:]}", flush=True)
    return b, st


def _fetch(url, cap, tries, stop):
    err = None
    for i in range(tries):
        H.THROTTLE.wait(url)
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=min(BUDGET, 300)) as r:
                n = r.headers.get("Content-Length")
                if n and n.isdigit() and int(n) > cap:
                    return None, f"too large ({int(n) >> 20} MB)"
                parts, size, t0 = [], 0, time.time()
                while True:  # chunked, with a time budget: one slow file must not hold the shard
                    c = r.read(1 << 20)
                    if not c:
                        break
                    parts.append(c); size += len(c)
                    if size > cap:
                        return None, f"too large (> {cap >> 20} MB)"
                    if time.time() - t0 > BUDGET:
                        return None, f"too slow (> {BUDGET} s, {size >> 20} MB read)"
                return b"".join(parts), "ok"
        except urllib.error.HTTPError as e:
            if e.code in stop:
                return None, f"HTTP {e.code}"
            err = e
        except Exception as e:  # noqa: BLE001
            err = e
        time.sleep(4 * (i + 1))
    return None, f"error: {str(err)[:120]}"


def get_json(url, params=None):
    return json.loads(H.get(url, params, tries=5, timeout=300))


# ---- links from the records to their papers
def geo_header(gse):
    txt = H.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi", {"acc": gse, "targ": "self", "form": "text", "view": "brief"})
    d = {}
    for line in txt.split("\n"):
        if line.startswith("!Series_") and " = " in line:
            k, v = line[8:].split(" = ", 1)
            d.setdefault(k.strip(), []).append(v.strip())
    return {"title": " ".join(d.get("title", [])), "text": " ".join(d.get("summary", []) + d.get("overall_design", [])),
            "pmids": [x for x in d.get("pubmed_id", []) if x.isdigit()],
            "institutes": sorted(set(d.get("contact_institute", []) + d.get("contact_department", []))),
            "contributors": d.get("contributor", []), "supp": d.get("supplementary_file", []), "relations": d.get("relation", [])}


def bioproject(acc):
    """NCBI BioProject: title, description, submitter and linked PubMed IDs (added 2026-12-30 for records found outside GEO)."""
    eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    ids = get_json(eu + "esearch.fcgi", {"db": "bioproject", "term": acc, "retmode": "json"})["esearchresult"]["idlist"]
    if not ids:
        raise ValueError("BioProject not found at NCBI")
    x = get_json(eu + "esummary.fcgi", {"db": "bioproject", "id": ids[0], "retmode": "json"})["result"][ids[0]]
    ln = get_json(eu + "elink.fcgi", {"dbfrom": "bioproject", "db": "pubmed", "id": ids[0], "retmode": "json"})
    pmids = [str(i) for s in ln.get("linksets", []) for d in s.get("linksetdbs", []) for i in d.get("links", [])]
    org = norm(x.get("submitter_organization") or x.get("organization") or "")
    return {"title": norm(x.get("project_title")), "text": norm(x.get("project_description")), "pmids": pmids[:4], "dois": [],
            "institutes": [org] if org else [], "contributors": [], "supp": [], "relations": []}


def biostudies(acc):
    j = get_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}")
    pubs, orgs, text = [], [], []

    def attrs(sec):
        return {norm(a.get("name")).lower(): norm(a.get("value")) for a in (sec.get("attributes") or []) if isinstance(a, dict)}

    def walk(sec):
        if isinstance(sec, list):
            for x in sec:
                walk(x)
            return
        if not isinstance(sec, dict):
            return
        a, t = attrs(sec), norm(sec.get("type")).lower()
        if t.startswith("publication"):
            pubs.append({"pmid": re.sub(r"\D", "", a.get("pubmed id", a.get("pmid", ""))), "doi": a.get("doi", ""), "title": a.get("title", "")})
        if t.startswith("organi"):
            orgs.append(a.get("name", ""))
        for k in ("description", "study description", "experimental design"):
            if a.get(k):
                text.append(a[k])
        for k in ("subsections", "sections"):
            walk(sec.get(k) or [])
    root = j.get("section") or {}
    walk(root)
    title = next((norm(a.get("value")) for a in (j.get("attributes") or []) if norm(a.get("name")).lower() == "title"), "")
    return {"title": title or attrs(root).get("title", ""), "text": " ".join(text), "pmids": sorted({p["pmid"] for p in pubs if p["pmid"]}),
            "dois": sorted({p["doi"] for p in pubs if p["doi"] and not p["pmid"]}), "institutes": sorted(set(filter(None, orgs))),
            "contributors": [], "supp": [], "relations": []}


def epmc_search(query, result="core", size=25, sort=None):
    p = {"query": query, "format": "json", "resultType": result, "pageSize": size}
    if sort:
        p["sort"] = sort
    return get_json(EPMC + "search", p).get("resultList", {}).get("result", [])


def mined(acc):
    """Earliest papers that cite the accession (Europe PMC full text and text-mined accessions)."""
    rs = epmc_search(f'"{acc}" OR ACCESSION_ID:"{acc}"', result="lite", size=25, sort="P_PDATE_D asc")
    return [r for r in rs if r.get("source") in ("MED", "PMC", "PPR")]


# ---- one paper
def parse_core(r):
    authors = (r.get("authorList") or {}).get("author", [])
    affs = set()
    for a in authors:
        for x in ((a.get("authorAffiliationDetailsList") or {}).get("authorAffiliation") or []):
            affs.add(norm(x.get("affiliation")))
        if a.get("affiliation"):
            affs.add(norm(a["affiliation"]))
    if r.get("affiliation"):
        affs.add(norm(r["affiliation"]))
    grants = [norm(f"{g.get('agency', '')} {g.get('grantId', '')}") for g in ((r.get("grantsList") or {}).get("grant") or [])]
    types = (r.get("pubTypeList") or {}).get("pubType", [])
    return {"id": r.get("id", ""), "source": r.get("source", ""), "pmid": r.get("pmid", ""), "pmcid": r.get("pmcid", ""),
            "doi": r.get("doi", ""), "title": norm(r.get("title")), "journal": norm(((r.get("journalInfo") or {}).get("journal") or {}).get("title")),
            "year": r.get("pubYear", ""), "authors": norm(r.get("authorString"))[:300], "types": types,
            "retracted": any(re.search(r"retract", t, re.I) for t in types) or bool(re.search(r"^retracted", norm(r.get("title")), re.I)),
            "open_access": r.get("isOpenAccess", ""), "in_epmc": r.get("inEPMC", ""), "has_suppl": r.get("hasSuppl", ""), "abstract": norm(r.get("abstractText")),
            "affiliations": sorted(filter(None, affs)), "grants": grants}


PMC_S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"


def pmc_s3(pmcid):
    """Files of the latest version of an article in the PMC Open Access data on AWS: ({name: (url, size)}, article json) or ({}, {})."""
    x = H.get(PMC_S3, {"list-type": "2", "prefix": pmcid + "."}, tries=3, timeout=120)
    keys = re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", x)
    if not keys:
        return {}, {}
    vers = sorted({k.split("/")[0] for k, _ in keys}, key=lambda v: int(v.rsplit(".", 1)[-1]) if v.rsplit(".", 1)[-1].isdigit() else 0)
    v = vers[-1]
    files = {k.split("/", 1)[1]: (PMC_S3 + k, int(n)) for k, n in keys if k.startswith(v + "/")}
    meta = {}
    if v + ".json" in files:
        try:
            meta = json.loads(H.get(files[v + ".json"][0], tries=3, timeout=120))
        except Exception:  # noqa: BLE001
            meta = {}
    return {k: u for k, u in files.items()}, meta | {"version_dir": v}


def text_of(e):
    return norm("".join(e.itertext())) if e is not None else ""


def table_text(tw):
    rows = []
    for tr in tw.iter("tr"):
        cells = [text_of(c) for c in tr if c.tag in ("td", "th")]
        if any(cells):
            rows.append(" | ".join(cells))
    return " || ".join(rows)


def parse_jats(xml):
    """Paragraphs with their section class, back-matter statements, tables and supplementary-file entries of a JATS article."""
    root = ET.fromstring(xml)
    parent = {c: p for p in root.iter() for c in p}

    def sec_class(e):
        titles = []
        while e is not None:
            if e.tag in ("sec", "app", "ack", "boxed-text"):
                titles.append(text_of(e.find("title")))
            if e.tag in ("table-wrap", "fig", "supplementary-material", "ref-list"):
                return None, ""
            e = parent.get(e)
        ts = list(reversed([x for x in titles if x]))  # outermost first: 'Introduction / Smoking and samples' is introduction
        t = " / ".join(ts)
        for probe in ts[:1] + [t]:
            for c, rx in SEC_CLASS:
                if re.search(rx, probe, re.I):
                    return c, t
        return "other", t

    paras = []
    body = root.find(".//body")
    for p in (body.iter("p") if body is not None else []):
        c, t = sec_class(p)
        if c:
            paras.append((c, t, text_of(p)))
    stm = {"funding": [], "coi": [], "ack": [], "affiliations": [text_of(a) for a in root.iter("aff")]}
    for fg in root.iter("funding-group"):
        stm["funding"].append(text_of(fg))
    for a in root.iter("ack"):
        stm["ack"].append(text_of(a))
    for e in list(root.iter("fn")) + list(root.iter("sec")):
        title = text_of(e.find("title")) + " " + (e.get("fn-type") or "") + " " + (e.get("sec-type") or "")
        if re.search(r"conflict|competing|coi|disclosure|declaration of interest|duality", title, re.I):
            stm["coi"].append(text_of(e))
        elif re.search(r"funding|financial support|grant|financ", title, re.I) and e.tag == "sec":
            stm["funding"].append(text_of(e))
    tables = []
    for tw in root.iter("table-wrap"):
        cap = norm(text_of(tw.find("label")) + " " + text_of(tw.find("caption")))
        tt = table_text(tw)
        if CAT["smoking"].search(tt + " " + cap) or re.search(r"demograph|characteristic|clinical|subject|donor|participant|cohort|patient", cap, re.I):
            tables.append({"caption": cap[:500], "text": tt[:6000], "smoking": bool(CAT["smoking"].search(tt))})
    supp = []
    for s in root.iter("supplementary-material"):
        href = s.get(XLINK) or next((m.get(XLINK) for m in s.iter() if m.get(XLINK)), "")
        supp.append({"href": href or "", "caption": text_of(s)[:400]})
    return paras, stm, tables, supp


def snippets(paras, source):
    out, n = [], {k: 0 for k in CAT}
    for c, t, txt in sorted(paras, key=lambda x: SEC_RANK.get(x[0], 9)):
        for s in SENT.split(txt):
            s = s.strip()
            for k, rx in CAT.items():
                if n[k] < CAP_CAT[k] and len(s) > 15 and rx.search(s):
                    out.append({"source": source, "section": c, "section_title": t[:120], "category": k, "text": s[:600]})
                    n[k] += 1
    return out


def tobacco_hits(where, texts):
    out = []
    for t in texts:
        for m in TOBACCO.finditer(t or ""):
            a = max(0, m.start() - 150)
            out.append({"where": where, "match": m.group(0), "text": norm(t[a:m.end() + 150])})
    return out


# ---- tables in supplementary files
def scan_rows(rows, fname, sheet=""):
    """Header search for smoking columns in a list of rows (lists of strings)."""
    found = []
    rows = [[norm(c) for c in r] for r in rows[:MAX_ROWS]]
    for hi, hdr in enumerate(rows[:15]):
        cols = [j for j, c in enumerate(hdr) if c and len(c) < 120 and SMK_COL.search(c)]
        if not cols or sum(1 for c in hdr if c) < 2:
            continue
        if not any(DEMO_COL.search(c) for j, c in enumerate(hdr) if c and len(c) < 60 and j not in cols):
            continue  # a results table (genes, pathways), not a donor table
        dcols = [j for j, c in enumerate(hdr) if c and len(c) < 80 and DIAG_COL.search(c) and j not in cols]
        body = [r for r in rows[hi + 1:] if any(r)]
        for j in cols:
            vals = [r[j] for r in body if j < len(r) and r[j] != ""]
            vc = {}
            for v in vals:
                vc[v[:40]] = vc.get(v[:40], 0) + 1
            by = {}
            for d in dcols[:3]:
                x = {}
                for r in body:
                    if j < len(r) and d < len(r) and r[j] != "":
                        key = f"{r[d][:30]} x {r[j][:30]}"
                        x[key] = x.get(key, 0) + 1
                if x:
                    by[hdr[d][:40]] = sorted(x.items(), key=lambda kv: -kv[1])[:24]
            found.append({"file": fname, "sheet": sheet, "header_row": hi + 1, "column": hdr[j][:80], "n_rows": len(body), "n_values": len(vals),
                          "values": sorted(vc.items(), key=lambda kv: -kv[1])[:15], "by_group": by,
                          "other_columns": [c[:40] for c in hdr if c][:40]})
        break
    if not found and len(rows) < 400:  # a summary table (Table 1 style): smoking as a row label
        for r in rows:
            if r and any(SMK_COL.search(c) for c in r[:2] if c):
                found.append({"file": fname, "sheet": sheet, "header_row": 0, "column": "(row) " + " | ".join(r[:10])[:300], "n_rows": len(rows),
                              "n_values": 0, "values": [], "by_group": {}, "other_columns": [c[:40] for c in rows[0] if c][:20]})
    return found


def docx_tables(buf):
    z = zipfile.ZipFile(io.BytesIO(buf))
    x = ET.fromstring(z.read("word/document.xml"))
    w = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    tabs = [[["".join(t.text or "" for t in tc.iter(w + "t")) for tc in tr.iter(w + "tc")] for tr in tb.iter(w + "tr")] for tb in x.iter(w + "tbl")]
    paras = ["".join(t.text or "" for t in p.iter(w + "t")) for p in x.iter(w + "p")]
    return tabs, paras


def scan_file(name, buf):
    """(table findings, smoking sentences) of one file held in memory."""
    found, sents, low = [], [], name.lower()
    if low.endswith(".gz"):
        try:
            buf = gzip.decompress(buf)[:CAP_FILE * 3]
        except Exception:  # noqa: BLE001
            return [], [], "gzip error"
        low = low[:-3]
    try:
        if low.endswith((".xlsx", ".xlsm")):
            import openpyxl
            wb = openpyxl.load_workbook(io.BytesIO(buf), read_only=True, data_only=True)
            for ws in wb.worksheets:
                rows = []
                for r in ws.iter_rows(values_only=True):
                    rows.append(["" if c is None else str(c) for c in r][:400])
                    if len(rows) >= MAX_ROWS:
                        break
                found += scan_rows(rows, name, ws.title)
        elif low.endswith(".xls"):
            try:
                import xlrd
            except ImportError:
                return [], [], "xls (xlrd not installed)"
            wb = xlrd.open_workbook(file_contents=buf)
            for sh in wb.sheets():
                rows = [[str(c) for c in sh.row_values(i)][:400] for i in range(min(sh.nrows, MAX_ROWS))]
                found += scan_rows(rows, name, sh.name)
        elif low.endswith((".csv", ".tsv", ".txt", ".tab")):
            t = buf.decode("utf-8", "replace")
            first = t[:5000].split("\n")[0]
            delim = "\t" if "\t" in first or low.endswith((".tsv", ".tab")) else ","
            rows = []
            for r in csv.reader(io.StringIO(t), delimiter=delim):
                rows.append(r[:400])
                if len(rows) >= MAX_ROWS:
                    break
            found += scan_rows(rows, name)
        elif low.endswith(".docx"):
            tabs, paras = docx_tables(buf)
            for k, tb in enumerate(tabs):
                found += scan_rows(tb, name, f"table {k + 1}")
            sents = [s[:600] for p in paras for s in SENT.split(p) if CAT["smoking"].search(s)][:30]
        elif low.endswith(".pdf"):
            if not shutil.which("pdftotext"):
                return [], [], "pdf (pdftotext not installed)"
            with tempfile.TemporaryDirectory() as d:
                open(d + "/f.pdf", "wb").write(buf)
                r = subprocess.run(["pdftotext", "-layout", d + "/f.pdf", d + "/f.txt"], timeout=120, capture_output=True)
                t = open(d + "/f.txt", errors="replace").read() if r.returncode == 0 else ""
            sents = [norm(x)[:600] for x in t.split("\n") if CAT["smoking"].search(x)][:40]
        else:
            return [], [], "not a table"
    except Exception as e:  # noqa: BLE001
        return found, sents, f"read error: {type(e).__name__}"
    return found, sents, "ok"


def scan_zip(buf, label):
    found, sents, files = [], [], []
    try:
        z = zipfile.ZipFile(io.BytesIO(buf))
    except Exception:  # noqa: BLE001
        return found, sents, [{"file": label, "status": "not a zip"}]
    for info in z.infolist()[:300]:
        nm = info.filename
        if info.is_dir():
            continue
        if not TABLE_EXT.search(nm) and not nm.lower().endswith(".zip"):
            files.append({"file": nm, "status": "skipped (type)"}); continue
        if info.file_size > CAP_FILE * 3 or (info.compress_size and info.file_size / max(info.compress_size, 1) > 200):
            files.append({"file": nm, "status": f"skipped (size {info.file_size >> 20} MB)"}); continue
        b = z.read(info)
        if nm.lower().endswith(".zip"):  # one level of nesting
            f2, s2, l2 = scan_zip(b, nm)
            found += f2; sents += s2; files += l2; continue
        f, s, st = scan_file(nm, b)
        found += f; sents += [{"file": nm, "text": x} for x in s]; files.append({"file": nm, "status": st})
    return found, sents, files


def geo_supp_candidates(urls):
    out = []
    for u in urls:
        nm = u.rsplit("/", 1)[-1]
        if TABLE_EXT.search(nm) and not re.search(r"_RAW\.tar$", nm) and PHENO_NAME.search(nm) and \
                (not NOT_PHENO_NAME.search(nm) or re.search(r"pheno|clinic|meta|demog|covar|trait", nm, re.I)):
            out.append(re.sub(r"^ftp://ftp\.ncbi\.nlm\.nih\.gov/", "https://ftp.ncbi.nlm.nih.gov/", u))
    return out[:8]


# ---- one record
def paper(pid_query, rec, link, rank):
    rs = epmc_search(pid_query, size=2)
    if not rs:
        return None
    pp = parse_core(rs[0])
    pp.update({"record": rec, "link": link, "rank": rank})
    paras = [("abstract", "Abstract", pp["abstract"])] if pp["abstract"] else []
    pp["full_text"], pp["tables"], pp["supp_entries"], stm = "not open", [], [], {"funding": [], "coi": [], "ack": [], "affiliations": []}
    ftid = pp["pmcid"] or (pp["id"] if pp["source"] == "PPR" else "")
    files, meta = {}, {}
    if pp["pmcid"]:  # 1. PMC Open Access data on AWS: full text and every supplementary file, with sizes
        try:
            files, meta = pmc_s3(pp["pmcid"])
        except Exception:  # noqa: BLE001
            files, meta = {}, {}
        if meta.get("is_retracted"):
            pp["retracted"] = True
    b, st = None, "not open"
    vd = meta.get("version_dir", "")
    if vd + ".xml" in files:
        b, st = fetch_bytes(files[vd + ".xml"][0], 80 << 20, tries=3)
    elif ftid and "Y" in (pp["open_access"], pp["in_epmc"]):  # 2. Europe PMC (author manuscripts, preprints); others answer HTTP 500
        b, st = fetch_bytes(EPMC + f"{ftid}/fullTextXML", 80 << 20, tries=2, stop=(400, 403, 404, 410, 500))
    if ftid:
        if b:
            try:
                p2, stm, tabs, supp = parse_jats(b.decode("utf-8", "replace"))
                paras += p2; pp["tables"] = tabs; pp["supp_entries"] = supp; pp["full_text"] = "yes"
            except ET.ParseError:
                pp["full_text"] = "xml error"
        else:
            pp["full_text"] = st if st == "not open" else f"not open ({st})"
    pp["snippets"] = snippets(paras, "paper")
    acc = re.compile(re.escape(rec) + r"(?!\d)")
    hits = [x for _, _, t in paras for x in SENT.split(t) if acc.search(x)]
    if not hits and b:  # data availability statements are often outside the body
        hits = [x for x in SENT.split(norm(re.sub(r"<[^>]+>", " ", b.decode("utf-8", "replace")))) if acc.search(x)]
    pp["acc_mentions"] = len(hits)
    pp["deposited"] = any(re.search(r"deposit|submitted|have been (made )?available|are available|accession (number|code)|data availab", x, re.I)
                          for x in hits)
    pp["acc_sentences"] = [x[:400] for x in hits[:4]]
    pp["statements"] = {k: [x[:3000] for x in v][:10] for k, v in stm.items()}
    pp["tobacco"] = tobacco_hits("affiliation", pp["affiliations"] + stm["affiliations"]) + tobacco_hits("grant", pp["grants"]) + \
        tobacco_hits("funding", stm["funding"]) + tobacco_hits("coi", stm["coi"]) + tobacco_hits("ack", stm["ack"]) + \
        tobacco_hits("body", [x[2] for x in paras])[:10]
    pp["supp_tables"], pp["supp_sentences"], pp["supp_files"] = [], [], []
    for nm, (u, size) in sorted(files.items()):  # supplementary files (not the article's own xml / txt / pdf / json, not images)
        if nm.startswith(vd + ".") or not (TABLE_EXT.search(nm) or nm.lower().endswith(".zip")):
            continue
        if size > (CAP_ZIP if nm.lower().endswith(".zip") else CAP_FILE):
            pp["supp_files"].append({"file": nm, "status": f"skipped (size {size >> 20} MB)"}); continue
        b, st = fetch_bytes(u, CAP_ZIP, tries=3)
        if not b:
            pp["supp_files"].append({"file": nm, "status": st}); continue
        if nm.lower().endswith(".zip"):
            f, sn, fl = scan_zip(b, nm)
            pp["supp_tables"] += f; pp["supp_sentences"] += sn; pp["supp_files"] += fl
        else:
            f, sn, st = scan_file(nm, b)
            pp["supp_tables"] += f; pp["supp_sentences"] += [{"file": nm, "text": x} for x in sn]; pp["supp_files"].append({"file": nm, "status": st})
    pp.pop("abstract", None)
    return pp


def one(rec):
    out = {"record": rec, "status": "ok", "papers": [], "record_snippets": [], "geo_supp": [], "tobacco": []}
    try:
        meta = geo_header(rec) if rec.startswith("GSE") else bioproject(rec) if rec.startswith("PRJ") else biostudies(rec)
    except Exception as e:  # noqa: BLE001
        meta = {"title": "", "text": "", "pmids": [], "dois": [], "institutes": [], "contributors": [], "supp": [], "relations": []}
        out["status"] = f"record error: {str(e)[:100]}"
    out["title"] = meta["title"]; out["institutes"] = meta["institutes"]; out["relations"] = meta["relations"][:10]
    out["record_snippets"] = snippets([("record", "record description", meta["text"])], "record")
    out["tobacco"] = tobacco_hits("record contact", meta["institutes"] + meta["contributors"])
    queries = [(f"EXT_ID:{p} AND SRC:MED", "linked", i) for i, p in enumerate(meta["pmids"][:4])] + \
              [(f'DOI:"{d}"', "linked", i) for i, d in enumerate(meta.get("dois", [])[:2])]
    if not queries:
        try:
            ms = mined(rec)
        except Exception:  # noqa: BLE001
            ms = []
        out["mined_candidates"] = [{"id": m.get("id"), "source": m.get("source"), "pmcid": m.get("pmcid", ""), "year": m.get("pubYear"),
                                    "title": norm(m.get("title"))[:200], "authors": norm(m.get("authorString"))[:120]} for m in ms[:10]]
        # papers that share an author with the GEO contributors ('First,M,Last') come first, then by date
        last = {norm(c.split(",")[-1]).lower() for c in meta["contributors"] if len(norm(c.split(",")[-1])) > 2}
        shared = lambda m: any(re.search(r"\b" + re.escape(x) + r"\b", norm(m.get("authorString")).lower()) for x in last)  # noqa: E731
        for c, m in zip(out["mined_candidates"], ms):
            c["shares_contributor"] = "yes" if shared(m) else ""
        ms = sorted(ms[:25], key=lambda m: not shared(m))
        queries = [(f"EXT_ID:{m['id']} AND SRC:{m['source']}", "mined", i) for i, m in enumerate(ms[:2])]
    for q, link, i in queries:
        try:
            p = paper(q, rec, link, i)
            if p:
                out["papers"].append(p)
        except Exception as e:  # noqa: BLE001
            out["papers"].append({"record": rec, "link": link, "rank": i, "status": f"error: {str(e)[:100]}", "query": q})
    for u in geo_supp_candidates(meta["supp"]):
        b, st = fetch_bytes(u, CAP_FILE)
        nm = u.rsplit("/", 1)[-1]
        f, s, st2 = scan_file(nm, b) if b else ([], [], st)
        out["geo_supp"].append({"file": nm, "status": st2, "tables": f, "sentences": s})
    return out


# ---- driver
def records():
    ids, prio = set(), set()
    for r in csv.DictReader(open(HERE + "S2b_cohorts.tsv"), delimiter="\t"):
        ids.add(r["id"])
    for r in csv.DictReader(open(HERE + "S2_screen2_hand.tsv"), delimiter="\t"):
        if r["decision"] in ("INCL", "UNC", "PEND"):
            ids.add(r["id"]); prio.add(r["id"])
    return sorted(ids), prio


def run(recs):
    res = {}
    with cf.ThreadPoolExecutor(max(2, H.WORKERS // 2)) as ex:
        futs = [ex.submit(one, x) for x in recs]
        for k, f in enumerate(cf.as_completed(futs)):
            r = f.result(); res[r["record"]] = r
            print(f"  {k + 1}/{len(recs)} {r['record']}: {len(r['papers'])} papers, status {r['status']}", flush=True)
    return res


def write(res, prio):
    P = open(OUT + "S3_papers.tsv", "w", newline=""); wp = csv.writer(P, delimiter="\t", lineterminator="\n")
    wp.writerow(["record", "hand_decision", "link", "rank", "pmid_or_id", "pmcid", "doi", "year", "journal", "title", "retracted", "open_access",
                 "full_text", "acc_mentions", "deposited", "n_snippets_smoking", "n_snippets_diagnosis", "n_tables", "n_tables_smoking", "n_supp_files",
                 "n_supp_smoking_columns", "tobacco_hits", "grants", "record_institutes", "status"])
    SN = gzip.open(OUT + "S3_snippets.tsv.gz", "wt", newline=""); ws = csv.writer(SN, delimiter="\t", lineterminator="\n")
    ws.writerow(["record", "pmid", "source", "section", "section_title", "category", "text"])
    TB = gzip.open(OUT + "S3_tables.tsv.gz", "wt", newline=""); wt = csv.writer(TB, delimiter="\t", lineterminator="\n")
    wt.writerow(["record", "pmid", "smoking", "caption", "text"])
    TO = open(OUT + "S3_tobacco.tsv", "w", newline=""); wo = csv.writer(TO, delimiter="\t", lineterminator="\n")
    wo.writerow(["record", "pmid", "where", "match", "text"])
    SU = open(OUT + "S3_supp_tables.tsv", "w", newline=""); wu = csv.writer(SU, delimiter="\t", lineterminator="\n")
    wu.writerow(["record", "pmid_or_geo", "file", "sheet", "header_row", "column", "n_rows", "n_values", "values", "by_group", "other_columns"])
    MC = open(OUT + "S3_mined_candidates.tsv", "w", newline=""); wm = csv.writer(MC, delimiter="\t", lineterminator="\n")
    wm.writerow(["record", "rank", "id", "source", "pmcid", "year", "shares_geo_contributor", "authors", "title"])
    for rec in sorted(res):
        for i, m in enumerate(res[rec].get("mined_candidates", [])):
            wm.writerow([rec, i, m["id"], m["source"], m["pmcid"], m["year"], m.get("shares_contributor", ""), m["authors"], m["title"]])
    MC.close()
    ST = open(OUT + "S3_statements.tsv", "w", newline=""); wst = csv.writer(ST, delimiter="\t", lineterminator="\n")
    wst.writerow(["record", "pmid", "kind", "text"])
    n = {"records": 0, "with_paper": 0, "mined_only": 0, "full_text": 0, "retracted": 0, "tobacco_records": set(), "supp_smoking_records": set()}
    for rec in sorted(res):
        r = res[rec]; n["records"] += 1
        hd = "INCL/UNC" if rec in prio else ""
        for s in r["record_snippets"]:
            ws.writerow([rec, "", s["source"], s["section"], s["section_title"], s["category"], s["text"]])
        for t in r["tobacco"]:
            wo.writerow([rec, "", t["where"], t["match"], t["text"]]); n["tobacco_records"].add(rec)
        for g in r["geo_supp"]:
            for f in g["tables"]:
                wu.writerow([rec, "GEO", f["file"], f["sheet"], f["header_row"], f["column"], f["n_rows"], f["n_values"], json.dumps(f["values"]),
                             json.dumps(f["by_group"]), "; ".join(f["other_columns"])]); n["supp_smoking_records"].add(rec)
            for s in g["sentences"]:
                ws.writerow([rec, "", "geo supplementary", g["file"], "", "smoking", s])
        ok = [p for p in r["papers"] if "title" in p]
        if ok:
            n["with_paper"] += 1
            n["mined_only"] += all(p["link"] == "mined" for p in ok)
        if not r["papers"]:
            wp.writerow([rec, hd, "none", "", "", "", "", "", "", r.get("title", "")[:200], "", "", "", 0, "", 0, 0, 0, 0, 0, 0, len(r["tobacco"]), "",
                         "; ".join(r["institutes"])[:300], r["status"]])
        for p in r["papers"]:
            if "title" not in p:
                wp.writerow([rec, hd, p["link"], p["rank"], "", "", "", "", "", "", "", "", "", 0, "", 0, 0, 0, 0, 0, 0, 0, "", "", p.get("status", "")])
                continue
            pid = p["pmid"] or p["id"]
            n["full_text"] += p["full_text"] == "yes"; n["retracted"] += bool(p["retracted"])
            for s in p["snippets"]:
                ws.writerow([rec, pid, s["source"], s["section"], s["section_title"], s["category"], s["text"]])
            for t in p["tables"]:
                wt.writerow([rec, pid, "yes" if t["smoking"] else "", t["caption"], t["text"]])
            for t in p["tobacco"]:
                wo.writerow([rec, pid, t["where"], t["match"], t["text"]]); n["tobacco_records"].add(rec)
            for x in p["acc_sentences"]:
                ws.writerow([rec, pid, "paper", "accession", "", "accession", x])
            for k, v in p["statements"].items():
                if k != "affiliations":
                    for x in v:
                        wst.writerow([rec, pid, k, x])
            for f in p["supp_tables"]:
                wu.writerow([rec, pid, f["file"], f["sheet"], f["header_row"], f["column"], f["n_rows"], f["n_values"], json.dumps(f["values"]),
                             json.dumps(f["by_group"]), "; ".join(f["other_columns"])]); n["supp_smoking_records"].add(rec)
            for s in p["supp_sentences"]:
                ws.writerow([rec, pid, "supplement", "supplement", s["file"], "smoking", s["text"]])
            cnt = lambda c: sum(1 for s in p["snippets"] if s["category"] == c)  # noqa: E731
            wp.writerow([rec, hd, p["link"], p["rank"], pid, p["pmcid"], p["doi"], p["year"], p["journal"][:80], p["title"][:250],
                         "yes" if p["retracted"] else "", p["open_access"], p["full_text"], p["acc_mentions"],
                         "yes" if p["deposited"] else "", cnt("smoking"), cnt("diagnosis"), len(p["tables"]),
                         sum(1 for t in p["tables"] if t["smoking"]), len(p["supp_files"]), len(p["supp_tables"]), len(p["tobacco"]),
                         "; ".join(p["grants"])[:400], "; ".join(r["institutes"])[:300], r["status"]])
    for f in (P, SN, TB, TO, SU, ST):
        f.close()
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    s = (f"S3 paper audit, {now}\nrecords: {n['records']} ({len(prio)} INCL/UNC in the Screen 2 hand review)\n"
         f"records with a paper: {n['with_paper']} (found only by accession mining: {n['mined_only']})\n"
         f"papers with open full text read: {n['full_text']}\nretracted papers: {n['retracted']}\n"
         f"records with a tobacco-industry match (to check by hand): {len(n['tobacco_records'])}\n"
         f"records with a smoking column in a supplementary table: {len(n['supp_smoking_records'])}\n"
         f"record errors: {sum(1 for r in res.values() if r['status'] != 'ok')}\n"
         f"paper errors (retry these records): {sum(1 for r in res.values() for p in r['papers'] if 'title' not in p)}\n")
    open(OUT + "S3_summary.txt", "w").write(s)
    print(s)


S3_FILES = ["S3_papers.tsv", "S3_snippets.tsv.gz", "S3_tables.tsv.gz", "S3_tobacco.tsv", "S3_supp_tables.tsv", "S3_statements.tsv",
            "S3_mined_candidates.tsv"]


def append(recs, prio):
    """Harvest the new records into a scratch folder with write(), then add their rows (column 'record') to the outputs in OUT."""
    global OUT
    final = OUT
    with open(final + "S3_papers.tsv", newline="") as h:
        have = {r["record"] for r in csv.DictReader(h, delimiter="\t")}
    only = [x for x in os.environ.get("S3_ONLY", "").split(",") if x] or [x for x in recs if x not in have]
    print(f"S3 append: {len(only)} records without Screen 3 rows: {' '.join(only)}", flush=True)
    if not only:
        return
    res = run(only)
    tmp = tempfile.mkdtemp(prefix="s3add_")
    OUT = tmp + "/"
    try:
        write(res, prio)
    finally:
        OUT = final
    new = set(only)
    for name in S3_FILES:
        op = gzip.open if name.endswith(".gz") else open
        with op(final + name, "rt", newline="") as h:
            old_rows = list(csv.reader(h, delimiter="\t"))
        with op(tmp + "/" + name, "rt", newline="") as h:
            add_rows = list(csv.reader(h, delimiter="\t"))
        head, body = old_rows[0], [r for r in old_rows[1:] if r and r[0] not in new]
        assert add_rows[0] == head, f"{name}: columns differ"
        with op(final + name, "wt", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(head); w.writerows(body + add_rows[1:])
        print(f"  {name}: {len(body)} kept + {len(add_rows) - 1} added", flush=True)
    note = open(tmp + "/S3_summary.txt").read().strip().replace("\n", "; ")
    with open(final + "S3_summary.txt", "a") as h:
        h.write(f"Appended {datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d %H:%M} UTC (S3_MODE=append), {len(only)} records: {note}\n")
    shutil.rmtree(tmp, ignore_errors=True)


def main():
    mode = os.environ.get("S3_MODE", "all")
    pdir = os.environ.get("S3_PARTS", HERE + "parts/S3/")
    recs, prio = records()
    print(f"S3 paper audit: {len(recs)} records, mode {mode}", flush=True)
    if mode == "merge":
        N = int(os.environ["NSHARDS"]); res = {}
        for k in range(N):
            res.update(json.load(gzip.open(f"{pdir}/part_{k}of{N}.json.gz", "rt")))
        write(res, prio)
    elif mode == "shard":
        N, k = int(os.environ["NSHARDS"]), int(os.environ["SHARD"])
        res = run(recs[k::N])
        os.makedirs(pdir, exist_ok=True)
        with gzip.open(f"{pdir}/part_{k}of{N}.json.gz", "wt") as f:
            json.dump(res, f)
        print(f"shard {k} of {N}: {len(res)} records written")
    elif mode == "append":
        append(recs, prio)
    else:
        lim = int(os.environ.get("S3_LIMIT", "0"))
        only = [x for x in os.environ.get("S3_ONLY", "").split(",") if x]
        write(run(only or (recs[:lim] if lim else recs)), prio)


if __name__ == "__main__":
    main()
