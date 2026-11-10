"""Screen 2 input for rodent candidates outside GEO: one row per experiment/assay with the sample attributes.
  INSDC (SRA/ENA/DDBJ): SRA esummary (library, instrument, BioSample) + BioSample attributes (efetch)
  GSA (CNCB-NGDC):     NGDC search API (experiments: library, BioSample) + BioSample page attributes
  ArrayExpress:        SDRF (Characteristics / Factor Value columns)
  CNGBdb:              sample list (names) from the CNGBdb search API
-> nongeo_samples.tsv.gz
Usage: python3 fetch_nongeo_samples.py <cache_dir>
"""
import csv, gzip, hashlib, html, io, json, os, re, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE + "../nongeo")
from eutil import call, search_all, summaries

INV = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
CACHE = sys.argv[1] if len(sys.argv) > 1 else HERE + "_cache/"
UA = {"User-Agent": "Mozilla/5.0 (systematic-review search; ND-AD protocol)"}
# Prior (v19) rodent candidates held outside GEO, by the accession that holds the reads
PRIOR = {"INSDC": ["PRJNA910147", "PRJNA1521358", "PRJNA1533848", "PRJDB17923", "PRJNA1175674", "PRJNA1458337"],
         "GSA": ["PRJCA074229", "PRJCA009953", "PRJCA026298"]}

def get(url, binary=False):
    for i in range(6):
        try:
            time.sleep(0.4)
            r = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
            return r if binary else r.decode("utf-8", "replace")
        except Exception as e:
            if getattr(e, "code", None) == 404: raise RuntimeError(f"{url}: 404")
            err = e; time.sleep(2 ** i)
    raise RuntimeError(f"{url}: {err}")

def cached(name, make):
    fn = CACHE + name + ".json.gz"
    if not os.path.exists(fn):
        v = make()
        with gzip.open(fn, "wt", encoding="utf-8") as f: json.dump(v, f)
    return json.load(gzip.open(fn, "rt", encoding="utf-8"))

# ---------------- INSDC ----------------
def biosample_attrs(accs):
    out = {}
    for i in range(0, len(accs), 100):
        x = call("efetch", db="biosample", id=",".join(accs[i:i + 100]), retmode="xml")
        for b in ET.fromstring(x).findall("BioSample"):
            at = {a.get("attribute_name"): (a.text or "").strip() for a in b.findall("Attributes/Attribute")}
            name = next((i.text for i in b.findall("Ids/Id") if i.get("db_label") == "Sample name"), "")
            out[b.get("accession")] = {"bs_title": b.findtext("Description/Title") or "", "sample_name": name or "",
                                       "attrs": " || ".join(f"{k}: {v}" for k, v in at.items() if v and v.lower() not in
                                                            ("not applicable", "missing", "not collected", "na", "n/a", "none"))}
    return out

def ena_attrs(accs):
    """BioSamples registered at EBI/DDBJ (SAMEA/SAMD) are not returned by NCBI efetch: read them from the ENA browser API."""
    def make():
        out, xml = {}, []
        for i in range(0, len(accs), 50):
            try:
                xml.append(get("https://www.ebi.ac.uk/ena/browser/api/xml/" + ",".join(accs[i:i + 50])))
            except RuntimeError:   # one unknown accession fails the whole request: retry one by one
                for a in accs[i:i + 50]:
                    try: xml.append(get("https://www.ebi.ac.uk/ena/browser/api/xml/" + a))
                    except RuntimeError: pass
        for x in xml:
            for s in ET.fromstring(x).findall("SAMPLE"):
                bs = next((e.text for e in s.findall(".//EXTERNAL_ID") if e.get("namespace") == "BioSample"), s.get("accession"))
                at = [f"{a.findtext('TAG')}: {a.findtext('VALUE')}" for a in s.findall(".//SAMPLE_ATTRIBUTE")
                      if a.findtext("TAG") and a.findtext("VALUE") and not a.findtext("TAG").startswith("ENA-")]
                out[bs] = {"bs_title": s.findtext("TITLE") or "", "sample_name": s.get("alias") or "", "attrs": " || ".join(at)}
        return out
    return cached("ena_attrs_" + hashlib.md5(",".join(accs).encode()).hexdigest()[:12], make) if accs else {}

def insdc(prj):
    def make():
        n, ids = search_all("sra", f"{prj}[BioProject]")
        if not n: n, ids = search_all("sra", prj)
        rows = []
        for uid, s in summaries("sra", ids).items():
            x = ET.fromstring("<r>" + s["expxml"] + "</r>")
            g = lambda p, a=None: ((x.find(p).get(a) if a else (x.find(p).text or "")) if x.find(p) is not None else "")
            rows.append({"unit": g("Biosample") or g("Sample", "acc"), "assay": g("Experiment", "acc"), "title": g("Summary/Title"),
                         "lib_name": g("Library_descriptor/LIBRARY_NAME"), "lib_strategy": g("Library_descriptor/LIBRARY_STRATEGY"),
                         "lib_source": g("Library_descriptor/LIBRARY_SOURCE"), "lib_selection": g("Library_descriptor/LIBRARY_SELECTION"),
                         "platform": g("Summary/Platform", "instrument_model"), "organism": g("Organism", "ScientificName"),
                         "n_runs": len(re.findall(r"<Run ", s.get("runs", "")))})
        bs = biosample_attrs(sorted({r["unit"] for r in rows if r["unit"].startswith("SAM")}))
        for r in rows: r.update(bs.get(r["unit"], {"bs_title": "", "sample_name": "", "attrs": ""}))
        return rows
    return cached("insdc_" + prj, make)

# ---------------- GSA ----------------
GSA_LABEL = {"样品名称": "sample name", "来源生物": "organism", "品种": "breed", "种": "strain", "年龄": "age", "性别": "sex",
             "组织器官": "tissue", "细胞系": "cell line", "细胞类型": "cell type", "细胞亚型": "cell subtype", "发育阶段": "dev stage",
             "疾病名称": "disease", "疾病分期": "disease stage", "基因型": "genotype", "表型": "phenotype", "处理方法": "treatment",
             "健康状况": "health state", "类型": "type", "取样来源": "sample source", "实验材料提供者": "provider",
             "饲养方法": "husbandry", "养殖方法": "rearing", "采样单位": "sampling unit", "收集/保存方法": "collection",
             "出生时间": "birth date", "出生地点": "birth place", "品种历史": "breed history", "死亡日期": "death date",
             "地理分布": "geo", "经纬度": "lat-lon", "凭证标本": "voucher", "贮藏条件": "storage", "记录册编号": "record", "中医症候": "TCM syndrome"}
STOP = {"发布日期", "项目编号", "提交者"}

def ngdc(db, q):
    out, start = [], 0
    while True:
        u = "https://ngdc.cncb.ac.cn/search/api/specific?" + urllib.parse.urlencode({"db": db, "q": q, "start": start, "length": 100})
        d = json.loads(get(u))["result"]["data"]
        out += d["data"]; start += 100
        if start >= d["recordsTotal"] or not d["data"]: return out

def gsa_sample(samc):
    t = get(f"https://ngdc.cncb.ac.cn/biosample/browse/{samc}")
    t = re.sub(r"<!--.*?-->|<script.*?</script>|<style.*?</style>", "", t, flags=re.S)
    lines = [l.strip() for l in html.unescape(re.sub(r"<[^>]+>", "\n", t)).splitlines() if l.strip()]
    if "样本属性" not in lines: return ""
    lines = lines[lines.index("样本属性") + 1:]
    at = []
    for i, l in enumerate(lines):
        if l in STOP: break
        if l in GSA_LABEL and i + 1 < len(lines) and lines[i + 1] not in GSA_LABEL and lines[i + 1] not in STOP:
            at.append(f"{GSA_LABEL[l]}: {lines[i + 1]}")
    return " || ".join(at)

def gsa(prj):
    def make():
        rows = []
        for e in ngdc("gsa", prj):
            a = e.get("attrs") or {}
            if a.get("BioProject") != prj: continue
            rows.append({"unit": a.get("BioSample", ""), "assay": a.get("Accession", e["id"]), "title": a.get("Title", e.get("title", "")),
                         "lib_name": "", "lib_strategy": a.get("StrategyName", ""), "lib_source": a.get("SourceName", ""),
                         "lib_selection": a.get("SelectionName", ""), "platform": a.get("PlatformName", ""),
                         "organism": ";".join(x for x in e.get("species") or [] if x), "n_runs": ""})
        names = {e["id"]: (e.get("attrs") or {}).get("SampleName", e.get("title", "")) for e in ngdc("biosample", prj)
                 if (e.get("attrs") or {}).get("BioProject") == prj}
        for r in rows:
            r.update({"bs_title": "", "sample_name": names.get(r["unit"], ""), "attrs": gsa_sample(r["unit"]) if r["unit"] else ""})
        if not rows:   # samples registered, experiments not public
            rows = [{"unit": s, "assay": "", "title": n, "lib_name": "", "lib_strategy": "", "lib_source": "", "lib_selection": "",
                     "platform": "", "organism": "", "n_runs": "", "bs_title": "", "sample_name": n, "attrs": gsa_sample(s)}
                    for s, n in names.items()]
        return rows
    return cached("gsa_" + prj, make)

# ---------------- ArrayExpress ----------------
def ae(acc):
    def make():
        t = get(f"https://www.ebi.ac.uk/biostudies/files/{acc}/{acc}.sdrf.txt")
        rd = list(csv.reader(io.StringIO(t), delimiter="\t"))
        hdr, rows = rd[0], [r for r in rd[1:] if any(r)]
        keep = [i for i, h in enumerate(hdr) if h.startswith(("Characteristics", "Factor Value"))]
        col = lambda name: next((i for i, h in enumerate(hdr) if h == name), None)
        out = []
        for r in rows:
            at = " || ".join(f"{re.sub(r'^(Characteristics|Factor Value) ?', '', hdr[i]).strip('[] ')}: {r[i]}" for i in keep if i < len(r) and r[i])
            ga = lambda n: r[col(n)] if col(n) is not None and col(n) < len(r) else ""
            out.append({"unit": ga("Source Name"), "assay": ga("Assay Name") or ga("Hybridization Name"), "title": ga("Source Name"),
                        "lib_name": "", "lib_strategy": ga("Comment[LIBRARY_STRATEGY]"), "lib_source": ga("Comment[LIBRARY_SOURCE]"),
                        "lib_selection": ga("Comment[LIBRARY_SELECTION]"), "platform": ga("Array Design REF") or ga("Comment[INSTRUMENT_MODEL]"),
                        "organism": "", "n_runs": "", "bs_title": "", "sample_name": ga("Source Name"), "attrs": at})
        return out
    return cached("ae_" + acc, make)

# ---------------- CNGBdb ----------------
def cngb(acc):
    def make():
        out, start = [], 0
        while True:
            d = json.loads(get(f"https://db.cngb.org/search/ajax/sample/?q={acc}&start={start}"))["data"]
            for e in d["result"]:
                out.append({"unit": e["identifier"], "assay": "", "title": e["sample_name"]["name"], "lib_name": "", "lib_strategy": "",
                            "lib_source": "", "lib_selection": "", "platform": "", "organism": e["organism"]["name"], "n_runs": "",
                            "bs_title": "", "sample_name": e["sample_name"]["name"], "attrs": ""})
            start += 10
            if start >= d["total"] or not d["result"]: return out
    return cached("cngb_" + acc, make)

if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    nc = pd.read_excel(INV, sheet_name="New_Candidates", dtype=str).fillna("")
    nc = nc[nc.Repository != "GEO"]
    jobs = [(r.Record_ID, r.Repository) for _, r in nc.iterrows()]
    jobs += [(p, "Prior (v19): INSDC") for p in PRIOR["INSDC"]] + [(p, "Prior (v19): GSA") for p in PRIOR["GSA"]]
    out = []
    for acc, repo in jobs:
        fn = (insdc if acc.startswith(("PRJNA", "PRJEB", "PRJDB")) else gsa if acc.startswith("PRJCA")
              else ae if acc.startswith("E-") else cngb if acc.startswith("CNP") else None)
        try:
            rows = fn(acc)
        except Exception as e:
            print("FAILED", acc, e, file=sys.stderr); rows = []
        if not rows: rows = [{"unit": "", "title": "(no sample-level records returned)"}]
        miss = sorted({r["unit"] for r in rows if not r.get("attrs") and r.get("unit", "").startswith(("SAMEA", "SAMD", "ERS", "DRS"))})
        ena = ena_attrs(miss)
        for r in rows:
            if not r.get("attrs") and r.get("unit") in ena: r.update(ena[r["unit"]])
        out += [{"record": acc, "repository": repo, **r} for r in rows]
        print(acc, len(rows), file=sys.stderr, flush=True)
    pd.DataFrame(out).to_csv(HERE + "nongeo_samples.tsv.gz", sep="\t", index=False, compression="gzip")
    print("records", len(jobs), "rows", len(out), file=sys.stderr)
