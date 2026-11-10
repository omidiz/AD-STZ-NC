"""Screen 2 input: series header + sample metadata (no expression data) for every rodent GEO candidate.
Candidates = New_Candidates (GEO rows) + Prior_Candidates rodent rows with a GSE accession.
Sources: GEO 'brief' SOFT (acc.cgi, targ=self / targ=gsm); for very large series (> BIG samples, e.g. plate-based
single-cell series or DrugMatrix) the header of the series-matrix file(s) is streamed instead (stops at the data table).
Raw text is cached in CACHE (outside the repo); parsed tables go to screen2/:
  geo_series.tsv       one row per GSE (title, design, files, relations, platforms)
  geo_samples.tsv.gz   one row per GSM (title, source, characteristics, molecule, library, platform, files)
Usage: python3 fetch_geo_samples.py <cache_dir>
"""
import gzip, os, re, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
INV = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
CACHE = sys.argv[1] if len(sys.argv) > 1 else HERE + "_cache/"
URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ={}&form=text&view=brief"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/{}nnn/{}/matrix/"
BIG = 1500

def get(url, timeout=180):
    for i in range(6):
        try:
            time.sleep(0.4)
            return urllib.request.urlopen(url, timeout=timeout)
        except Exception as e:
            err = e; time.sleep(2 ** i)
    raise RuntimeError(f"{url}: {err}")

def cached(fn, make):
    if not os.path.exists(fn):
        t = make()
        with gzip.open(fn + ".tmp", "wt", encoding="utf-8") as f: f.write(t)
        os.replace(fn + ".tmp", fn)
    return gzip.open(fn, "rt", encoding="utf-8", errors="replace").read()

def soft(acc, targ):
    def make():
        for i in range(4):
            t = get(URL.format(acc, targ)).read().decode("utf-8", "replace")
            if t.lstrip().startswith("^"): return t
            time.sleep(5 * (i + 1))
        raise RuntimeError(f"{acc} {targ}: no SOFT")
    return cached(f"{CACHE}{acc}_{targ}.soft.gz", make)

def matrix_header(gse):
    """Header lines of every series-matrix file of a series (stops at the data table)."""
    def make():
        idx = get(FTP.format(gse[:-3], gse)).read().decode()
        out = []
        for f in sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', idx))):
            with gzip.GzipFile(fileobj=get(FTP.format(gse[:-3], gse) + f, timeout=600)) as z:
                for line in z:
                    line = line.decode("utf-8", "replace")
                    if line.startswith("!series_matrix_table_begin"): break
                    out.append(line.rstrip("\n"))
            out.append("#END_OF_FILE " + f)
        return "\n".join(out)
    return cached(f"{CACHE}{gse}_matrixhdr.txt.gz", make)

def blocks(text, kind):
    """Yield (accession, {field: [values]}) for each ^KIND block of a SOFT text."""
    cur, acc = None, None
    for line in text.splitlines():
        if line.startswith("^"):
            if cur is not None: yield acc, cur
            k, _, v = line[1:].partition(" = ")
            cur, acc = ({}, v.strip()) if k == kind else (None, None)
        elif cur is not None and line.startswith("!"):
            k, _, v = line[1:].partition(" = ")
            cur.setdefault(k, []).append(v.strip())
    if cur is not None: yield acc, cur

def matrix_samples(text):
    """Sample blocks ({field: [values]}) from series-matrix headers (one column per GSM)."""
    out = {}
    for part in text.split("#END_OF_FILE"):
        rows = [l.split("\t") for l in part.splitlines() if l.startswith("!Sample_")]
        ids = next((r[1:] for r in rows if r[0] == "!Sample_geo_accession"), [])
        ids = [x.strip('"') for x in ids]
        for r in rows:
            k = r[0][1:]
            for gsm, v in zip(ids, r[1:]):
                v = v.strip('"')
                if v: out.setdefault(gsm, {}).setdefault(k, []).append(v)
    return out.items()

def candidates():
    nc = pd.read_excel(INV, sheet_name="New_Candidates", dtype=str).fillna("")
    pc = pd.read_excel(INV, sheet_name="Prior_Candidates", dtype=str).fillna("")
    pc = pc[~pc.Species.str.contains("Homo")]
    g = list(nc.loc[nc.Repository == "GEO", "Record_ID"])
    g += [m for r in pc.Record_ID for m in re.findall(r"GSE\d+", r)]
    return sorted(set(g), key=lambda x: int(x[3:]))

def sample_text(gse, n):
    return ("matrix", matrix_header(gse)) if n > BIG else ("soft", soft(gse, "gsm"))

if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    gses = candidates()
    with ThreadPoolExecutor(4) as ex:
        series = dict(zip(gses, ex.map(lambda g: dict(blocks(soft(g, "self"), "SERIES")).get(g, {}), gses)))
    print("series headers:", len(series), file=sys.stderr, flush=True)
    nn = {g: len(s.get("Series_sample_id", [])) for g, s in series.items()}
    todo = [g for g in gses if nn[g]]
    with ThreadPoolExecutor(4) as ex:
        texts = dict(zip(todo, ex.map(lambda g: sample_text(g, nn[g]), todo)))
    S, G = [], []
    for gse in gses:
        ser = series[gse]
        j = lambda k, sep="; ": sep.join(ser.get(k, []))
        rel = ser.get("Series_relation", [])
        S.append({"GSE": gse, "title": j("Series_title"), "type": j("Series_type"), "pubmed": j("Series_pubmed_id"),
                  "n_gsm": nn[gse], "platforms": j("Series_platform_id"),
                  "organisms": "; ".join(sorted(set(ser.get("Series_sample_organism", [])))),
                  "design": j("Series_overall_design", " "), "summary": j("Series_summary", " "),
                  "suppl": "; ".join(os.path.basename(x) for x in ser.get("Series_supplementary_file", [])),
                  "superseries_of": "; ".join(x.split(": ")[1] for x in rel if x.startswith("SuperSeries of")),
                  "subseries_of": "; ".join(x.split(": ")[1] for x in rel if x.startswith("SubSeries of")),
                  "bioproject": "; ".join(x.rsplit("/", 1)[-1] for x in rel if x.startswith("BioProject")),
                  "sra": "; ".join(x.split("term=")[-1] for x in rel if x.startswith("SRA")),
                  "status": j("Series_status"), "sample_source": texts.get(gse, ("", ""))[0]})
        if gse not in texts: continue
        kind, text = texts[gse]
        for gsm, s in (blocks(text, "SAMPLE") if kind == "soft" else matrix_samples(text)):
            f = lambda k, sep="; ": sep.join(s.get(k, []))
            G.append({"GSE": gse, "GSM": gsm, "title": f("Sample_title"), "source": f("Sample_source_name_ch1"),
                      "organism": f("Sample_organism_ch1"), "char": f("Sample_characteristics_ch1", " || "),
                      "channels": f("Sample_channel_count"), "source2": f("Sample_source_name_ch2"),
                      "char2": f("Sample_characteristics_ch2", " || "), "molecule": f("Sample_molecule_ch1"),
                      "lib_strategy": f("Sample_library_strategy"), "lib_source": f("Sample_library_source"),
                      "lib_selection": f("Sample_library_selection"), "platform": f("Sample_platform_id"), "type": f("Sample_type"),
                      "description": f("Sample_description", " ")[:400],
                      "suppl": "; ".join(os.path.basename(v) for k, vs in s.items() if k.startswith("Sample_supplementary_file")
                                         for v in vs if v not in ("NONE", "")),
                      "series": f("Sample_series_id")})
    pd.DataFrame(S).to_csv(HERE + "geo_series.tsv", sep="\t", index=False)
    pd.DataFrame(G).to_csv(HERE + "geo_samples.tsv.gz", sep="\t", index=False, compression="gzip")
    print("series", len(S), "samples", len(G), file=sys.stderr)
