"""P3 download of an ArrayExpress / BioStudies study (Kaggle): the files whose names match a regular expression, and the SDRF,
which is turned into a GEO-like series matrix (<id>_series_matrix.txt.gz) so that P3_preprocess.R reads AE studies as GEO ones.
Usage: python3 -I P3_fetch_ae.py <E-MTAB-n> <file regex> <outdir> <hash_tsv>
Pseudo fields: geo_accession = Source Name; title = Source Name; description = Assay Name; supplementary_file = Array Data File
or Derived Array Data File; platform_id = the GPL of the array design (A-AFFY-44 -> GPL570, A-GEOD-n -> GPLn); characteristics =
"<name>: <value>" for each Characteristics[] column (sex, cell type, ...)."""
import csv, gzip, hashlib, io, json, os, re, sys, time, urllib.request

acc, rx, out, htsv = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
os.makedirs(out, exist_ok=True)
UA = {"User-Agent": "research-script"}
AFFY = {"A-AFFY-44": "GPL570", "A-AFFY-37": "GPL571", "A-AFFY-33": "GPL96", "A-AFFY-34": "GPL97", "A-AFFY-141": "GPL6244",
        "A-AFFY-168": "GPL13158", "A-MEXP-1171": "GPL6104"}


def get(url, dest=None):
    for k in range(12):  # EBI refuses connections at times (P3 batch 2): longer back-off
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as h:
                if dest is None:
                    return h.read()
                with open(dest + ".part", "wb") as f:
                    while True:
                        b = h.read(1 << 20)
                        if not b:
                            break
                        f.write(b)
                os.replace(dest + ".part", dest); return dest
        except Exception as e:
            print(f"  retry {k + 1} {url}: {str(e)[:80]}", flush=True); time.sleep(min(30 * (k + 1), 300))
    raise SystemExit(f"DOWNLOAD FAILED {url}")


info = json.loads(get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info"))
base = info["httpLink"].rstrip("/") + "/Files/"
names = re.findall(r'href="([^"?/][^"]*)"', get(base).decode("utf-8", "replace"))
sdrf = [n for n in names if n.endswith(".sdrf.txt")]
want = [n for n in names if re.search(rx, n)]
print(f"{acc}: {len(names)} files listed, {len(want)} match '{rx}', SDRF {sdrf}", flush=True)
if not sdrf:
    raise SystemExit("NO SDRF")
with open(htsv, "a") as hf:
    for n in sdrf + want:
        dest = os.path.join(out, n)
        if not os.path.exists(dest):
            get(base + n, dest); time.sleep(0.5)
        h = hashlib.sha256()
        with open(dest, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        hf.write(f"{acc}\t{n}\t{os.path.getsize(dest)}\t{h.hexdigest()}\t{base + n}\n")

rows = list(csv.reader(open(os.path.join(out, sdrf[0]), encoding="utf-8", errors="replace"), delimiter="\t"))
h, rows = [x.strip() for x in rows[0]], [r for r in rows[1:] if any(r)]
col = lambda name: next((i for i, x in enumerate(h) if x == name), None)
ch = [(i, re.sub(r"^Characteristics\s*\[(.*)\]$", r"\1", x)) for i, x in enumerate(h) if x.startswith("Characteristics")]
samples = {}
adf = col("Array Data File")
narr = {}  # distinct array files per source: more than one = technical replicate arrays of one donor (E-MTAB-5278: DD3056)
for r in rows:
    if adf is not None and r[adf]:
        narr.setdefault(r[col("Source Name")], set()).add(r[adf])
rep = sorted(k for k, v in narr.items() if len(v) > 1)
if rep:
    print(f"{acc}: sources with more than one array (technical replicates, each array kept as a sample; de-duplication in P3.6): {rep}", flush=True)
for r in rows:
    sid = r[col("Source Name")]
    if sid in rep:
        sid = sid + "_" + re.sub(r"\.[A-Za-z]+$", "", r[adf])
    s = samples.setdefault(sid, {"files": [], "assay": r[col("Assay Name")] if col("Assay Name") is not None else "",
                                 "platform": r[col("Array Design REF")] if col("Array Design REF") is not None else "",
                                 "char": [f"{n}: {r[i]}" for i, n in ch] + [f"donor: {r[col('Source Name')]}"]})
    for c in ("Array Data File", "Derived Array Data File"):
        if col(c) is not None and r[col(c)]:
            s["files"].append(r[col(c)])
ids = list(samples)
def src(c):  # organism part, with the cell type when there is one
    d = dict(x.split(": ", 1) for x in c if ": " in x)
    return ", ".join(v for v in (d.get("organism part", ""), d.get("cell type", "")) if v)
gpl = lambda p: AFFY.get(p, re.sub(r"^A-GEOD-", "GPL", p))
lines = ["!Series_geo_accession\t\"" + acc + "\""]
q = lambda k, v: "!Sample_" + k + "\t" + "\t".join('"' + x.replace('"', "'") + '"' for x in v)
lines += [q("title", ids), q("geo_accession", ids), q("platform_id", [gpl(samples[i]["platform"]) for i in ids]),
          q("description", [samples[i]["assay"] for i in ids]), q("source_name_ch1", [src(samples[i]["char"]) for i in ids]),
          q("supplementary_file", [" ".join(samples[i]["files"]) for i in ids])]
for k in range(len(ch) + 1):
    lines.append(q("characteristics_ch1", [samples[i]["char"][k] for i in ids]))
with gzip.open(os.path.join(out, f"{acc}_series_matrix.txt.gz"), "wt") as g:
    g.write("\n".join(lines) + "\n")
print(f"{acc}: pseudo series matrix with {len(ids)} samples (platforms {sorted(set(gpl(samples[i]['platform']) for i in ids))})")
