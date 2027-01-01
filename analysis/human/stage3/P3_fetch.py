"""P3 download (Kaggle): fetch the chosen files of one GEO series and its series matrix into a new empty folder, and record the
SHA-256 and size of each file (protocol 12). Usage: python3 -I P3_fetch.py <GSE> <file1;file2;...> <outdir> <hash_tsv>
Files are named as in GEO supplementary (S2b_files.tsv); the series matrix files are found from the GEO matrix folder."""
import hashlib, os, re, sys, time, urllib.request

gse, names, out, htsv = sys.argv[1].split("__")[0].split("-GPL")[0], [x for x in sys.argv[2].split(";") if x], sys.argv[3], sys.argv[4]
# files "GSM:<GPL>:<regex>": the per-sample files of the samples on platform <GPL> whose title matches <regex> (e.g. MSBB regions)
os.makedirs(out, exist_ok=True)
base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/"
UA = {"User-Agent": "research-script"}


def get(url, dest=None):
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as h:
                if dest is None:
                    return h.read().decode("utf-8", "replace")
                tmp = dest + ".part"
                with open(tmp, "wb") as f:
                    while True:
                        b = h.read(1 << 20)
                        if not b:
                            break
                        f.write(b)
                os.replace(tmp, dest)
                return dest
        except Exception as e:
            print(f"  retry {k + 1} {url}: {str(e)[:80]}", flush=True)
            time.sleep(10 * (k + 1))
    raise SystemExit(f"DOWNLOAD FAILED {url}")


if names == ["*"]:  # all supplementary files of the series (per-sample files outside a RAW.tar)
    names = sorted(set(n for n in re.findall(r'href="([^"/?]+)"', get(base + "suppl/")) if n != "filelist.txt" and not n.startswith("..")))
mat = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', get(base + "matrix/"))))
gsm_spec = [n for n in names if n.startswith("GSM:")]; names = [n for n in names if not n.startswith("GSM:")]
todo = [("suppl/" + n, n) for n in names] + [("matrix/" + m, m) for m in mat]
if gsm_spec:
    _, gpl, rx = gsm_spec[0].split(":", 2)
    for m in mat:
        if not os.path.exists(os.path.join(out, m)):
            get(base + "matrix/" + m, os.path.join(out, m))
        import gzip
        f = {}
        for l in gzip.open(os.path.join(out, m), "rt", errors="replace"):
            if l.startswith(("!Sample_title", "!Sample_geo_accession", "!Sample_platform_id", "!Sample_supplementary_file")):
                k, *v = l.rstrip("\n").split("\t"); f.setdefault(k, []).append([x.strip('"') for x in v])
        if "!Sample_title" not in f:
            continue
        n = len(f["!Sample_title"][0])
        for j in range(n):
            if f["!Sample_platform_id"][0][j] == gpl and re.search(rx, f["!Sample_title"][0][j]):
                for sf in f.get("!Sample_supplementary_file", []):
                    u = sf[j]
                    if u and u != "NONE":
                        todo.append(("@" + u.replace("ftp://", "https://"), os.path.basename(u)))
    print(f"{gse}: {sum(1 for t in todo if t[0].startswith('@'))} per-sample files on {gpl} with titles matching '{rx}'")
with open(htsv, "a") as hf:
    for rel, n in todo:
        dest = os.path.join(out, n)
        if not os.path.exists(dest):
            print(f"  get {n}", flush=True)
            get(rel[1:] if rel.startswith("@") else base + rel, dest)
        h = hashlib.sha256()
        with open(dest, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        hf.write(f"{gse}\t{n}\t{os.path.getsize(dest)}\t{h.hexdigest()}\t{rel[1:] if rel.startswith('@') else base + rel}\n")
print(f"{gse}: {len(todo)} files")
