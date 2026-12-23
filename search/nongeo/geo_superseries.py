# Search completion (2026-10-29): GEO SuperSeries / SubSeries relations of every inventory GSE (acc.cgi brief text, cached).
# Three parallel workers. Usage: python3 -I geo_superseries.py GSE_LIST CACHE_DIR OUT.tsv
import sys, os, time, re, urllib.request, concurrent.futures as cf
lst, outdir, out = sys.argv[1:4]
accs = [l.strip() for l in open(lst) if l.strip()]
def get(acc):
    f = os.path.join(outdir, acc + ".txt")
    if os.path.exists(f) and os.path.getsize(f) > 50: return 0
    u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief"
    for i in range(5):
        try:
            t = urllib.request.urlopen(u, timeout=90).read().decode("utf-8", "replace")
            if "^SERIES" in t or "not found" in t.lower():
                open(f, "w").write(t); return 1
        except Exception:
            pass
        time.sleep(2 ** (i + 1))
    return 0
n = 0
with cf.ThreadPoolExecutor(3) as ex:
    for k, r in enumerate(ex.map(get, accs), 1):
        n += r
        if k % 100 == 0: print("progress", k, "of", len(accs), "new", n, flush=True)
rows = []
for a in accs:
    f = os.path.join(outdir, a + ".txt")
    if not os.path.exists(f): continue
    t = open(f).read()
    for m in re.finditer(r"^!Series_relation = (SuperSeries of|SubSeries of): (GSE\d+)", t, re.M): rows.append((a, m.group(1), m.group(2)))
    for m in re.finditer(r"^!Series_relation = BioProject: \S*?(PRJ[A-Z]+\d+)", t, re.M): rows.append((a, "BioProject", m.group(1)))
with open(out, "w") as w:
    w.write("GSE\trelation\ttarget\n")
    for r in rows: w.write("\t".join(r) + "\n")
missing = [a for a in accs if not os.path.exists(os.path.join(outdir, a + ".txt"))]
print("done", len(accs), "missing", len(missing), "relations", len(rows), flush=True)
