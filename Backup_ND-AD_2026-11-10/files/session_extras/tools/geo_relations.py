# GEO series header (brief text view) for many GSE; caches raw text, writes GSE<TAB>relation<TAB>target. Usage: python3 -I geo_relations.py LIST OUTDIR OUT.tsv
import sys, os, time, re, urllib.request
lst, outdir, out = sys.argv[1:4]
accs = [l.strip() for l in open(lst) if l.strip()]
def get(acc):
    u = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief"
    for i in range(5):
        try:
            t = urllib.request.urlopen(u, timeout=60).read().decode("utf-8", "replace")
            if "^SERIES" in t: return t
            if "could not find" in t.lower() or "not found" in t.lower(): return t
        except Exception:
            pass
        time.sleep(2 ** (i + 1))
    return ""
rows, n = [], 0
for a in accs:
    f = os.path.join(outdir, a + ".txt")
    if not (os.path.exists(f) and os.path.getsize(f) > 50):
        t = get(a); open(f, "w").write(t); n += 1; time.sleep(0.35)
    t = open(f).read()
    for m in re.finditer(r"^!Series_relation = (SuperSeries of|SubSeries of): (GSE\d+)", t, re.M):
        rows.append((a, m.group(1), m.group(2)))
    if n and n % 200 == 0: print("fetched", n, flush=True)
with open(out, "w") as w:
    w.write("GSE\trelation\ttarget\n")
    for r in rows: w.write("\t".join(r) + "\n")
print("done", len(accs), "fetched", n, "relations", len(rows), flush=True)
