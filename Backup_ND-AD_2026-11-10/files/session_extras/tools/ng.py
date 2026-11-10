# usage: python3 ng.py ACC [ACC ...]  — tabulate non-GEO sample attributes per record
import sys, re, pandas as pd
from collections import Counter
n = pd.read_csv("/home/user/ad-stz-nc/search/screen2/nongeo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
def kv(a):
    d = {}
    for x in a.split(" || "):
        if ": " in x:
            k, v = x.split(": ", 1); d.setdefault(k.strip().lower(), v.strip())
    return d
for acc in sys.argv[1:]:
    d = n[n.record == acc]
    print("=====", acc, len(d), "rows")
    if d.empty: continue
    A = [kv(a) for a in d["attrs"]]
    keys = sorted({k for a in A for k in a})
    vary = [k for k in keys if len({a.get(k, "") for a in A}) > 1 and k not in ("sample name", "title", "biosamplemodel", "individual", "description", "source_name")]
    const = {k: A[0].get(k) for k in keys if k not in vary and A[0].get(k)}
    print("const:", "; ".join(f"{k}={v}" for k, v in list(const.items())[:12]))
    if vary:
        c = Counter(tuple(a.get(k, "") for k in vary) for a in A)
        print("vary:", vary)
        for k, v in sorted(c.items()): print("   ", " | ".join(k), ":", v)
    pat = lambda s: re.sub(r"\d+", "#", s)
    for col in ("lib_name", "sample_name", "bs_title", "unit"):
        vals = [x for x in d[col] if x]
        if vals:
            c = Counter(pat(x) for x in vals)
            if 1 < len(c) <= 30: print(f"{col} patterns:", dict(c)); break
            if len(c) > 30: print(f"{col} examples:", vals[:30]); break
