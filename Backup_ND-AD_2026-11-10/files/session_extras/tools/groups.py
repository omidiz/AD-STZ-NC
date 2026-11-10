# Grouped GEO sample labels: counts of characteristics (ID-like fields removed) plus example titles. Usage: python3 groups.py GSE... [-k N]
import sys, re, pandas as pd
gs = pd.read_csv("/home/user/ad-stz-nc/search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
K = int(next((a[2:] for a in sys.argv[1:] if a.startswith("-k")), "14"))
DROP = re.compile(r"^(sample_id|animal_id|lib_size|norm_factor|plate|lane|well|barcode|ngene|numi|nreads|percentmito|plateplus|set|replicate|individual|mouse id|mouse_id|batch id)$", re.I)
def clean(c):
    return " || ".join(p for p in c.split(" || ") if not DROP.match(p.split(":")[0].strip()))
for acc in [a for a in sys.argv[1:] if not a.startswith("-k")]:
    s = gs[gs.GSE == acc]
    g = (s.source.str.slice(0, 40) + " ## " + s.char.map(clean).str.slice(0, 200)).value_counts()
    print(f"== {acc}: {len(s)} samples, {len(g)} label groups; titles e.g. {', '.join(s.title.head(4).str.slice(0,40))}")
    for k, v in g.head(K).items(): print(f"   {v:4d}  {k}")
