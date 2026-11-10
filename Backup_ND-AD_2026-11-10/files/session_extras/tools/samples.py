# Print sample-level labels (title / source / characteristics) for GEO or non-GEO records, grouped. Usage: python3 samples.py ACC [ACC...] [-n N]
import sys, pandas as pd
R = "/home/user/ad-stz-nc/search/screen2/"
gs = pd.read_csv(R + "geo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
ng = pd.read_csv(R + "nongeo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
args = [a for a in sys.argv[1:] if not a.startswith("-n")]
N = int(next((a[2:] for a in sys.argv[1:] if a.startswith("-n")), "60"))
for acc in args:
    if acc.startswith("GSE"):
        s = gs[gs.GSE == acc]
        print(f"== {acc}: {len(s)} samples; columns {list(gs.columns)}")
        cols = [c for c in ("GSM", "title", "source", "char") if c in s.columns]
        for _, r in s.head(N).iterrows(): print("  " + " | ".join(r[c][:150] for c in cols))
    else:
        s = ng[ng.record == acc]
        print(f"== {acc}: {len(s)} samples; columns {list(ng.columns)}")
        for _, r in s.head(N).iterrows(): print("  " + " | ".join(str(r[c])[:220] for c in ng.columns if c != "record"))
