"""Replace the rows of some records in C3_check.tsv / C3_samples.tsv by the rows of a C3b --meta-only run (in place; new records appended)."""
import sys, pandas as pd
T, recs = sys.argv[1], sys.argv[2].split(",")
for name, meta in (("C3_check.tsv", "meta_check.tsv"), ("C3_samples.tsv", "meta_samples.tsv")):
    cur = pd.read_csv(name, sep="\t", dtype=str, keep_default_na=False)
    new = pd.read_csv(f"{T}/{meta}", sep="\t", dtype=str, keep_default_na=False)
    parts, done = [], set()
    for rec, blk in cur.groupby((cur.Record != cur.Record.shift()).cumsum(), sort=False):
        r = blk.Record.iloc[0]
        if r in recs:
            if r not in done:
                parts.append(new[new.Record == r]); done.add(r)
        else:
            parts.append(blk)
    for r in recs:
        if r not in done:
            parts.append(new[new.Record == r])
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(name, sep="\t", index=False)
    print(name, len(cur), "->", len(out))
