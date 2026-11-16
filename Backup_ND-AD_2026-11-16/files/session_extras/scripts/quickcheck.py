import pandas as pd, numpy as np, os, io, subprocess, sys
M = pd.read_csv("ref/gene_map_mouse.tsv.gz", sep="\t", dtype=str).fillna("")
GENES = ["App", "Psen1", "Mapt", "Thy1", "Prnp", "Gfap", "C4b", "Cd68", "Trem2", "Clec7a", "Cst7", "Xist", "Ddx3y"]
ens = M[(M.key_type.str.contains("ensembl", case=False)) & M.symbol.isin(GENES)].drop_duplicates("key")
e2s = dict(zip(ens.key, ens.symbol))
F = pd.read_csv("F1_fastq_runs.tsv", sep="\t", dtype=str).fillna("")
old = pd.read_csv(io.StringIO(subprocess.run(["git","show","00b0c27~1:analysis/rodent/F1_fastq_runs.tsv"],capture_output=True,text=True).stdout), sep="\t", dtype=str)
N = F[~F.Cell_id.isin(old.Cell_id)].drop_duplicates(["Cell_id", "Sample"])
want = sys.argv[1:] 
rows = []
for cid, g in N.groupby("Cell_id"):
    if want and cid not in want: continue
    vals = {}
    for r in g.itertuples():
        p = f"fastq/samples/{r.Record}/{r.Sample}.tsv.gz"
        if os.path.exists(p):
            x = pd.read_csv(p, sep="\t", index_col=0)
            x = x[x.index.isin(e2s)]
            vals[r.Sample] = np.log2(x.TPM.groupby(x.index.map(e2s)).sum() + 1)
    if not vals: continue
    V = pd.DataFrame(vals).T; grp = g.set_index("Sample").Group.reindex(V.index)
    nc, nk = (grp == "control").sum(), (grp == "case").sum()
    if nc < 2 or nk < 2:
        continue
    d = V[grp == "case"].mean() - V[grp == "control"].mean()
    rows.append({"Cell": cid, "Class": g.Class.iloc[0], "n": f"{nc}v{nk}", **{k: round(d.get(k, np.nan), 2) for k in GENES}})
print(pd.DataFrame(rows).to_string(index=False))
