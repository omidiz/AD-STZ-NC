import sys, numpy as np, pandas as pd
X = pd.read_excel(sys.argv[1], engine="xlrd", na_values=["NA"])
X.columns = [str(c).strip() for c in X.columns]
M = [c for c in X.columns if c.startswith("M_N")]; A = [c for c in X.columns if c.startswith("A_N")]
print(M, A); print(X.oligo_type.value_counts().head(8).to_dict())
print("rows", len(X), "complete M rows", int(X[M].notna().all(axis=1).sum()), "symbol missing", int(X.gene_symbol.isna().sum()))
print(X[M].describe().round(2).to_string()); print(X[A].describe().round(2).loc[["mean", "min", "max"]].to_string())
for g in ["App", "Xist", "Ddx3y", "Thy1", "Gfap", "C4b", "Cst7", "Ctss", "Trem2", "Cd68"]:
    r = X[X.gene_symbol == g]
    if len(r): print(g, r[M].round(2).values.tolist())
