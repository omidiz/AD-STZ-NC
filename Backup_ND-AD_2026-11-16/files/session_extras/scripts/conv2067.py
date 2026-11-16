import sys, pandas as pd
X = pd.read_excel(sys.argv[1], engine="xlrd", na_values=["NA"], dtype={"ids": str})
X.columns = [str(c).strip() for c in X.columns]
keep = ["ids"] + [c for c in X.columns if c.startswith(("M_N", "A_N"))] + ["gene_symbol", "Name", "oligo_type"]
X[keep].to_csv(sys.argv[2], sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
print(len(X), keep)
