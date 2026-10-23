"""M3 technical QC for gene-level count matrices (no differential expression).

Usage: python3 -I m3_qc.py <dataset_id> <counts_file> <design_json>
design_json: {"columns": {"<col>": {"group": "...", "batch": "...", "animal": "..."}},
              "species": "rat"|"mouse", "id_col": <int or null>, "sep": "," or "\\t",
              "skip_cols": [...]}  (columns not listed in "columns" are dropped and reported)
Writes M3/qc/<dataset_id>_qc.json and prints a text summary.
"""
import sys, json, os, re
import numpy as np, pandas as pd

ds, path, dpath = sys.argv[1:4]
design = json.load(open(dpath))
out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "qc")
os.makedirs(out_dir, exist_ok=True)

# ---------- load ----------
if path.lower().endswith((".xlsx", ".xls")):
    raw = pd.read_excel(path)
else:
    raw = pd.read_csv(path, sep=design.get("sep", "\t"), compression="infer")
idc = raw.columns[design.get("id_col", 0)]
ids = raw[idc].astype(str)
cols = list(design["columns"])
dropped = [c for c in raw.columns if c not in cols and c != idc]
m = raw[cols].copy()
m.index = ids

rep = {"dataset": ds, "file": os.path.basename(path), "n_rows": int(len(m)),
       "columns_used": cols, "columns_dropped": dropped}

# ---------- integrity ----------
num = m.apply(pd.to_numeric, errors="coerce")
rep["non_numeric_cells"] = int(num.isna().sum().sum() - m.isna().sum().sum())
rep["missing_cells"] = int(num.isna().sum().sum())
num = num.fillna(0)
rep["negative_cells"] = int((num < 0).sum().sum())
rep["non_integer_cells"] = int((num.round() != num).sum().sum())
dup = ids[ids.duplicated(keep=False)]
rep["duplicate_ids"] = {"n_ids": int(dup.nunique()), "n_rows": int(len(dup)),
                        "examples": sorted(dup.unique())[:10]}
rep["all_zero_rows"] = int((num.sum(axis=1) == 0).sum())

# ---------- per-sample ----------
lib = num.sum()
spec = design["species"]
sym = raw[raw.columns[design["symbol_col"]]].astype(str).values if design.get("symbol_col") is not None else num.index
mito = pd.Index(sym).str.match(r"(?i)^mt-")
markers = {
    "sex_female": ["Xist"],
    "sex_male": ["Ddx3y", "Kdm5d", "Uty", "Eif2s3y"],
    "hippocampus": ["Prox1", "C1ql2", "Zbtb20", "Neurod6"],
    "cerebellum": ["Gabra6", "Cbln1", "Car8"],
    "striatum": ["Gpr88", "Ppp1r1b", "Penk"],
    "hypothalamus": ["Pmch", "Hcrt", "Avp", "Oxt"],
    "choroid_plexus": ["Ttr", "Kl"],
    "blood": ["Hba-a1", "Hbb-bs", "Hba1", "Hbb", "Hbb-b1"],
}
cpm = num / lib * 1e6
cpm_sym = cpm.copy(); cpm_sym.index = sym
per = {}
for c in cols:
    s = num[c]
    d = {"group": design["columns"][c].get("group"), "batch": design["columns"][c].get("batch"),
         "animal": design["columns"][c].get("animal"),
         "library_size": int(s.sum()), "genes_detected_ge1": int((s >= 1).sum()),
         "genes_detected_ge10": int((s >= 10).sum()),
         "pct_mito": round(float(s.values[mito].sum() / s.sum() * 100), 2) if mito.any() else None,
         "pct_top20_genes": round(float(s.sort_values(ascending=False).head(20).sum() / s.sum() * 100), 2)}
    for k, gl in markers.items():
        present = [g for g in gl if g in cpm_sym.index]
        d["cpm_" + k] = round(float(cpm_sym.loc[present, c].sum()), 1) if present else None
    per[c] = d
rep["samples"] = per

# ---------- sample similarity / PCA (QC only) ----------
keep = (cpm >= 1).sum(axis=1) >= max(2, len(cols) // 2)
lc = np.log2(cpm[keep] + 1)
lc = lc[~lc.index.duplicated()]
rep["genes_for_pca"] = int(len(lc))
corr = lc.corr(method="pearson")
rep["median_corr_to_others"] = {c: round(float(corr[c].drop(c).median()), 4) for c in cols}
x = lc.sub(lc.mean(axis=1), axis=0).T.values
u, sv, vt = np.linalg.svd(x - x.mean(axis=0), full_matrices=False)
var = sv ** 2 / (sv ** 2).sum()
pcs = u * sv
rep["pca_var_explained"] = [round(float(v), 3) for v in var[:4]]
rep["pca_coords"] = {c: [round(float(pcs[i, 0]), 2), round(float(pcs[i, 1]), 2)] for i, c in enumerate(cols)}
# outlier flag: median correlation more than 3 MAD below the median
mc = pd.Series(rep["median_corr_to_others"])
mad = (mc - mc.median()).abs().median() or 1e-9
rep["outlier_flags"] = [c for c in cols if (mc.median() - mc[c]) / mad > 3]

json.dump(rep, open(os.path.join(out_dir, f"{ds}_qc.json"), "w"), indent=1)

# ---------- print ----------
print(f"== {ds} | {rep['file']} | rows={rep['n_rows']} | used={len(cols)} dropped={dropped}")
print(f"integrity: missing={rep['missing_cells']} negative={rep['negative_cells']} non-integer={rep['non_integer_cells']} "
      f"dup_ids={rep['duplicate_ids']['n_ids']} ({rep['duplicate_ids']['n_rows']} rows) all-zero rows={rep['all_zero_rows']}")
hdr = ["sample", "group", "batch", "lib(M)", "det>=10", "%mito", "%top20", "Xist", "Ychr", "HIP", "CB", "STR", "HYP", "ChP", "medCor", "PC1", "PC2"]
print("\t".join(hdr))
for c in cols:
    d = per[c]
    print("\t".join(str(v) for v in [c, d["group"], d["batch"], round(d["library_size"] / 1e6, 2), d["genes_detected_ge10"],
                                      d["pct_mito"], d["pct_top20_genes"], d["cpm_sex_female"], d["cpm_sex_male"],
                                      d["cpm_hippocampus"], d["cpm_cerebellum"], d["cpm_striatum"], d["cpm_hypothalamus"],
                                      d["cpm_choroid_plexus"], rep["median_corr_to_others"][c], *rep["pca_coords"][c]]))
print("PCA var explained:", rep["pca_var_explained"], "| genes:", rep["genes_for_pca"], "| outliers:", rep["outlier_flags"])
