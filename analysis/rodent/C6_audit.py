"""C6 - audit of the cells behind the signatures (run after C7; nothing is changed, the table is read by a person).
For every primary cell of C7_cells.tsv:
  Marker check (AD-model cells): t statistics of ten genes that rise with plaque / tau pathology in mouse and rat brain
      (Cst7, Clec7a, Itgax, Trem2, Tyrobp, Cd68, Gfap, Lgals3bp, Ccl6, Mpeg1). Most of them clearly lower in the model animals
      than in the controls points to swapped or wrong group labels (flag MARKERS_DOWN). No rise is common and is not flagged
      (young animals, tau models without gliosis, tissues without pathology).
  Agreement with the other studies of its signature: Spearman correlation of the cell's z with the combined z of the other
      cells of the signature (k >= 2). A clearly negative value is flagged OPPOSITE (labels, batch or a different biology).
  Size of the result: share of genes at FDR < 0.05 in the cell (C5). More than half of the genes is flagged MANY_DE
      (a strong model, or a technical difference between the groups: read with the agreement column).
  Sex: where the sex covariate came from (GEO / data), SEXCONF, and the gene-mapping share from C7.
Run (Kaggle / server), from the repository root, after C7:   python analysis/rodent/C6_audit.py
Output: analysis/rodent/C6_audit.tsv (commit)."""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C7)
MARKERS = ["Cst7", "Clec7a", "Itgax", "Trem2", "Tyrobp", "Cd68", "Gfap", "Lgals3bp", "Ccl6", "Mpeg1"]


def main():
    K = pd.read_csv(HERE + "C7_cells.tsv", sep="\t", dtype=str).fillna("")
    R = pd.read_csv(HERE + "C5_summary.tsv", sep="\t", dtype=str).fillna("").set_index("Cell_id")
    rows = []
    for name, g in K.groupby("Signature", sort=False):
        sp, arm = name.split("__")[0], name.split("__")[2]
        used = list(g[g.Used == "yes"].Cell_id)
        Z = {c: C7.z_of(C7.load_de(c, sp, g.set_index("Cell_id").Method[c])) for c in g.Cell_id}
        w = {c: np.sqrt(float(R.N_eff.get(c, 1) or 1)) for c in g.Cell_id}
        for r in g.itertuples():
            d = C7.load_de(r.Cell_id, sp, r.Method)
            row = {"Cell_id": r.Cell_id, "Signature": name, "Used": r.Used, "Reason": r.Reason[:80],
                   "n": f"{R.n_control.get(r.Cell_id, '')}v{R.n_case.get(r.Cell_id, '')}", "Genes_mapped": r.Genes_mapped,
                   "Mapped_share": r.Mapped_share, "Covariates": R.Covariates.get(r.Cell_id, ""),
                   "Sex_source": R.Sex_source.get(r.Cell_id, "") if "Sex_source" in R else "",
                   "DE_share": round(float(R.FDR05.get(r.Cell_id, 0) or 0) / max(float(R.Genes_tested.get(r.Cell_id, 1) or 1), 1), 3)}
            flags = [f for f in (R.Flag.get(r.Cell_id, "") if "Flag" in R else "").split(";") if f]
            if arm == "AD":
                t = d.t.reindex(MARKERS).dropna()
                row.update({"Markers_found": len(t), "Markers_up": int((t > 0).sum()), "Markers_mean_t": round(float(t.mean()), 2) if len(t) else ""})
                if len(t) >= 6 and t.mean() < -2 and (t < 0).mean() >= 0.8:
                    flags.append("MARKERS_DOWN")
            others = [c for c in used if c != r.Cell_id]
            if others:  # combined z of the other used cells (weights sqrt(N_eff)), on the genes of this cell
                M = pd.DataFrame({c: Z[c] for c in others}).reindex(Z[r.Cell_id].index)
                zo, kg = C7.stouffer(M.values, np.tile([w[c] for c in others], (len(M), 1)))
                ok = (kg > 0) & ~np.isnan(zo)
                if ok.sum() > 100:
                    rho = stats.spearmanr(Z[r.Cell_id].values[ok], zo[ok]).statistic
                    row.update({"Others_k": len(others), "Rho_with_others": round(float(rho), 3)})
                    if rho < -0.1:
                        flags.append("OPPOSITE")
            if row["DE_share"] > 0.5:
                flags.append("MANY_DE")
            row["Flags"] = ";".join(flags)
            rows.append(row)
    A = pd.DataFrame(rows)
    cols = ["Cell_id", "Signature", "Used", "n", "Genes_mapped", "Mapped_share", "Covariates", "Sex_source", "DE_share", "Markers_found",
            "Markers_up", "Markers_mean_t", "Others_k", "Rho_with_others", "Flags", "Reason"]
    A = A.reindex(columns=cols)
    A.to_csv(HERE + "C6_audit.tsv", sep="\t", index=False)
    f = A[A.Flags.fillna("") != ""]
    print(f"{len(A)} primary cells; flagged: {len(f)}")
    print(f[["Cell_id", "Signature", "Used", "n", "DE_share", "Markers_mean_t", "Rho_with_others", "Flags"]].to_string(index=False))
    low = A[(A.Used == "yes") & (pd.to_numeric(A.Mapped_share, errors="coerce") < 0.5)]
    print(f"\nused cells with fewer than half of the rows mapped to genes: {len(low)}")
    if len(low):
        print(low[["Cell_id", "Signature", "Genes_mapped", "Mapped_share"]].to_string(index=False))
    print(f"\nWritten: {HERE}C6_audit.tsv")


if __name__ == "__main__":
    sys.exit(main())
