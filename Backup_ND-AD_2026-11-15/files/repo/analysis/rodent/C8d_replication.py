"""C8d - replication test of the one H1 result of the first complete run (2026-11-11): in the rat, the chronic-nicotine signature
agrees in direction with the ICV-STZ signature (hippocampus, level 1: rho = +0.23, permutation p = 0.010; whole brain, level 3:
rho = +0.32, p = 0.005, BH = 0.045). That result came from secondary and partly post-hoc analyses and from few animals on the
ICV-STZ side, so it is tested in data that had no part in it.

Fixed on 2026-11-12, before any replication cell was quantified or analysed (this file and replication_cells.tsv were committed
before the FASTQ runs of these cells):
  Data       the nicotine cells of replication_cells.tsv: rat hippocampus, nicotine v its own control; not used in any signature.
  Reference  the rat hippocampus ICV-STZ signature of level 1 as it is (rat__HIP__AD__ICV-STZ); nothing in it is changed.
  Statistic  Spearman correlation of the cell's gene-level z (C5) with the combined Z of the reference, over the genes of both.
  Test       one-sided, for a positive correlation (the direction of the discovery): Monte-Carlo permutation of the nicotine
             labels inside the covariate blocks (C5c, B from replication_cells.tsv); p = (1 + permuted rho >= observed) / (B + 1).
  Outcome    'replicated' when the combined replication signature (Stouffer of the replication cells, weights sqrt(N_eff)) has
             rho > 0 with p < 0.05. Each cell is reported too. With one replication cell the combined result is that cell.
             Anything else is reported as 'not replicated'. No other statistic, gene set or tissue decides the outcome.
  Limits     the replication animals carry another background (HIV-1 transgenic; D-galactose): a difference from the discovery
             cell may come from that background; cells from the laboratory of the discovery cell are not fully independent.
Also reported, descriptive: the same correlation with the rat hippocampus AD-model signatures of the other classes.
Run (Kaggle / server), from the repository root, after C5c and C7:   python analysis/rodent/C8d_replication.py
Output: analysis/rodent/C8d_replication.tsv (commit)."""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
sys.argv = [a for a in sys.argv if a != "--level"]; spec.loader.exec_module(C7)
META = os.path.expanduser("~/ndad_data/meta")
REF, SP = "rat__HIP__AD__ICV-STZ", "rat"


def main():
    RC = pd.read_csv(HERE + "replication_cells.tsv", sep="\t", dtype=str).fillna("")
    R5 = pd.read_csv(HERE + "C5_summary.tsv", sep="\t", dtype=str).fillna("").set_index("Cell_id")
    S = pd.read_csv(HERE + "C7_signatures.tsv", sep="\t", dtype=str).fillna("")
    refs = {s.Signature: pd.read_csv(os.path.join(META, s.Signature + ".tsv.gz"), sep="\t").dropna(subset=["FDR"]).set_index("symbol").Z
            for s in S[(S.Species == SP) & (S.Tissue == "HIP") & (S.Arm == "AD")].itertuples()}
    if REF not in refs:
        print("reference signature", REF, "not found"); return 1
    cells = [c for c in RC.Cell_id if c in R5.index and R5.Status[c] == "done" and os.path.exists(os.path.join(C7.CELLS, c, "perm_z.tsv.gz"))]
    print("replication cells ready:", cells, "| not ready:", [c for c in RC.Cell_id if c not in cells])
    if not cells:
        pd.DataFrame().to_csv(HERE + "C8d_replication.tsv", sep="\t", index=False); return 0
    Z, ZP, W = {}, {}, {}
    for c in cells:
        d = C7.load_de(c, SP, R5.Method[c])
        Z[c] = C7.z_of(d)
        P = pd.read_csv(os.path.join(C7.CELLS, c, "perm_z.tsv.gz"), sep="\t", index_col=0).reindex(d.gene.values); P.index = d.index
        ZP[c] = P; W[c] = np.sqrt(float(R5.N_eff[c]))
    units = [(c, [c]) for c in cells] + ([("combined", cells)] if len(cells) > 1 else [])
    rows = []
    for name, cs in units:
        genes = sorted(set().union(*[Z[c].index for c in cs]))
        B = min(ZP[c].shape[1] for c in cs)
        w = np.array([W[c] for c in cs])
        z, _ = C7.stouffer(pd.DataFrame({c: Z[c] for c in cs}).reindex(genes).values, np.tile(w, (len(genes), 1)))
        num = np.zeros((len(genes), B)); den = np.zeros((len(genes), B))
        for c in cs:
            x = ZP[c].reindex(genes).values[:, :B]; ok = ~np.isnan(x)
            num += np.where(ok, x, 0.0) * W[c]; den += ok * W[c] ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            zp = num / np.sqrt(den)
        z = pd.Series(z, index=genes)
        for ref, zr in refs.items():
            g = z.dropna().index.intersection(zr.index); i = pd.Index(genes).get_indexer(g)
            rho = stats.spearmanr(z.reindex(g).values, zr.reindex(g).values).statistic
            rp = np.array([stats.spearmanr(zp[i, j][~np.isnan(zp[i, j])], zr.reindex(g).values[~np.isnan(zp[i, j])]).statistic for j in range(B)])
            p1 = (1 + int((rp >= rho).sum())) / (B + 1)
            rows.append({"Unit": name, "Cells": ";".join(cs), "n": ";".join(f"{R5.n_control[c]}v{R5.n_case[c]}" for c in cs), "Reference": ref,
                         "Role": "pre-specified test" if ref == REF else "descriptive", "Genes": len(g), "Spearman": round(float(rho), 4),
                         "Perm_q025": round(float(np.quantile(rp, 0.025)), 4), "Perm_q975": round(float(np.quantile(rp, 0.975)), 4), "B": B,
                         "P_one_sided": p1, "P_two_sided": (1 + int((np.abs(rp) >= abs(rho)).sum())) / (B + 1)})
            print(f"{name:24s} x {ref:28s} rho={rho:+.3f}  one-sided p={p1:.4f}", flush=True)
    R = pd.DataFrame(rows)
    last = R[(R.Unit == units[-1][0]) & (R.Reference == REF)].iloc[0]
    R["Outcome"] = ""
    R.loc[(R.Unit == units[-1][0]) & (R.Reference == REF), "Outcome"] = "replicated" if last.Spearman > 0 and last.P_one_sided < 0.05 else "not replicated"
    R.to_csv(HERE + "C8d_replication.tsv", sep="\t", index=False)
    print(f"\nOutcome ({units[-1][0]} x {REF}): {R.Outcome[R.Outcome != ''].iloc[0]}\nWritten: {HERE}C8d_replication.tsv")


if __name__ == "__main__":
    sys.exit(main())
