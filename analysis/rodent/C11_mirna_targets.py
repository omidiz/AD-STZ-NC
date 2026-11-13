"""C11 - miRNA layer A (protocol 9.12): which miRNAs have more experimentally supported targets in a module than expected?
The protocol asks this for shared genes, hubs and relevant modules. No shared gene or module was found (C8, C10b), so the
layer is run on the modules of the AD-model networks (C10); it gives regulatory hypotheses for the AD side only, and no miRNA
change is claimed from it (protocol: without miRNA expression data the output is a hypothesis).
Per tissue family (mouse) and module:
  Targets    DIANA-TarBase v9 pairs kept in mirna/targets_mouse_tarbase9.tsv.gz (negative regulation, confidence 1).
             Set 'all' = every pair (primary); set 'brain' = pairs supported by an experiment in brain tissue or neurons (sensitivity).
  Test       hypergeometric over-representation of a miRNA's targets in the module; universe = all genes of the family's network;
             miRNAs with at least MIN_T targets in the universe; BH over miRNAs x modules inside family and set.
  Control    experimentally supported target lists favour highly expressed genes with long 3'UTRs, and modules differ in both, so
             the plain test calls hundreds of miRNAs in some modules. The primary test therefore compares the module with genes of
             the same 'target load' (number of miRNAs of the set that target the gene; NBIN bins): the count is tested against a
             sum of hypergeometrics over the bins (exact mean and variance, normal approximation with continuity correction).
             A miRNA is called for a module at adjusted BH < 0.05 with at least MIN_K targets in the module.
  Direction  the module's direction in the AD models (eigengene t of C10) is given next to each miRNA; a miRNA that regulates a
             module would be expected to change the other way. Whether it does is a question for miRNA expression data (layer B).
Caution: the enrichment ranks miRNAs; it does not show regulation.
Run (Kaggle / server), from the repository root, after C10:   python analysis/rodent/C11_mirna_targets.py
Outputs (commit): analysis/rodent/C11_mirna_targets.tsv (called miRNA x module rows, and the ten smallest adjusted p of every module)
                  and C11_mirna_summary.tsv (one row per module and set)."""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
NET = os.path.expanduser("~/ndad_data/network")
MIN_T = 15
MIN_K = 5
NBIN = 20


def main():
    Mo = pd.read_csv(HERE + "C10_modules.tsv", sep="\t")
    T = pd.read_csv(HERE + "mirna/targets_mouse_tarbase9.tsv.gz", sep="\t")
    rows, summ = [], []
    for fam in Mo.Family.unique():
        G = pd.read_csv(os.path.join(NET, fam + "_genes.tsv.gz"), sep="\t", usecols=["gene", "module"])
        genes = pd.Index(G.gene); mods = sorted(m for m in G.module.unique() if m != 0)
        Mod = np.stack([(G.module == m).values for m in mods], axis=1).astype(np.float32)  # genes x modules
        size = Mod.sum(axis=0)
        info = Mo.set_index("Module")
        for setname, t in (("all", T), ("brain", T[T.brain == 1])):
            t = t[t.symbol.isin(genes)]
            n_t = t.groupby("mirna").size(); mirs = n_t[n_t >= MIN_T].index
            t = t[t.mirna.isin(mirs)]
            A = np.zeros((len(mirs), len(genes)), dtype=np.float32)
            A[pd.Index(mirs).get_indexer(t.mirna), genes.get_indexer(t.symbol)] = 1
            k = A @ Mod; K = A.sum(axis=1)
            P0 = stats.hypergeom.sf(k - 1, len(genes), K[:, None], size[None, :])
            fdr0 = stats.false_discovery_control(P0.ravel(), method="bh").reshape(P0.shape)
            fold0 = k / (K[:, None] * size[None, :] / len(genes))
            # the same test inside bins of target load
            load = A.sum(axis=0)
            b = pd.qcut(pd.Series(load).rank(method="first"), NBIN, labels=False).values
            Bn = np.stack([b == i for i in range(NBIN)], axis=1).astype(np.float64)  # genes x bins
            Nb = Bn.sum(axis=0); Kb = A.astype(np.float64) @ Bn; nb = Mod.astype(np.float64).T @ Bn  # miRNAs x bins, modules x bins
            fr = Kb / Nb
            E = fr @ nb.T
            V = (fr * (1 - fr)) @ (nb * (Nb - nb) / np.maximum(Nb - 1, 1)).T
            Zs = (k - E - 0.5) / np.sqrt(np.maximum(V, 1e-12))
            P = stats.norm.sf(Zs)
            fdr = stats.false_discovery_control(P.ravel(), method="bh").reshape(P.shape)
            fold = k / np.maximum(E, 1e-9)
            called = (fdr < 0.05) & (k >= MIN_K)
            for j, m in enumerate(mods):
                name = f"{fam}_M{m}"; r = info.loc[name]
                o = np.argsort(P[:, j]); sig = [i for i in o if called[i, j]]
                keep = list(dict.fromkeys(sig + list(o[:10])))
                for i in keep:
                    rows.append({"Family": fam, "Module": name, "Module_genes": int(size[j]), "AD_t": r.t_ref, "AD_associated": bool(r.AD_associated),
                                 "Preserved": bool(r.Preserved), "Set": setname, "miRNA": mirs[i], "Targets_in_module": int(k[i, j]),
                                 "Targets_in_network": int(K[i]), "Expected_adj": round(float(E[i, j]), 2), "Fold_adj": round(float(fold[i, j]), 2),
                                 "Z_adj": round(float(Zs[i, j]), 2), "P_adj": P[i, j], "FDR_adj": fdr[i, j], "Called": bool(called[i, j]),
                                 "Fold_plain": round(float(fold0[i, j]), 2), "P_plain": P0[i, j], "FDR_plain": fdr0[i, j]})
                summ.append({"Family": fam, "Module": name, "Module_genes": int(size[j]), "AD_t": r.t_ref, "AD_associated": bool(r.AD_associated),
                             "Preserved": bool(r.Preserved), "Set": setname, "miRNAs_tested": len(mirs), "miRNAs_called": len(sig),
                             "miRNAs_plain_FDR05": int((fdr0[:, j] < 0.05).sum()),
                             "Top_miRNAs": "; ".join(f"{mirs[i]} ({fold[i, j]:.1f}x, {int(k[i, j])})" for i in sig[:6])})
            print(f"{fam} [{setname}]: {len(mirs)} miRNAs x {len(mods)} modules; called: {int(called.sum())} (plain test BH < 0.05: {int((fdr0 < 0.05).sum())})", flush=True)
    R = pd.DataFrame(rows); S = pd.DataFrame(summ)
    R.to_csv(HERE + "C11_mirna_targets.tsv", sep="\t", index=False)
    S.to_csv(HERE + "C11_mirna_summary.tsv", sep="\t", index=False)
    a = S[(S.Set == "all") & S.AD_associated]
    print("\nAD-associated modules (set 'all'):")
    print(a[["Module", "Module_genes", "AD_t", "Preserved", "miRNAs_called", "miRNAs_plain_FDR05", "Top_miRNAs"]].to_string(index=False))
    print(f"\nWritten: {HERE}C11_mirna_targets.tsv ({len(R)} rows) and C11_mirna_summary.tsv")


if __name__ == "__main__":
    sys.exit(main())
