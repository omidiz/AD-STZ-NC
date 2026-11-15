"""C11 - miRNA layer A (protocol 9.12): which miRNAs have more experimentally supported targets in a module than expected?
The protocol asks this for shared genes, hubs and relevant modules. No shared gene or module was found (C8, C10b), so the
layer is run on the modules of the AD-model networks (C10); it gives regulatory hypotheses for the AD side only, and no miRNA
change is claimed from it (protocol: without miRNA expression data the output is a hypothesis).
Per tissue family (mouse) and module:
  Targets    DIANA-TarBase v9 pairs (negative regulation, confidence 1) of the high-throughput experiments listed in
             mirna/experiments_mouse_tarbase9.tsv (AGO-CLIP and similar; each covers many miRNAs in one tissue or cell type).
  Test       inside one experiment. Universe = genes that the experiment found as a target of any miRNA and that are in the family's
             network. The module is compared with universe genes of the same 'target load' (number of miRNAs of the experiment that
             target the gene; NBIN bins): the count of a miRNA's targets in the module is tested against a sum of hypergeometrics
             over the bins (exact mean and variance, normal approximation with continuity correction). miRNAs with at least MIN_T
             targets in the universe; modules with at least MIN_M genes in the universe; BH over miRNAs x modules x experiments
             inside a family. A miRNA is called for a module at BH < 0.05 with at least MIN_K targets in the module.
  Why        (changed 2026-11-13, after the first run) the first version pooled all experiments. Its calls followed the cell type
             of the experiment: the miRNAs called for the inflammatory modules had their targets from macrophage experiments, so the
             test showed 'genes expressed in macrophages lie in the microglial module', not regulation by that miRNA. Testing a
             miRNA against the other miRNAs of the same experiment removes this; experiments with a single miRNA cannot be used.
  Support    number of experiments in which the miRNA x module is called, and whether one of them is a brain / neuron experiment.
  Direction  the module's direction in the AD models (eigengene t of C10) is given next to each miRNA; a miRNA that regulates a
             module would be expected to change the other way. Whether it does is a question for miRNA expression data (layer B).
Caution: the enrichment ranks miRNAs; it does not show regulation.
Run, from the repository root, after C10:   python analysis/rodent/C11_mirna_targets.py
   (module membership is read from ~/ndad_data/network, or from the copy kept in analysis/rodent/network/)
Outputs (commit): analysis/rodent/C11_mirna_targets.tsv (called miRNA x module x experiment rows, and the five smallest p of every
                  module and experiment), C11_mirna_calls.tsv (one row per called miRNA x module) and C11_mirna_summary.tsv (per module)."""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
NET = os.path.expanduser("~/ndad_data/network")
MIN_T, MIN_K, MIN_M, NBIN = 15, 5, 20, 10


def members(fam):
    for d in (NET, HERE + "network"):
        f = os.path.join(d, fam + "_genes.tsv.gz")
        if os.path.exists(f):
            return pd.read_csv(f, sep="\t", usecols=["gene", "module"])
    raise SystemExit(f"no module membership file for {fam}: run C10 first")


def main():
    Mo = pd.read_csv(HERE + "C10_modules.tsv", sep="\t")
    T = pd.read_csv(HERE + "mirna/targets_mouse_tarbase9_by_experiment.tsv.gz", sep="\t")
    Ex = pd.read_csv(HERE + "mirna/experiments_mouse_tarbase9.tsv", sep="\t").fillna("").set_index("exp")
    label = {e: f"{r.tissue or r.cell_type}{' / ' + r.cell_type if r.tissue and r.cell_type else ''} ({r.experimental_method}, PMID {r.article_pubmed_id})"
             for e, r in Ex.iterrows()}
    info = Mo.set_index("Module")
    rows = []
    for fam in Mo.Family.unique():
        G = members(fam)
        n_fam = 0
        for e, t in T.groupby("exp"):
            t = t[t.symbol.isin(G.gene)]
            g = G[G.gene.isin(t.symbol)]  # universe of the experiment
            genes = pd.Index(g.gene)
            n_t = t.groupby("mirna").size(); mirs = n_t[n_t >= MIN_T].index
            mods = [m for m, n in g[g.module != 0].module.value_counts().sort_index().items() if n >= MIN_M]
            if len(mirs) < 5 or not mods:
                continue
            Mod = np.stack([(g.module == m).values for m in mods], axis=1).astype(np.float64)  # genes x modules
            A_all = np.zeros((n_t.size, len(genes)))
            A_all[n_t.index.get_indexer(t.mirna), genes.get_indexer(t.symbol)] = 1
            load = A_all.sum(axis=0)  # target load over all miRNAs of the experiment
            A = A_all[n_t.index.get_indexer(mirs)]
            b = pd.qcut(pd.Series(load).rank(method="first"), NBIN, labels=False).values
            Bn = np.stack([b == i for i in range(NBIN)], axis=1).astype(np.float64)
            Nb = Bn.sum(axis=0); Kb = A @ Bn; nb = Mod.T @ Bn
            k = A @ Mod; fr = Kb / Nb
            E = fr @ nb.T
            V = (fr * (1 - fr)) @ (nb * (Nb - nb) / np.maximum(Nb - 1, 1)).T
            Z = (k - E - 0.5) / np.sqrt(np.maximum(V, 1e-12))
            P = stats.norm.sf(Z)
            for i, mir in enumerate(mirs):
                for j, m in enumerate(mods):
                    rows.append((fam, f"{fam}_M{m}", e, mir, int(Mod[:, j].sum()), len(genes), int(k[i, j]), int(A[i].sum()),
                                 round(float(E[i, j]), 2), round(float(k[i, j] / max(E[i, j], 1e-9)), 2), round(float(Z[i, j]), 2), P[i, j]))
            n_fam += P.size
            print(f"{fam} {e} {label[e]}: universe {len(genes)} genes, {len(mirs)} miRNAs x {len(mods)} modules", flush=True)
    R = pd.DataFrame(rows, columns=["Family", "Module", "Exp", "miRNA", "Module_genes_in_universe", "Universe", "Targets_in_module", "Targets_in_universe",
                                    "Expected", "Fold", "Z", "P"])
    R["FDR"] = R.groupby("Family").P.transform(lambda p: stats.false_discovery_control(p, method="bh"))
    R["Called"] = (R.FDR < 0.05) & (R.Targets_in_module >= MIN_K)
    R["Experiment"] = R.Exp.map(label); R["Brain_experiment"] = R.Exp.map(Ex.brain).astype(bool)
    for c in ("t_ref", "AD_associated", "Preserved", "Genes"):
        R[c] = R.Module.map(info[c])
    R = R.rename(columns={"t_ref": "AD_t", "Genes": "Module_genes"})
    R["AD_associated"] = R.AD_associated.astype(bool); R["Preserved"] = R.Preserved.astype(bool)
    n_tests = R.groupby("Family").size().to_dict()
    # one row per miRNA x module with a call: in how many experiments it was tested, nominal (p < 0.05) and called
    C = R.groupby(["Family", "Module", "miRNA"]).agg(
        AD_t=("AD_t", "first"), AD_associated=("AD_associated", "first"), Preserved=("Preserved", "first"), Module_genes=("Module_genes", "first"),
        Tested_in=("Exp", "size"), Nominal_in=("P", lambda p: int((p < 0.05).sum())), Called_in=("Called", "sum"),
        Called_brain=("Called", lambda c: bool((c & R.loc[c.index, "Brain_experiment"]).any())),
        Best_fold=("Fold", lambda f: float(f[R.loc[f.index, "P"].idxmin()])), Best_targets=("Targets_in_module", lambda x: int(x[R.loc[x.index, "P"].idxmin()])),
        Min_FDR=("FDR", "min"),
        Experiments_called=("Exp", lambda x: "; ".join(label[e] for e, c in zip(x, R.loc[x.index, "Called"]) if c))).reset_index()
    C = C[C.Called_in > 0].sort_values(["Family", "Module", "Called_in", "Min_FDR"], ascending=[True, True, False, True])
    S = []
    for mod, r in info.iterrows():
        c = C[C.Module == mod]; t = R[R.Module == mod]
        S.append({"Family": r.Family, "Module": mod, "Module_genes": r.Genes, "AD_t": r.t_ref, "AD_associated": bool(r.AD_associated), "Preserved": bool(r.Preserved),
                  "Experiments_tested": t.Exp.nunique(), "miRNAs_tested": t.miRNA.nunique(), "miRNAs_called": len(c), "Called_in_2plus": int((c.Called_in >= 2).sum()),
                  "Called_brain": int(c.Called_brain.sum()),
                  "Top_miRNAs": "; ".join(f"{x.miRNA} ({x.Best_fold:.1f}x, {x.Best_targets}; {x.Called_in}/{x.Tested_in}{' B' if x.Called_brain else ''})" for x in c.head(6).itertuples())})
    S = pd.DataFrame(S)
    keep = R.Called | (R.groupby(["Module", "Exp"]).P.rank(method="first") <= 5)
    R[keep].sort_values(["Family", "Module", "P"]).to_csv(HERE + "C11_mirna_targets.tsv", sep="\t", index=False)
    C.to_csv(HERE + "C11_mirna_calls.tsv", sep="\t", index=False)
    S.to_csv(HERE + "C11_mirna_summary.tsv", sep="\t", index=False)
    print(f"\ntests per family: {n_tests}; called rows: {int(R.Called.sum())}; miRNA x module calls: {len(C)}; in 2+ experiments: {int((C.Called_in >= 2).sum())}; "
          f"in a brain experiment: {int(C.Called_brain.sum())}")
    print("\nAD-associated modules (label: fold, targets; experiments called / tested; B = called in a brain experiment):")
    print(S[S.AD_associated][["Module", "Module_genes", "AD_t", "Preserved", "miRNAs_called", "Called_in_2plus", "Called_brain", "Top_miRNAs"]].to_string(index=False))
    print(f"\nWritten: {HERE}C11_mirna_targets.tsv, C11_mirna_calls.tsv and C11_mirna_summary.tsv")


if __name__ == "__main__":
    sys.exit(main())
