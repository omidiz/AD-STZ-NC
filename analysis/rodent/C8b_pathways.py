"""C8b - pathways: F2 (five biological axes, confirmatory) and all other gene sets (exploratory); protocol 9.4.
Input: the camera test of every cell (C5: competitive test in the cell's own model, inter-gene correlation estimated) and the
cells of every signature (C7_cells.tsv: the same cells and weights as the gene-level signatures).
  Per signature and gene set: z of each study = sign(direction) x qnorm(1 - p/2); weighted Z (Stouffer, weights sqrt(N_eff));
      two-sided p; a set counts in a study when >= 10 of its genes are in the table; it is kept when present in >= half of the studies.
  Per pair (nicotine paradigm x AD model class, same species and tissue code, as in C8):
      conjunction p = max(p nicotine, p AD); direction pattern from the two signs.
      F2, the five axes (collection AXIS): Holm over axes x pairs (primary; all pairs of the run) and Holm inside the pair.
          Sensitivity: the same on the axis-specific members (AXIS_SP).
      Exploratory (KEGG, HALLMARK): BH over the sets of the collection inside the pair.
      Descriptive: Spearman correlation of the two signatures' set-level Z over all KEGG and hallmark sets.
Run (Kaggle / server), from the repository root, after C7:   python analysis/rodent/C8b_pathways.py   [--level 2 | --level 3]
  --level uses the level-2 / level-3 signatures of C7; every output name then ends in _L2 / _L3. Holm is taken inside the level.
Outputs: ~/ndad_data/pathways/<signature>.tsv.gz (all sets) and, to commit:
  C8b_F2_axes.tsv            pair x axis: the F2 result
  C8b_axes_signatures.tsv    signature x axis (descriptive)
  C8b_pathway_pairs.tsv      pair: sets tested, sets at conjunction FDR < 0.05 per collection, set-level Spearman
  C8b_pathway_hits.tsv       pair x set: sets at conjunction FDR < 0.05 and the ten smallest conjunction p per collection
  C8b_pathway_signatures.tsv signature x set: the fifteen smallest p per collection, with BH-FDR"""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C7)
LEVEL = int(sys.argv[sys.argv.index("--level") + 1]) if "--level" in sys.argv else 1  # 2, 3: secondary levels of C7
SFX = "" if LEVEL == 1 else f"_L{LEVEL}"
OUT = os.path.expanduser("~/ndad_data/pathways" + SFX)
MIN_SET = 10


def holm(p):
    """Holm step-down adjusted p-values."""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    adj = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * p[o]))
    out = np.empty(n); out[o] = adj
    return out


def set_table(sp):
    T = pd.read_csv(HERE + f"genesets/sets_{sp}.tsv.gz", sep="\t", dtype=str)
    return T.drop_duplicates("set_id").set_index("set_id")[["collection", "name"]]


def signature_sets(name, cells, sp):
    """Combined set-level Z of one signature from the camera tables of its cells."""
    Z, N = {}, {}
    for r in cells.itertuples():
        f = os.path.join(C7.CELLS, r.Cell_id, "camera.tsv.gz")
        if not os.path.exists(f):
            continue
        c = pd.read_csv(f, sep="\t").set_index("set_id")
        c = c[c.NGenes >= MIN_SET]
        Z[r.Cell_id] = pd.Series(np.where(c.Direction == "Up", 1, -1) * stats.norm.isf(c.P.clip(lower=1e-300) / 2), index=c.index)
        N[r.Cell_id] = c.NGenes
    if not Z:
        return None
    cols = list(Z)
    Zi = pd.DataFrame(Z)
    w = np.sqrt(cells.set_index("Cell_id").N_eff.astype(float).reindex(cols).values)
    z, kg = C7.stouffer(Zi.values, np.tile(w, (len(Zi), 1)))
    T = pd.DataFrame({"set_id": Zi.index, "Z": z, "P": 2 * stats.norm.sf(np.abs(z)), "k_set": kg, "k": len(cols),
                      "Genes": pd.DataFrame(N).reindex(Zi.index).median(axis=1).values})
    T = T[T.k_set >= max(1, int(np.ceil(len(cols) / 2)))]
    T = T.join(set_table(sp), on="set_id")
    T["FDR"] = T.groupby("collection").P.transform(lambda p: stats.false_discovery_control(p, method="bh"))
    return T.sort_values(["collection", "P"])


def main():
    os.makedirs(OUT, exist_ok=True)
    K = pd.read_csv(HERE + f"C7_cells{SFX}.tsv", sep="\t", dtype=str).fillna("")
    S = pd.read_csv(HERE + f"C7_signatures{SFX}.tsv", sep="\t", dtype=str).fillna("")
    sig, top, axs = {}, [], []
    for s in S.itertuples():
        T = signature_sets(s.Signature, K[(K.Signature == s.Signature) & (K.Used == "yes")], s.Species)
        if T is None:
            print(f"{s.Signature:45s} no camera table", flush=True); continue
        T.to_csv(os.path.join(OUT, s.Signature + ".tsv.gz"), sep="\t", index=False, compression="gzip")
        sig[s.Signature] = T
        for col, g in T[T.collection.isin(["KEGG", "HALLMARK"])].groupby("collection"):
            top.append(g.head(15).assign(Signature=s.Signature, Arm=s.Arm, k_sig=s.k))
        axs.append(T[T.collection == "AXIS"].assign(Signature=s.Signature, Arm=s.Arm, k_sig=s.k))
        a = T[T.collection == "AXIS"]
        print(f"{s.Signature:45s} sets={len(T):4d}  axes p<0.05: {int((a.P < 0.05).sum())}  KEGG+hallmark FDR<0.05: "
              f"{int((T[T.collection.isin(['KEGG', 'HALLMARK'])].FDR < 0.05).sum())}", flush=True)
    cols = ["Signature", "Arm", "k_sig", "collection", "set_id", "name", "Z", "P", "FDR", "k_set", "Genes"]
    if top:
        pd.concat(top)[cols].round({"Z": 3}).to_csv(HERE + f"C8b_pathway_signatures{SFX}.tsv", sep="\t", index=False)
        pd.concat(axs)[cols].round({"Z": 3}).to_csv(HERE + f"C8b_axes_signatures{SFX}.tsv", sep="\t", index=False)
    f2, pairs, hits = [], [], []
    for (sp, tis), g in S.groupby(["Species", "Tissue"]):
        for n in g[g.Arm == "NIC"].itertuples():
            for a in g[g.Arm == "AD"].itertuples():
                if n.Signature not in sig or a.Signature not in sig:
                    continue
                M = sig[n.Signature].merge(sig[a.Signature][["set_id", "Z", "P", "k_set"]], on="set_id", suffixes=("_nic", "_ad"))
                if not len(M):
                    continue
                pair = f"{n.Signature}__x__{a.Class}".replace("/", "-")
                M["P_conj"] = np.maximum(M.P_nic, M.P_ad)
                M["Pattern"] = np.where(M.Z_nic > 0, "up", "down") + "/" + np.where(M.Z_ad > 0, "up", "down")
                M["Concordant"] = np.sign(M.Z_nic) == np.sign(M.Z_ad)
                M["FDR_conj"] = M.groupby("collection").P_conj.transform(lambda p: stats.false_discovery_control(p, method="bh"))
                base = {"Pair": pair, "Species": sp, "Tissue": tis, "Nicotine": n.Class, "AD_class": a.Class, "k_nic": n.k, "k_ad": a.k}
                A = M[M.collection == "AXIS"]; B = M[M.collection == "AXIS_SP"].assign(ax=lambda d: d.set_id.str.replace("AXISSP_", "AXIS_"))
                for r in A.itertuples():
                    b = B[B.ax == r.set_id]
                    f2.append({**base, "Axis": r.name, "set_id": r.set_id, "Genes": r.Genes, "Z_nic": r.Z_nic, "P_nic": r.P_nic, "Z_ad": r.Z_ad,
                               "P_ad": r.P_ad, "P_conj": r.P_conj, "Pattern": r.Pattern,
                               "P_conj_specific": float(b.P_conj.iloc[0]) if len(b) else np.nan,
                               "Pattern_specific": b.Pattern.iloc[0] if len(b) else ""})
                E = M[M.collection.isin(["KEGG", "HALLMARK"])]
                rho = stats.spearmanr(E.Z_nic, E.Z_ad).statistic if len(E) > 5 else np.nan
                row = {**base, "Sets": len(E), "Spearman_setZ": round(float(rho), 3)}
                for col, e in E.groupby("collection"):
                    h = e[e.FDR_conj < 0.05]
                    row.update({f"{col}_sets": len(e), f"{col}_FDR05": len(h), f"{col}_FDR05_concordant": int(h.Concordant.sum()),
                                f"{col}_FDR05_discordant": int((~h.Concordant).sum())})
                    keep = pd.concat([h, e.sort_values("P_conj").head(10)]).drop_duplicates("set_id")
                    hits.append(keep.assign(Pair=pair)[["Pair", "collection", "set_id", "name", "Genes", "Z_nic", "P_nic", "Z_ad", "P_ad",
                                                         "P_conj", "FDR_conj", "Pattern"]])
                pairs.append(row)
                print(f"{pair:68s} axes min p_conj={A.P_conj.min():.3g}  sets FDR<0.05: {int((E.FDR_conj < 0.05).sum()):3d}  rho={rho:.3f}", flush=True)
    F = pd.DataFrame(f2)
    if len(F):
        F["Holm_pair"] = F.groupby("Pair").P_conj.transform(holm)
        F["Holm_all"] = holm(F.P_conj)  # F2: axes x pairs (protocol 9.4)
        ok = F.P_conj_specific.notna()
        F.loc[ok, "Holm_all_specific"] = holm(F.loc[ok, "P_conj_specific"])
        F["F2"] = np.where(F.Holm_all < 0.05, "yes", "")
        F.round({"Z_nic": 3, "Z_ad": 3}).to_csv(HERE + f"C8b_F2_axes{SFX}.tsv", sep="\t", index=False)
        pd.DataFrame(pairs).to_csv(HERE + f"C8b_pathway_pairs{SFX}.tsv", sep="\t", index=False)
        pd.concat(hits).round({"Z_nic": 3, "Z_ad": 3}).sort_values(["Pair", "collection", "P_conj"]).to_csv(HERE + f"C8b_pathway_hits{SFX}.tsv", sep="\t", index=False)
        print(f"\nF2: {len(F)} axis x pair tests in {F.Pair.nunique()} pairs; Holm (all) < 0.05: {int((F.Holm_all < 0.05).sum())}; "
              f"Holm inside the pair < 0.05: {int((F.Holm_pair < 0.05).sum())}; nominal p_conj < 0.05: {int((F.P_conj < 0.05).sum())}")
    print(f"Written: {HERE}C8b_F2_axes.tsv, C8b_axes_signatures.tsv, C8b_pathway_pairs.tsv, C8b_pathway_hits.tsv, C8b_pathway_signatures.tsv")


if __name__ == "__main__":
    sys.exit(main())
