"""C8c - H1: do the genome-wide rankings of the two signatures agree more than expected by chance? (protocol 9.5; secondary)
For every pair of C8 (nicotine signature x AD-model signature, same species and tissue), on the genes of both signatures, ranked by
the combined Z (sign of the effect and strength of the evidence, as sign x -log10 p):
  Display   rank-rank hypergeometric overlap in four quadrants as in RRHO2 (up/up, down/down = same direction; up/down, down/up
            = opposite): -log10 hypergeometric p of the overlap of the top i genes of one list with the top j genes of the other,
            on a grid of thresholds inside the up- and the down-regulated side of each list. The map carries no p-value of its own
            (genes are correlated; protocol 9.5).
  Test      permutation of the nicotine group labels inside the covariate blocks (C5c: B permutations per nicotine cell, the cell
            analysed again each time). Permuted cells are combined into permuted nicotine signatures with the weights of C7; the
            AD signature stays fixed. Statistics: Spearman correlation of the two Z (two-sided), and the largest -log10 p of the
            same-direction and of the opposite-direction quadrants (one-sided each). p = (1 + permuted >= observed) / (B + 1);
            BH over the pairs of the level. This null is 'nicotine labels carry no information' with the real gene-gene
            correlation kept; with few animals the number of distinct allocations limits the smallest possible p (column
            Allocations: product over the cells of the signature).
  Reference how large the correlation is between signatures that should not agree: every nicotine x AD pair of the same species
            in different tissues (percentile of the pair's |rho| in that set), and, for orientation, AD x AD and nicotine x
            nicotine pairs (C8c_reference.tsv). Descriptive.
Run (Kaggle / server), from the repository root, after C5c:   python analysis/rodent/C8c_rrho.py   [--level 2 | --level 3]
Outputs: ~/ndad_data/rrho[_L2|_L3]/<pair>.npz (maps for C9) ; analysis/rodent/C8c_rrho[_L2|_L3].tsv and C8c_reference[...].tsv (commit)."""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C7)
LEVEL = int(sys.argv[sys.argv.index("--level") + 1]) if "--level" in sys.argv else 1
SFX = "" if LEVEL == 1 else f"_L{LEVEL}"
META = os.path.expanduser("~/ndad_data/meta" + SFX)
OUT = os.path.expanduser("~/ndad_data/rrho" + SFX)
GRID, GRID_PERM = 40, 12


def quadrants(a, b, m):
    """-log10 hypergeometric p of the overlaps, four m x m maps: UU, DD (same direction), UD, DU (opposite). a, b: Z of the shared genes."""
    n = len(a)
    ra, rb = stats.rankdata(-a, method="ordinal") - 1, stats.rankdata(-b, method="ordinal") - 1  # 0 = most up-regulated
    out = {}
    for name, (sa, sb) in {"UU": (1, 1), "DD": (-1, -1), "UD": (1, -1), "DU": (-1, 1)}.items():
        pa = ra if sa > 0 else n - 1 - ra; pb = rb if sb > 0 else n - 1 - rb  # position from the chosen end of each list
        na, nb = int((a * sa > 0).sum()), int((b * sb > 0).sum())  # genes on that side: thresholds stay inside it
        xa = np.unique(np.maximum(1, np.round(np.linspace(na / m, na, m)).astype(int))); xb = np.unique(np.maximum(1, np.round(np.linspace(nb / m, nb, m)).astype(int)))
        A = (pa[None, :] < xa[:, None]).astype(np.float32); Bm = (pb[None, :] < xb[:, None]).astype(np.float32)
        k = A @ Bm.T
        out[name] = -stats.hypergeom.logsf(k - 1, n, xa[:, None], xb[None, :]) / np.log(10)
    return out


def perm_signature(cells, sp, genes):
    """Permuted nicotine signatures (genes x B): Stouffer of the permuted z of the cells, weights sqrt(N_eff) (as C7)."""
    P = pd.read_csv(HERE + "C5c_permute_summary.tsv", sep="\t").set_index("Cell_id") if os.path.exists(HERE + "C5c_permute_summary.tsv") else None
    zs, ws, alloc = [], [], 1.0
    for r in cells.itertuples():
        f = os.path.join(C7.CELLS, r.Cell_id, "perm_z.tsv.gz")
        if not os.path.exists(f):
            return None, 0
        d = C7.load_de(r.Cell_id, sp, r.Method)
        Z = pd.read_csv(f, sep="\t", index_col=0)
        Z = Z.reindex(d.gene.values); Z.index = d.index
        zs.append(Z.reindex(genes).values); ws.append(np.sqrt(float(r.N_eff)))
        if P is not None and r.Cell_id in P.index:
            alloc *= float(P.Allocations[r.Cell_id])
    if not zs:
        return None, 0
    B = min(z.shape[1] for z in zs)
    num = np.zeros((len(genes), B)); den = np.zeros((len(genes), B))
    for z, w in zip(zs, ws):
        ok = ~np.isnan(z[:, :B])
        num += np.where(ok, z[:, :B], 0.0) * w; den += ok * w ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / np.sqrt(den), alloc


def spearman_cols(M, v):
    """Spearman correlation of every column of M with v (rows with NaN in a column are left out of that column)."""
    out = np.empty(M.shape[1])
    for j in range(M.shape[1]):
        ok = ~np.isnan(M[:, j])
        out[j] = stats.spearmanr(M[ok, j], v[ok]).statistic if ok.sum() > 10 else np.nan
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    S = pd.read_csv(HERE + f"C7_signatures{SFX}.tsv", sep="\t", dtype=str).fillna("")
    K = pd.read_csv(HERE + f"C7_cells{SFX}.tsv", sep="\t", dtype=str).fillna("")
    sig = {s.Signature: pd.read_csv(os.path.join(META, s.Signature + ".tsv.gz"), sep="\t").dropna(subset=["FDR"]).set_index("symbol").Z
           for s in S.itertuples()}
    rows = []
    for (sp, tis), g in S.groupby(["Species", "Tissue"]):
        for n in g[g.Arm == "NIC"].itertuples():
            cells = K[(K.Signature == n.Signature) & (K.Used == "yes")]
            zn = sig[n.Signature]
            ZP, alloc = perm_signature(cells, sp, list(zn.index))
            for a in g[g.Arm == "AD"].itertuples():
                za = sig[a.Signature]; genes = zn.index.intersection(za.index)
                if len(genes) < 1000:
                    continue
                x, y = zn.reindex(genes).values, za.reindex(genes).values
                pair = f"{n.Signature}__x__{a.Class}".replace("/", "-")
                rho = stats.spearmanr(x, y).statistic
                Q = quadrants(x, y, GRID)
                np.savez_compressed(os.path.join(OUT, pair + ".npz"), **Q)
                row = {"Pair": pair, "Species": sp, "Tissue": tis, "Nicotine": n.Class, "AD_class": a.Class, "k_nic": n.k, "k_ad": a.k,
                       "Genes": len(genes), "Spearman": round(float(rho), 4), **{q + "_max": round(float(v.max()), 1) for q, v in Q.items()}}
                if ZP is not None:
                    Zp = ZP[zn.index.get_indexer(genes)]
                    rp = spearman_cols(Zp, y); rp = rp[~np.isnan(rp)]
                    q0 = quadrants(x, y, GRID_PERM); c0, d0 = max(q0["UU"].max(), q0["DD"].max()), max(q0["UD"].max(), q0["DU"].max())
                    cp, dp = [], []
                    for j in range(Zp.shape[1]):
                        ok = ~np.isnan(Zp[:, j])
                        if ok.sum() < 1000:
                            continue
                        qj = quadrants(Zp[ok, j], y[ok], GRID_PERM)
                        cp.append(max(qj["UU"].max(), qj["DD"].max())); dp.append(max(qj["UD"].max(), qj["DU"].max()))
                    row.update({"n_perm": len(rp), "Allocations": float(f"{alloc:.3g}"),
                                "Perm_q025": round(float(np.quantile(rp, 0.025)), 4), "Perm_q975": round(float(np.quantile(rp, 0.975)), 4),
                                "P_perm": (1 + int((np.abs(rp) >= abs(rho)).sum())) / (len(rp) + 1),
                                "P_perm_same_direction": (1 + int((np.array(cp) >= c0).sum())) / (len(cp) + 1),
                                "P_perm_opposite": (1 + int((np.array(dp) >= d0).sum())) / (len(dp) + 1)})
                rows.append(row)
                print(f"{pair:70s} rho={rho:+.3f}  p_perm={row.get('P_perm', float('nan')):.3g}", flush=True)
    R = pd.DataFrame(rows)
    # reference: correlations between signatures that should not agree (other tissue), and inside each arm
    ref, names = [], list(sig)
    info = S.set_index("Signature")
    for i, s1 in enumerate(names):
        for s2 in names[i + 1:]:
            a, b = info.loc[s1], info.loc[s2]
            if a.Species != b.Species:
                continue
            genes = sig[s1].index.intersection(sig[s2].index)
            if len(genes) < 1000:
                continue
            if {s1, s2} and a.Arm == b.Arm and LEVEL > 1 and "AD-all" in (a.Class, b.Class):
                continue  # 'AD-all' holds the cells of the single classes
            kind = ("nicotine x AD, same tissue" if a.Tissue == b.Tissue else "nicotine x AD, other tissue") if a.Arm != b.Arm else \
                ("AD x AD" if a.Arm == "AD" else "nicotine x nicotine") + (", same tissue" if a.Tissue == b.Tissue else ", other tissue")
            ref.append({"Kind": kind, "Species": a.Species, "A": s1, "B": s2,
                        "rho": float(stats.spearmanr(sig[s1].reindex(genes).values, sig[s2].reindex(genes).values).statistic)})
    Ref = pd.DataFrame(ref)
    if len(R) and len(Ref):
        other = {sp: np.abs(x.rho.values) for sp, x in Ref[Ref.Kind == "nicotine x AD, other tissue"].groupby("Species")}
        R["Other_tissue_percentile"] = [round(100 * float((other[s] < abs(r)).mean()), 1) if s in other and len(other[s]) >= 10 else np.nan
                                        for s, r in zip(R.Species, R.Spearman)]
        Ref.assign(a=Ref.rho.abs()).groupby("Kind").agg(Pairs=("rho", "size"), Median_rho=("rho", "median"), Median_abs=("a", "median"),
                                                        Q90_abs=("a", lambda v: v.quantile(0.9)), Max_abs=("a", "max")) \
            .round(3).reset_index().to_csv(HERE + f"C8c_reference{SFX}.tsv", sep="\t", index=False)
    if len(R) and "P_perm" in R:
        ok = R.P_perm.notna()
        R.loc[ok, "FDR_perm"] = stats.false_discovery_control(R.loc[ok, "P_perm"], method="bh")
    R.to_csv(HERE + f"C8c_rrho{SFX}.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C8c_rrho{SFX}.tsv ({len(R)} pairs); permutation p < 0.05: {int((R.get('P_perm', pd.Series(dtype=float)) < 0.05).sum())}; "
          f"BH < 0.05: {int((R.get('FDR_perm', pd.Series(dtype=float)) < 0.05).sum())}")


if __name__ == "__main__":
    sys.exit(main())
