"""C13 - sensitivity analyses of the rodent arm (protocol 9.14): the signatures (C7 rules) and the nicotine x AD pairs (C8 rules)
are rebuilt with one change at a time, at levels 1-3, and the main outcomes of every pair are set next to the primary analysis.
Outcomes per pair: genes in both signatures; F1 = shared genes by the conjunction rule (max p of the two, BH < 0.05), concordant
and discordant; H1 = Spearman rho of the combined Z over all common genes (the permutation p of C8c belongs to the primary analysis
only; here rho is compared with its primary value).
Variants (9.14, rodent items):
  primary        no change (must reproduce C7 / C8)
  rnaseq-only    sequencing cells only (voom, and processed sequencing tables)        } 'RNA-seq and arrays separately'
  arrays-only    array cells only (limma-trend on log values)                         }
  exposure-7d    without nicotine cells flagged BORDER (3-6 days of exposure; decision D-26)
  tier-R1R2      without nicotine cells of evidence tier R-3 (paradigm not fully reported; protocol 4.3)
  no-batch       without cells flagged BATCH (D-27, D-28)
  adults-only    without the cells listed in sensitivity_cells.tsv (exposure before adulthood)
  no-sexconf     without cells in which sex is confounded with the group (flag SEXCONF of C5)
  no-strain      the genes listed in sensitivity_genes.tsv removed before the pair statistics (strain-dependent genes; added after
                 the F1 genes of the primary analysis were seen)
  BY             Benjamini-Yekutieli instead of BH in F1 (column F1_BY of every variant)
  leave-one-study-out   every study of a pair removed in turn, on the nicotine and on the AD side (primary cells): range of rho
                 and of F1.
Already reported elsewhere: DESeq2 instead of voom (C5b, C7 / C8 --de deseq2); axis-specific members (C8b); ICV-STZ apart from the
transgenic models (the AD classes are separate signatures at every level). Not applicable: STRING 0.4 (no protein network was built).
Run, from the repository root, after C5:   python analysis/rodent/C13_sensitivity.py
Outputs (commit): analysis/rodent/C13_sensitivity_pairs.tsv (variant x level x pair), C13_sensitivity_summary.tsv (variant x level),
                  C13_sensitivity_loso.tsv (pair x study left out) and C13_sensitivity_cells.tsv (cells dropped by each variant)."""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.argv = [a for a in sys.argv if a not in ("--level", "--de")]
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(C7)


def read_list(name, col):
    f = HERE + name
    return set(pd.read_csv(f, sep="\t", dtype=str)[col]) if os.path.exists(f) else set()


YOUNG, STRAIN = read_list("sensitivity_cells.tsv", "Cell_id"), read_list("sensitivity_genes.tsv", "symbol")
flag = lambda A, f: A.Flags.str.split(r",\s*").apply(lambda x: f in x)
VARIANTS = {  # name -> cells kept (boolean over the cell table)
    "primary": lambda A: pd.Series(True, index=A.index),
    "rnaseq-only": lambda A: A.Method != "limma-trend",
    "arrays-only": lambda A: A.Method == "limma-trend",
    "exposure-7d": lambda A: ~((A.Arm == "NIC") & flag(A, "BORDER")),
    "tier-R1R2": lambda A: ~((A.Arm == "NIC") & A.ND_tier.str.startswith("R-3")),
    "no-batch": lambda A: ~flag(A, "BATCH"),
    "adults-only": lambda A: ~A.Cell_id.isin(YOUNG),
    "no-sexconf": lambda A: ~A.Flag.str.contains("SEXCONF"),
    "no-strain": lambda A: pd.Series(True, index=A.index),
}


def signatures(A, level, excl):
    """C7 rules on the cells of A: name -> dict(Zi genes x cells, w, studies, sp, tis, arm, cls)."""
    C7.LEVEL = level
    out = {}
    for (sp, tis, arm, cls), g in C7.with_level(A).groupby(["Sp", "G_tissue", "Arm", "G_class"]):
        ok = [r.Cell_id not in excl and len(C7.load_de(r.Cell_id, sp, r.Method)) >= C7.MIN_GENES for r in g.itertuples()]
        g = g[ok]
        if not len(g):
            continue
        g = g.assign(_n=-g.N_eff.astype(float)).sort_values(["_n", "T_rank", "Tissue_code", "Cell_id"] if level > 1 else ["_n"], kind="stable")
        g = g.drop_duplicates("StudyKey")
        Zi = pd.DataFrame({r.Cell_id: C7.z_of(C7.load_de(r.Cell_id, sp, r.Method)) for r in g.itertuples()})
        out[f"{sp}__{tis}__{arm}__{cls}".replace("/", "-")] = dict(Zi=Zi, w=np.sqrt(g.N_eff.astype(float).values), studies=list(g.StudyKey),
                                                                  sp=sp, tis=tis, arm=arm, cls=cls)
    return out


def combine(s, keep=None):
    """Combined Z and p of a signature (optionally on a subset of its cells): genes present in at least half of the cells."""
    Zi, w = s["Zi"], s["w"]
    if keep is not None:
        Zi, w = Zi.iloc[:, keep], w[keep]
        Zi = Zi.dropna(how="all")
    Z, kg = C7.stouffer(Zi.values, np.tile(w, (len(Zi), 1)))
    use = kg >= max(1, int(np.ceil(Zi.shape[1] / 2)))
    return pd.DataFrame({"Z": Z[use], "P": 2 * stats.norm.sf(np.abs(Z[use]))}, index=Zi.index[use])


def pair_stats(n, a, drop=()):
    M = n.join(a, how="inner", lsuffix="_nic", rsuffix="_ad")
    M = M[~M.index.isin(drop)]
    if len(M) < 3:
        return None
    pc = np.maximum(M.P_nic, M.P_ad)
    bh, by = stats.false_discovery_control(pc, method="bh"), stats.false_discovery_control(pc, method="by")
    same = np.sign(M.Z_nic) == np.sign(M.Z_ad)
    return {"Common_genes": len(M), "F1_BH": int((bh < 0.05).sum()), "F1_concordant": int(((bh < 0.05) & same).sum()),
            "F1_discordant": int(((bh < 0.05) & ~same).sum()), "F1_BY": int((by < 0.05).sum()),
            "Spearman_Z": round(float(stats.spearmanr(M.Z_nic, M.Z_ad).statistic), 3)}


def main():
    C = C7.cell_table()
    R = pd.read_csv(HERE + "C5_summary.tsv", sep="\t", dtype=str).fillna("")
    R = R[R.Status == "done"]
    A = C.merge(R[["Cell_id", "Method", "N_eff", "Flag"]], on="Cell_id")
    A = A[A.Cell_role.str.startswith("Primary")].reset_index(drop=True)
    X = pd.read_csv(HERE + "cell_exclusions.tsv", sep="\t", dtype=str).fillna("") if os.path.exists(HERE + "cell_exclusions.tsv") else pd.DataFrame(columns=["Cell_id"])
    excl = set(X.Cell_id)
    rows, loso, dropped = [], [], []
    for v, keep in VARIANTS.items():
        k = keep(A)
        for r in A[~k].itertuples():
            dropped.append({"Variant": v, "Cell_id": r.Cell_id, "Arm": r.Arm, "Species": r.Sp, "Tissue": r.Tissue_code, "Class": r.Class, "Study": r.StudyKey,
                            "Method": r.Method, "Flags": r.Flags, "ND_tier": r.ND_tier})
        for level in (1, 2, 3):
            S = signatures(A[k], level, excl)
            comb = {name: combine(s) for name, s in S.items()}
            n_pairs = 0
            for nn, n in S.items():
                if n["arm"] != "NIC":
                    continue
                for an, a in S.items():
                    if a["arm"] != "AD" or (a["sp"], a["tis"]) != (n["sp"], n["tis"]):
                        continue
                    st = pair_stats(comb[nn], comb[an], STRAIN if v == "no-strain" else ())
                    if st is None:
                        continue
                    n_pairs += 1
                    rows.append({"Variant": v, "Level": level, "Pair": f"{nn}__x__{a['cls']}".replace("/", "-"), "Species": n["sp"], "Tissue": n["tis"],
                                 "Nicotine": n["cls"], "AD_class": a["cls"], "k_nic": len(n["studies"]), "k_ad": len(a["studies"]), **st})
                    if v != "primary":
                        continue
                    for side, s, other, name in (("nicotine", n, comb[an], nn), ("AD", a, comb[nn], an)):  # leave one study out
                        if len(s["studies"]) < 2:
                            continue
                        for j, study in enumerate(s["studies"]):
                            c = combine(s, [i for i in range(len(s["studies"])) if i != j])
                            st2 = pair_stats(c, other) if side == "nicotine" else pair_stats(other, c)
                            if st2 is not None:
                                loso.append({"Level": level, "Pair": rows[-1]["Pair"], "Side": side, "Study_left_out": study, "Cell": s["Zi"].columns[j],
                                             "k_left": len(s["studies"]) - 1, **st2, "Spearman_primary": st["Spearman_Z"], "F1_primary": st["F1_BH"]})
            print(f"{v:13s} level {level}: cells {int(k.sum()):3d}, signatures {len(S):3d}, pairs {n_pairs:3d}", flush=True)
    P = pd.DataFrame(rows)
    prim = P[P.Variant == "primary"].set_index(["Level", "Pair"])
    idx = pd.MultiIndex.from_frame(P[["Level", "Pair"]])
    for c in ("Spearman_Z", "F1_BH", "k_nic", "k_ad"):
        P[c + "_primary"] = prim[c].reindex(idx).values
    P["Changed_cells"] = (P.k_nic != P.k_nic_primary) | (P.k_ad != P.k_ad_primary)
    P.to_csv(HERE + "C13_sensitivity_pairs.tsv", sep="\t", index=False)
    L = pd.DataFrame(loso); L.to_csv(HERE + "C13_sensitivity_loso.tsv", sep="\t", index=False)
    pd.DataFrame(dropped).to_csv(HERE + "C13_sensitivity_cells.tsv", sep="\t", index=False)
    summ = []
    for (v, level), g in P.groupby(["Variant", "Level"], sort=False):
        both = g.dropna(subset=["Spearman_Z_primary"])
        summ.append({"Variant": v, "Level": level, "Pairs": len(g), "Pairs_in_primary": len(prim.xs(level, level="Level")), "Pairs_with_changed_cells": int(g.Changed_cells.sum()),
                     "Pairs_F1_10plus": int((g.F1_BH >= 10).sum()), "Max_F1_BH": int(g.F1_BH.max()), "Max_F1_BY": int(g.F1_BY.max()),
                     "Median_rho": round(float(g.Spearman_Z.median()), 3), "Min_rho": float(g.Spearman_Z.min()), "Max_rho": float(g.Spearman_Z.max()),
                     "Max_abs_change_of_rho": round(float((both.Spearman_Z - both.Spearman_Z_primary).abs().max()), 3) if len(both) else np.nan,
                     "Pairs_sign_of_rho_changed": int((np.sign(both.Spearman_Z) != np.sign(both.Spearman_Z_primary)).sum())})
    if len(L):
        for level, g in L.groupby("Level"):
            d = (g.Spearman_Z - g.Spearman_primary).abs()
            summ.append({"Variant": "leave-one-study-out", "Level": level, "Pairs": g.Pair.nunique(), "Pairs_in_primary": len(prim.xs(level, level="Level")),
                         "Pairs_with_changed_cells": g.Pair.nunique(), "Pairs_F1_10plus": int(g[g.F1_BH >= 10].Pair.nunique()), "Max_F1_BH": int(g.F1_BH.max()),
                         "Max_F1_BY": int(g.F1_BY.max()), "Median_rho": round(float(g.Spearman_Z.median()), 3), "Min_rho": float(g.Spearman_Z.min()),
                         "Max_rho": float(g.Spearman_Z.max()), "Max_abs_change_of_rho": round(float(d.max()), 3),
                         "Pairs_sign_of_rho_changed": int(g[np.sign(g.Spearman_Z) != np.sign(g.Spearman_primary)].Pair.nunique())})
    S = pd.DataFrame(summ); S.to_csv(HERE + "C13_sensitivity_summary.tsv", sep="\t", index=False)
    print("\n" + S.to_string(index=False))
    key = P[P.Pair.str.contains("rat__.*chronic__x__ICV-STZ|rat__HIP__NIC__.*__x__ICV-STZ", regex=True)]
    if len(key):
        print("\nrat nicotine x ICV-STZ pairs in every variant:")
        print(key[["Variant", "Level", "Pair", "k_nic", "k_ad", "Common_genes", "F1_BH", "Spearman_Z", "Spearman_Z_primary"]].to_string(index=False))
    print(f"\nWritten: {HERE}C13_sensitivity_pairs.tsv ({len(P)} rows), C13_sensitivity_summary.tsv, C13_sensitivity_loso.tsv ({len(L)} rows), C13_sensitivity_cells.tsv")


if __name__ == "__main__":
    sys.exit(main())
