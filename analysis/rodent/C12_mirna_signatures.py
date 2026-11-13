"""C12 - miRNA layer B (protocol 9.12): miRNA expression signatures, and their link to the nicotine x AD question.
Input: the differential-expression tables of C5 for the inventory cells with role 'miRNA stream' (cells of C4a / C4b / C4f).
  Names      miRNA names changed between miRBase releases and the studies use different ones. Every row name is mapped to its miRBase
             accession through the names of releases 22.1, 21, 20 and the current one (mirna/mature_names_mirbase.tsv.gz) and shown
             under the name of release 22.1, which the target table of layer A uses. A name found in no release: the single existing
             arm (-5p / -3p) of a name without arm, else the name without its arm. Names that fit no rule (precursor names, both
             arms possible) are dropped; the mapped share is reported per cell. Two rows of one miRNA: the higher mean expression.
  Signatures as C7: one cell per study (largest N_eff), one-sided z per miRNA, Stouffer with weights sqrt(N_eff), miRNAs present in
             at least half of the cells, BH. Three levels: 1 = tissue x class; 2 = tissue family x group; 3 = whole brain x group
             (nicotine: chronic / withdrawal; AD: each class and 'AD-all'), with the families and groups of C7.
  Cell check a cell with more than 30 % of its miRNAs at BH < 0.05 on at most 4 animals per group is flagged MANY_DE (kept).
  A  Nicotine x AD: pairs of one species and tissue at each level. The miRNA data of the two arms share no tissue at levels 1 and 2
     (nicotine: habenula, interpeduncular nucleus, striatum; AD models: hippocampus, cortex), so pairs exist at level 3 only and
     are exploratory. Per pair: common miRNAs, Spearman rho of the combined Z, shared miRNAs by the conjunction rule of C8
     (max p of the two, BH), by direction.
  B  Link to layer A (C11): for every miRNA called for an AD-associated module, its combined Z in the family's 'AD-all' miRNA
     signature of level 2 and in the nicotine signatures of level 3. 'Supported' = the miRNA changes in the AD models (BH < 0.05)
     in the direction opposite to the module. This is the test that layer A could not make.
Run, from the repository root, after C5 and C11:   python analysis/rodent/C12_mirna_signatures.py
Outputs (commit): analysis/rodent/C12_mirna_cells.tsv, C12_mirna_signatures.tsv, C12_mirna_meta.tsv.gz (every miRNA of every
                  signature), C12_mirna_pairs.tsv, C12_mirna_shared.tsv and C12_mirna_module_link.tsv."""
import importlib.util, os, re, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.argv = [a for a in sys.argv if a not in ("--level", "--de")]
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(C7)
CELLS = C7.CELLS
NAMES = pd.read_csv(HERE + "mirna/mature_names_mirbase.tsv.gz", sep="\t")  # rows in the order of preference of the releases
ACC = {sp: dict(zip(g.name[::-1], g.accession[::-1])) for sp, g in NAMES.groupby("species")}  # name -> accession; the preferred release wins
SHOW = {sp: dict(zip(g.accession[::-1], g.name[::-1])) for sp, g in NAMES.groupby("species")}  # accession -> name of release 22.1 when it has one


def canon(name, pre):
    """Name of miRBase release 22.1 for an author name (through the miRBase accession), or None."""
    acc = ACC[pre]
    for n in str(name).strip().split("/"):  # array labels can list several names
        n = re.sub(r"^(mmt|mmu|rno)-", pre + "-", n)
        if not n.startswith(pre + "-"):
            continue
        hit = acc.get(n)
        if hit is None:
            arms = {acc[n + a] for a in ("-5p", "-3p") if n + a in acc}
            short = re.sub(r"-[35]p$", "", n)
            hit = arms.pop() if len(arms) == 1 else acc.get(short) if short != n else None
        if hit is not None:
            return SHOW[pre][hit]
    return None


def load(cid, sp):
    f = os.path.join(CELLS, cid, "de.tsv.gz")
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f, sep="\t")
    rows = len(d)
    d["miRNA"] = [canon(x, "mmu" if sp == "mouse" else "rno") for x in d.gene]
    d = d.dropna(subset=["miRNA"]).sort_values("AveExpr", ascending=False).drop_duplicates("miRNA").set_index("miRNA")
    d.attrs["rows"] = rows
    return d


def grouping(A, level):
    """As C7.with_level, with the nicotine tissues of the miRNA data (habenula, interpeduncular nucleus) left to level 3."""
    C7.LEVEL = level
    return C7.with_level(A)


def main():
    C = C7.cell_table()
    R = pd.read_csv(HERE + "C5_summary.tsv", sep="\t", dtype=str).fillna("")
    R = R[R.Status == "done"]
    A = C[C.Cell_role == "miRNA stream"].drop(columns=["n_control", "n_case"]) \
        .merge(R[["Cell_id", "Method", "n_control", "n_case", "N_eff", "Genes_tested", "FDR05", "pi0"]], on="Cell_id")  # sample numbers as analysed
    D = {r.Cell_id: load(r.Cell_id, r.Sp) for r in A.itertuples()}
    A = A[[D[c] is not None for c in A.Cell_id]].copy()
    A["Rows"] = [D[c].attrs["rows"] for c in A.Cell_id]; A["Mapped"] = [len(D[c]) for c in A.Cell_id]
    A["DE_share"] = (A.FDR05.astype(float) / A.Genes_tested.astype(float)).round(3)
    A["Flag_mirna"] = np.where((A.DE_share > 0.3) & (A[["n_control", "n_case"]].astype(float).max(axis=1) <= 4), "MANY_DE", "")
    missing = C[(C.Cell_role == "miRNA stream") & ~C.Cell_id.isin(A.Cell_id)]
    print(f"miRNA cells with DE: {len(A)} (nicotine {int((A.Arm == 'NIC').sum())}, AD {int((A.Arm == 'AD').sum())}); "
          f"without data: {len(missing)} ({', '.join(missing.Cell_id)})", flush=True)
    sigs, cellrows, meta = [], [], []
    for level in (1, 2, 3):
        G = grouping(A, level)
        for (sp, tis, arm, cls), g in G.groupby(["Sp", "G_tissue", "Arm", "G_class"]):
            name = f"{sp}__{tis}__{arm}__{cls}".replace("/", "-")
            g = g.assign(_n=-g.N_eff.astype(float)).sort_values(["_n", "T_rank", "Tissue_code", "Cell_id"])
            use = g.drop_duplicates("StudyKey")
            for r in g.itertuples():
                cellrows.append({"Level": level, "Signature": name, "Cell_id": r.Cell_id, "Tissue_code": r.Tissue_code, "Class": r.Class, "Study": r.StudyKey,
                                 "Method": r.Method, "n_control": r.n_control, "n_case": r.n_case, "N_eff": r.N_eff, "Rows": r.Rows, "Mapped": r.Mapped,
                                 "FDR05_cell": r.FDR05, "DE_share": r.DE_share, "Flag": r.Flag_mirna,
                                 "Used": "yes" if r.Cell_id in set(use.Cell_id) else "no (second cell of the same study)"})
            cols = list(use.Cell_id)
            mirs = sorted(set().union(*[D[c].index for c in cols]))
            Zi = pd.DataFrame({c: C7.z_of(D[c]) for c in cols}).reindex(mirs)
            w = np.sqrt(use.N_eff.astype(float).values)
            Z, kg = C7.stouffer(Zi.values, np.tile(w, (len(mirs), 1)))
            p = 2 * stats.norm.sf(np.abs(Z)); k = len(cols)
            ok = kg >= max(1, int(np.ceil(k / 2)))
            fdr = np.full(len(mirs), np.nan); fdr[ok] = stats.false_discovery_control(p[ok], method="bh")
            meta.append(pd.DataFrame({"Level": level, "Signature": name, "miRNA": mirs, "Z": np.round(Z, 4), "P": p, "FDR": fdr, "k_mirna": kg})[ok])
            sigs.append({"Level": level, "Signature": name, "Species": sp, "Tissue": tis, "Arm": arm, "Class": cls, "k": k,
                         "k_label": "single-study" if k == 1 else "cautious (k=2)" if k == 2 else "k>=3", "Cells": ";".join(cols),
                         "N_eff_total": round(float(use.N_eff.astype(float).sum()), 1), "miRNAs": int(ok.sum()), "FDR05": int(np.nansum(fdr < 0.05)),
                         "FDR05_up": int(np.nansum((fdr < 0.05) & (Z > 0))), "FDR05_down": int(np.nansum((fdr < 0.05) & (Z < 0))),
                         "Top": "; ".join(f"{m} ({z:+.1f})" for m, z, q in sorted(zip(mirs, Z, fdr), key=lambda x: -abs(x[1]))[:6] if q < 0.05)})
            print(f"L{level} {name:42s} k={k:2d} miRNAs={int(ok.sum()):5d} FDR<0.05: {sigs[-1]['FDR05']}", flush=True)
    S = pd.DataFrame(sigs); M = pd.concat(meta, ignore_index=True); K = pd.DataFrame(cellrows)
    K.to_csv(HERE + "C12_mirna_cells.tsv", sep="\t", index=False)
    S.to_csv(HERE + "C12_mirna_signatures.tsv", sep="\t", index=False)
    M.to_csv(HERE + "C12_mirna_meta.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    sig = {(l, s): g.set_index("miRNA") for (l, s), g in M.groupby(["Level", "Signature"])}

    # A: nicotine x AD pairs of one species, tissue and level
    pairs, shared = [], []
    for (level, sp, tis), g in S.groupby(["Level", "Species", "Tissue"]):
        for n in g[g.Arm == "NIC"].itertuples():
            for a in g[g.Arm == "AD"].itertuples():
                x, y = sig[(level, n.Signature)], sig[(level, a.Signature)]
                common = x.index.intersection(y.index)
                if len(common) < 50:
                    continue
                rho, p = stats.spearmanr(x.Z[common], y.Z[common])
                pc = np.maximum(x.P[common], y.P[common])
                q = stats.false_discovery_control(pc, method="bh")
                same = np.sign(x.Z[common]) == np.sign(y.Z[common])
                hit = q < 0.05
                pairs.append({"Level": level, "Nicotine": n.Signature, "k_nic": n.k, "AD": a.Signature, "k_ad": a.k, "Common_miRNAs": len(common),
                              "Spearman_rho": round(float(rho), 3), "P_rho": p, "Nic_FDR05": int((x.FDR[common] < 0.05).sum()),
                              "AD_FDR05": int((y.FDR[common] < 0.05).sum()), "Shared_same": int((hit & same).sum()), "Shared_opposite": int((hit & ~same).sum())})
                for m in common[hit]:
                    shared.append({"Level": level, "Nicotine": n.Signature, "AD": a.Signature, "miRNA": m, "Z_nic": x.Z[m], "Z_ad": y.Z[m],
                                   "FDR_conj": q[list(common).index(m)], "Direction": "same" if np.sign(x.Z[m]) == np.sign(y.Z[m]) else "opposite"})
    P = pd.DataFrame(pairs)
    if len(P):
        P["FDR_rho"] = stats.false_discovery_control(P.P_rho, method="bh")
    P.to_csv(HERE + "C12_mirna_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(shared, columns=["Level", "Nicotine", "AD", "miRNA", "Z_nic", "Z_ad", "FDR_conj", "Direction"]).to_csv(HERE + "C12_mirna_shared.tsv", sep="\t", index=False)
    print(f"\nnicotine x AD miRNA pairs: {len(P)}; with shared miRNAs: {int(((P.Shared_same + P.Shared_opposite) > 0).sum()) if len(P) else 0}", flush=True)

    # B: the miRNAs that layer A called for AD-associated modules, in the miRNA signatures
    link = []
    if os.path.exists(HERE + "C11_mirna_calls.tsv"):
        L = pd.read_csv(HERE + "C11_mirna_calls.tsv", sep="\t")
        L = L[L.AD_associated.astype(str).str.upper() == "TRUE"]
        nic3 = {s: sig[(3, s)] for s in S[(S.Level == 3) & (S.Arm == "NIC") & (S.Species == "mouse")].Signature}
        for r in L.itertuples():
            ad = sig.get((2, f"mouse__{r.Family}__AD__AD-all"))
            row = {"Family": r.Family, "Module": r.Module, "AD_t_module": r.AD_t, "Preserved": r.Preserved, "miRNA": r.miRNA, "Called_in": r.Called_in,
                   "Called_brain": r.Called_brain, "Best_fold": r.Best_fold}
            if ad is not None and r.miRNA in ad.index:
                z, q = float(ad.Z[r.miRNA]), float(ad.FDR[r.miRNA])
                row.update({"Z_AD_miRNA": z, "FDR_AD_miRNA": q, "k_AD": int(ad.k_mirna[r.miRNA]),
                            "Supported": "yes" if q < 0.05 and np.sign(z) == -np.sign(r.AD_t) else "same direction" if q < 0.05 else "no change"})
            else:
                row["Supported"] = "not measured"
            for s, x in nic3.items():
                if r.miRNA in x.index:
                    row["Z_" + s.split("__")[-1]] = float(x.Z[r.miRNA]); row["FDR_" + s.split("__")[-1]] = float(x.FDR[r.miRNA])
            link.append(row)
    Lk = pd.DataFrame(link)
    Lk.to_csv(HERE + "C12_mirna_module_link.tsv", sep="\t", index=False)
    if len(Lk):
        print("layer A calls for AD-associated modules in the AD miRNA signatures:", Lk.Supported.value_counts().to_dict())
        print(Lk[Lk.Supported == "yes"].drop(columns=["Family", "Preserved"]).to_string(index=False))
    flagged = K[K.Flag != ""].Cell_id.unique()
    print(f"\ncells flagged MANY_DE: {', '.join(flagged) or 'none'}")
    print(f"Written: {HERE}C12_mirna_cells.tsv, C12_mirna_signatures.tsv ({len(S)} signatures), C12_mirna_meta.tsv.gz, C12_mirna_pairs.tsv, "
          "C12_mirna_shared.tsv and C12_mirna_module_link.tsv")


if __name__ == "__main__":
    sys.exit(main())
