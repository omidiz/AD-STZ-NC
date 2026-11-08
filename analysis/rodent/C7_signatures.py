"""C7 - multi-study signatures per species x tissue x arm x model class / paradigm (protocol 9.2), primary cells only.
  Primary: directional weighted Z (Stouffer) of one-sided p-values, z_i = qnorm(1 - P_up_i), weights sqrt(N_eff),
           N_eff = 4 / (1/n0 + 1/n1); two-sided p from the combined Z; BH FDR over the genes present in >= half of the studies.
  Complementary: DerSimonian-Laird random-effects meta-analysis of log2FC for the RNA-seq (voom) cells of the signature
           (one common scale), with tau^2 and I^2.
  k rule: k = 1 single-study signature; k = 2 cautious; k >= 3 heterogeneity and leave-one-study-out (largest p over the
           leave-one-out combinations is stored per gene).
Gene IDs of each table are mapped to the species' official symbol (ref/gene_map_*.tsv.gz: symbols, synonyms, Ensembl, Entrez);
several rows of one gene -> the row with the highest mean expression; the human one-to-one orthologue is carried along.
One cell per study in a signature (a study's second cell in the same group is left out and listed).

Run (Kaggle / server), from the repository root:   python analysis/rodent/C7_signatures.py
Outputs: ~/ndad_data/meta/<signature>.tsv.gz ; analysis/rodent/C7_signatures.tsv (commit).
DESeq2 sensitivity (protocol 9.1; after C5b):        python analysis/rodent/C7_signatures.py --de deseq2
  the voom cells are read from de_deseq2.tsv.gz (array / value cells keep de.tsv.gz); outputs ~/ndad_data/meta_deseq2/ and
  analysis/rodent/C7_signatures_deseq2.tsv."""
import os, re, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
CELLS = os.path.expanduser("~/ndad_data/cells")
DE = sys.argv[sys.argv.index("--de") + 1] if "--de" in sys.argv else "voom"  # voom (primary) | deseq2 (sensitivity)
SFX = "" if DE == "voom" else "_" + DE
OUT = os.path.expanduser("~/ndad_data/meta" + SFX)


def cell_table():
    """One row per inventory cell: Cell_id as used by C3-C5, with species, tissue, class, role, study."""
    C = pd.read_excel(ROOT + "inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    C["k"] = C.groupby("Record_ID").cumcount() + 1
    C["Cell_id"] = C.Record_ID.str.replace(":", "_") + "__c" + C.k.astype(str)
    C["Arm"] = np.where(C.Class.str.match(r"Nic|Smoke"), "NIC", "AD")
    C["Sp"] = np.where(C.Species.str.contains("Rattus"), "rat", "mouse")
    C["StudyKey"] = np.where(C.Study != "", C.Study, C.Record_ID.str.split(":").str[0])
    return C


_maps = {}


def gene_map(sp):
    if sp not in _maps:
        m = pd.read_csv(HERE + f"ref/gene_map_{sp}.tsv.gz", sep="\t", dtype=str).fillna("")
        _maps[sp] = (dict(zip(m.key, m.symbol)), dict(zip(m.symbol, m.human)))
    return _maps[sp]


def load_de(cid, sp, method="voom"):
    f = os.path.join(CELLS, cid, "de_deseq2.tsv.gz")
    use = DE == "deseq2" and method == "voom" and os.path.exists(f)
    d = pd.read_csv(f if use else os.path.join(CELLS, cid, "de.tsv.gz"), sep="\t")
    key2sym, sym2hs = gene_map(sp)
    k = d.gene.astype(str).str.replace(r"^([A-Z]{2,}_?\d+)\.\d+$", r"\1", regex=True).str.upper()  # ENSMUSG..1 / NM_..2 -> no version
    d["symbol"] = k.map(key2sym)
    d = d.dropna(subset=["symbol"]).sort_values("AveExpr", ascending=False).drop_duplicates("symbol")
    d["human"] = d.symbol.map(sym2hs).fillna("")
    return d.set_index("symbol")


def stouffer(Z, W):
    """Z, W: genes x studies (NaN where a gene is missing). Returns combined Z and the number of studies per gene."""
    Wm = np.where(np.isnan(Z), 0.0, W)
    num = np.nansum(Z * Wm, axis=1)
    den = np.sqrt((Wm ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den, (~np.isnan(Z)).sum(axis=1)


def dersimonian_laird(B, S):
    """Random-effects pooled log2FC per gene (rows), from estimates B and standard errors S (NaN = missing)."""
    w = 1 / S ** 2
    ok = ~np.isnan(B) & ~np.isnan(S)
    w = np.where(ok, w, 0.0); B0 = np.where(ok, B, 0.0)
    k = ok.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        fe = (w * B0).sum(1) / w.sum(1)
        Q = (w * (B0 - fe[:, None]) ** 2).sum(1)
        c = w.sum(1) - (w ** 2).sum(1) / w.sum(1)
        tau2 = np.maximum(0, (Q - (k - 1)) / c)
        ws = np.where(ok, 1 / (np.where(ok, S, 1) ** 2 + tau2[:, None]), 0.0)
        est = (ws * B0).sum(1) / ws.sum(1)
        se = 1 / np.sqrt(ws.sum(1))
        i2 = np.where(Q > 0, np.maximum(0, (Q - (k - 1)) / Q), 0)
    return est, se, tau2, i2, k


def main():
    os.makedirs(OUT, exist_ok=True)
    C = cell_table()
    R = pd.read_csv(HERE + "C5_summary.tsv", sep="\t", dtype=str).fillna("")
    R = R[R.Status == "done"]
    if "Method" not in R:  # summaries written before C5 recorded the method: all were voom
        R["Method"] = "voom"
    A = C.merge(R[["Cell_id", "Method", "n_control", "n_case", "N_eff"]], on="Cell_id")
    A = A[A.Cell_role.str.startswith("Primary")]
    rows = []
    for (sp, tis, arm, cls), g in A.groupby(["Sp", "Tissue_code", "Arm", "Class"]):
        g = g.sort_values("N_eff", key=lambda x: -x.astype(float))
        left = g[g.duplicated("StudyKey")]; g = g.drop_duplicates("StudyKey")
        name = f"{sp}__{tis}__{arm}__{cls}".replace("/", "-")
        D = {r.Cell_id: load_de(r.Cell_id, sp, r.Method) for r in g.itertuples()}
        genes = sorted(set().union(*[d.index for d in D.values()]))
        cols = list(D)
        P_up = pd.DataFrame({c: D[c].P_up for c in cols}).reindex(genes)
        Zi = pd.DataFrame(stats.norm.isf(P_up.clip(1e-300, 1 - 1e-16)), index=genes, columns=cols)
        w = np.sqrt(g.set_index("Cell_id").N_eff.astype(float).reindex(cols).values)
        Z, kg = stouffer(Zi.values, np.tile(w, (len(genes), 1)))
        p = 2 * stats.norm.sf(np.abs(Z))
        k = len(cols)
        use = kg >= max(1, int(np.ceil(k / 2)))
        fdr = np.full(len(genes), np.nan)
        fdr[use] = stats.false_discovery_control(p[use], method="bh")
        out = pd.DataFrame({"symbol": genes, "human": pd.concat([d.human for d in D.values()]).groupby(level=0).first().reindex(genes).values,
                            "Z": Z, "P": p, "FDR": fdr, "k_gene": kg, "direction": np.sign(Z)})
        if k >= 3:  # leave-one-study-out: largest p over the k combinations
            loo = []
            for j in range(k):
                keep = [i for i in range(k) if i != j]
                zj, _ = stouffer(Zi.values[:, keep], np.tile(w[keep], (len(genes), 1)))
                loo.append(2 * stats.norm.sf(np.abs(zj)))
            out["P_loo_max"] = np.nanmax(np.vstack(loo), axis=0)
        rs = [c for c in cols if g.set_index("Cell_id").Method.get(c) == "voom"]
        if len(rs) >= 2:  # complementary random-effects log2FC on the RNA-seq cells
            B = pd.DataFrame({c: D[c].logFC for c in rs}).reindex(genes).values
            S = pd.DataFrame({c: D[c].SE for c in rs}).reindex(genes).values
            est, se, tau2, i2, kr = dersimonian_laird(B, S)
            out["RE_log2FC"], out["RE_SE"], out["RE_tau2"], out["RE_I2"], out["RE_k"] = est, se, tau2, i2, kr
        out.to_csv(os.path.join(OUT, name + ".tsv.gz"), sep="\t", index=False, compression="gzip")
        rows.append({"Signature": name, "Species": sp, "Tissue": tis, "Arm": arm, "Class": cls, "k": k,
                     "k_label": "single-study" if k == 1 else "cautious (k=2)" if k == 2 else "k>=3",
                     "Cells": ";".join(cols), "Left_out_same_study": ";".join(left.Cell_id),
                     "N_eff_total": round(float(g.N_eff.astype(float).sum()), 1), "Genes": int(use.sum()),
                     "FDR05": int(np.nansum(fdr < 0.05)), "FDR05_up": int(np.nansum((fdr < 0.05) & (Z > 0))),
                     "FDR05_down": int(np.nansum((fdr < 0.05) & (Z < 0))),
                     "FDR05_stable_LOO": int(np.nansum((fdr < 0.05) & (out.get("P_loo_max", pd.Series(np.nan, index=out.index)).values < 0.05)))
                     if k >= 3 else ""})
        print(f"{name:45s} k={k:3d}  genes={int(use.sum()):6d}  FDR<0.05: {rows[-1]['FDR05']}", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(HERE + f"C7_signatures{SFX}.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C7_signatures{SFX}.tsv ({len(S)} signatures; DE = {DE})")


if __name__ == "__main__":
    sys.exit(main())
