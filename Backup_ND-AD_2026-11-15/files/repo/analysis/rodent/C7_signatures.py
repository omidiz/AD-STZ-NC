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

Cells not used in a signature (audit of 2026-11-11, after the first full run; listed with the reason in C7_cells.tsv):
  - cells in cell_exclusions.tsv (tables that are not gene-level);
  - cells with fewer than MIN_GENES rows mapped to a gene symbol (targeted panels, miRNA or circRNA tables, unannotated probes).
Before this, such a cell was still counted in k although it added no gene.
Kept by the researcher's decision of 2026-11-11 (they stay in the signatures and are only flagged in C6_audit.tsv):
cells whose sex is identical to the group (SEXCONF, e.g. GSE211983), GSE217885 (genotype labels that do not agree with the
data), and GSE129015 next to GSE129051 as two studies.

Levels (rule fixed on 2026-11-11, after the level-1 results and before any level-2 or level-3 result was computed; levels 2 and 3
are secondary analyses and are reported as such, whatever they show):
  level 1 (primary)  species x tissue code x arm x model class / nicotine paradigm, as above.
  level 2            tissue family x exposure group. Families (FAMILY below): cortex, hippocampus, striatum, whole brain, and
                     midbrain-brainstem (exploratory: nicotine VTA / SN against AD brainstem). Nicotine groups: chronic =
                     Nic-repeated + Nic-CPP + Nic-SA; withdrawal = Nic-withdrawal. AD: every model class, and 'AD-all' = all
                     classes together. Tissues outside the families are not in level 2.
  level 3            all brain tissues of the species together, with the same groups.
  In every level a study gives one cell to a signature: the largest N_eff; ties go to hippocampus, then cortex, then striatum,
  then the tissue code in alphabetical order (levels 2 and 3). Species are never mixed.
Run (Kaggle / server), from the repository root:   python analysis/rodent/C7_signatures.py            [--level 2 | --level 3]
  --level writes C7_signatures_L2.tsv / C7_cells_L2.tsv and ~/ndad_data/meta_L2/ (same for 3); voom tables only.
Outputs: ~/ndad_data/meta/<signature>.tsv.gz ; analysis/rodent/C7_signatures.tsv and C7_cells.tsv (commit both).
DESeq2 sensitivity (protocol 9.1; after C5b):        python analysis/rodent/C7_signatures.py --de deseq2
  the voom cells are read from de_deseq2.tsv.gz (array / value cells keep de.tsv.gz); outputs ~/ndad_data/meta_deseq2/ and
  analysis/rodent/C7_signatures_deseq2.tsv."""
import os, re, sys, warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore", category=FutureWarning)  # pandas notes on fillna filled the logs of the 2026-11-11 run

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
CELLS = os.path.expanduser("~/ndad_data/cells")
MIN_GENES = 2000  # panels and non-gene tables map far fewer rows than this (67 to 1,065 in the 2026-11-11 run); the old CodeLink
# rat array of GSE59927 (4,380 genes, kept by decision D-28) is above it
DE = sys.argv[sys.argv.index("--de") + 1] if "--de" in sys.argv else "voom"  # voom (primary) | deseq2 (sensitivity)
LEVEL = int(sys.argv[sys.argv.index("--level") + 1]) if "--level" in sys.argv else 1
SFX = ("" if DE == "voom" else "_" + DE) + ("" if LEVEL == 1 else f"_L{LEVEL}")
OUT = os.path.expanduser("~/ndad_data/meta" + SFX)
FAMILY = {  # level 2: family -> tissue codes per arm
    "CORTEX": {"NIC": {"PFC", "mPFC", "FCX"}, "AD": {"PFC", "mPFC", "FCX", "CTX"}},
    "HIPPOCAMPUS": {"NIC": {"HIP"}, "AD": {"HIP", "CA1", "CA2", "DG"}},
    "STRIATUM": {"NIC": {"NAc", "NAc-core", "NAc-shell", "STR"}, "AD": {"NAc", "NAc-core", "NAc-shell", "STR"}},
    "WHOLEBRAIN": {"NIC": {"WB"}, "AD": {"WB"}},
    "MIDBRAIN-BRAINSTEM": {"NIC": {"VTA", "SN"}, "AD": {"BS"}},  # exploratory: weak anatomical match
}
NIC_GROUP = {"Nic-repeated": "chronic", "Nic-CPP": "chronic", "Nic-SA": "chronic", "Nic-withdrawal": "withdrawal"}


def with_level(A):
    """Columns G_tissue, G_class (the grouping of this level) and T_rank (tie-break between the cells of one study)."""
    rank = {t: i for i, f in enumerate(["HIPPOCAMPUS", "CORTEX", "STRIATUM"]) for arm in ("NIC", "AD") for t in FAMILY[f][arm]}
    A = A.assign(T_rank=A.Tissue_code.map(rank).fillna(9).astype(int))
    if LEVEL == 1:
        return A.assign(G_tissue=A.Tissue_code, G_class=A.Class)
    if LEVEL == 2:
        fam = {(arm, t): f for f, d in FAMILY.items() for arm, ts in d.items() for t in ts}
        A = A.assign(G_tissue=[fam.get((a, t), "") for a, t in zip(A.Arm, A.Tissue_code)])
        A = A[A.G_tissue != ""]
    else:
        A = A.assign(G_tissue="BRAIN")
    nic = A[A.Arm == "NIC"]; nic = nic.assign(G_class=nic.Class.map(NIC_GROUP)).dropna(subset=["G_class"])
    ad = A[A.Arm == "AD"]
    return pd.concat([nic, ad.assign(G_class=ad.Class), ad.assign(G_class="AD-all")], ignore_index=True)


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


def to_symbol(ids, key2sym):
    """Gene IDs of a table -> official symbols (NaN when unknown). After the direct look-up, three repairs for ID forms found in
    the deposited tables: an Ensembl gene ID inside a composite ID (ENSMUSG00000000001_Gnai3_14679), gene symbols that Excel
    turned into dates (1-Mar, Sep-02), and composites of several IDs (Gnai3|14679): the first part that is a known key."""
    k = pd.Series(ids).astype(str).str.strip().str.strip('"').str.replace(r"^([A-Z]{2,}_?\d+)\.\d+$", r"\1", regex=True).str.upper()
    sym = k.map(key2sym.get)  # .get: a dict given to Series.map is first turned into a Series (1.8 million keys, seconds per table)
    miss = sym.isna()
    if miss.any():
        sym[miss] = k[miss].str.extract(r"(ENS[A-Z]*G\d+)", expand=False).map(key2sym.get)
        miss = sym.isna()
    if miss.any():
        d1 = k[miss].str.extract(r"^0?(\d{1,2})-(MAR|SEP|DEC)$"); d2 = k[miss].str.extract(r"^(MAR|SEP|DEC)-0?(\d{1,2})$")
        mon = d1[1].fillna(d2[0]).map({"MAR": "MARCH", "SEP": "SEPT", "DEC": "DEC"}); num = d1[0].fillna(d2[1])
        sym[miss] = (mon + num).map(key2sym.get)
        miss = sym.isna()
    if miss.any():  # 'A|B' or 'A;B': the first part that is a known key
        parts = k[miss][k[miss].str.contains(r"[|;,]")].str.split(r"[|;,]+")
        hit = parts.map(lambda ps: next((key2sym[x] for x in ps if re.search("[A-Z]", x) and x in key2sym), np.nan))
        sym[hit.index] = hit
        miss = sym.isna()
    if miss.any():  # 'prefix_Symbol': only when exactly one part (3+ characters) is a known key (probe IDs such as A_51_P1 are not)
        parts = k[miss][k[miss].str.contains(r"[_ ]")].str.split(r"[_ ]+")
        def one(ps):
            got = {key2sym[x] for x in ps if len(x) >= 3 and re.search("[A-Z]", x) and x in key2sym}
            return got.pop() if len(got) == 1 else np.nan
        hit = parts.map(one)
        sym[hit.index] = hit
    return sym.values


_de = {}


def load_de(cid, sp, method="voom"):
    if cid in _de:
        return _de[cid]
    f = os.path.join(CELLS, cid, "de_deseq2.tsv.gz")
    use = DE == "deseq2" and method == "voom" and os.path.exists(f)
    d = pd.read_csv(f if use else os.path.join(CELLS, cid, "de.tsv.gz"), sep="\t")
    key2sym, sym2hs = gene_map(sp)
    rows = len(d)
    d["symbol"] = to_symbol(d.gene, key2sym)
    d = d.dropna(subset=["symbol"]).sort_values("AveExpr", ascending=False).drop_duplicates("symbol")
    d["human"] = d.symbol.map(sym2hs).fillna("")
    d = d.set_index("symbol")
    d.attrs["rows"] = rows
    _de[cid] = d
    return d


def z_of(d):
    """One-sided z of each gene from the smaller of the two one-sided p-values, so that both tails keep their full size
    (z from P_up alone stopped at -8.2 for strongly lower genes, because P_up is then stored as 1)."""
    up, down = d.P_up.clip(lower=1e-300), d.P_down.clip(lower=1e-300)
    return pd.Series(np.where(up <= down, stats.norm.isf(up), -stats.norm.isf(down)), index=d.index)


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
    if "Flag" not in R:
        R["Flag"] = ""
    A = C.merge(R[["Cell_id", "Method", "n_control", "n_case", "N_eff", "Flag"]], on="Cell_id")
    A = with_level(A[A.Cell_role.str.startswith("Primary")])
    X = pd.read_csv(HERE + "cell_exclusions.tsv", sep="\t", dtype=str).fillna("") if os.path.exists(HERE + "cell_exclusions.tsv") else \
        pd.DataFrame(columns=["Cell_id", "Reason"])
    excl = dict(zip(X.Cell_id, X.Reason))
    rows, cellrows = [], []
    for (sp, tis, arm, cls), g in A.groupby(["Sp", "G_tissue", "Arm", "G_class"]):
        name = f"{sp}__{tis}__{arm}__{cls}".replace("/", "-")
        why = {}
        for r in g.itertuples():  # cells that cannot enter a signature
            d = load_de(r.Cell_id, sp, r.Method)
            why[r.Cell_id] = ("excluded: " + excl[r.Cell_id]) if r.Cell_id in excl else \
                f"fewer than {MIN_GENES} rows mapped to genes" if len(d) < MIN_GENES else ""
        g = g.sort_values("N_eff", key=lambda x: -x.astype(float))
        if LEVEL > 1:  # ties between the tissues of one study: hippocampus, cortex, striatum, then alphabetical
            g = g.assign(_n=-g.N_eff.astype(float)).sort_values(["_n", "T_rank", "Tissue_code", "Cell_id"]).drop(columns="_n")
        ok = g[g.Cell_id.map(why) == ""]
        left = ok[ok.duplicated("StudyKey")]; use_cells = ok.drop_duplicates("StudyKey")
        for r in g.itertuples():
            d = load_de(r.Cell_id, sp, r.Method)
            cellrows.append({"Cell_id": r.Cell_id, "Signature": name, "Tissue_code": r.Tissue_code, "Class": r.Class,
                             "Study": r.StudyKey, "Method": r.Method, "N_eff": r.N_eff,
                             "Rows": d.attrs["rows"], "Genes_mapped": len(d), "Mapped_share": round(len(d) / max(d.attrs["rows"], 1), 3),
                             "Used": "yes" if r.Cell_id in set(use_cells.Cell_id) else "no",
                             "Reason": why[r.Cell_id] or ("" if r.Cell_id in set(use_cells.Cell_id) else "second cell of the same study")})
        not_used = g[g.Cell_id.map(why) != ""]
        g = use_cells
        if not len(g):
            print(f"{name:45s} no usable cell: signature not made", flush=True)
            continue
        D = {r.Cell_id: load_de(r.Cell_id, sp, r.Method) for r in g.itertuples()}
        genes = sorted(set().union(*[d.index for d in D.values()]))
        cols = list(D)
        Zi = pd.DataFrame({c: z_of(D[c]) for c in cols}).reindex(genes)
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
                     "Cells": ";".join(cols), "Left_out_same_study": ";".join(left.Cell_id), "Not_used": ";".join(not_used.Cell_id),
                     "N_eff_total": round(float(g.N_eff.astype(float).sum()), 1), "Genes": int(use.sum()),
                     "FDR05": int(np.nansum(fdr < 0.05)), "FDR05_up": int(np.nansum((fdr < 0.05) & (Z > 0))),
                     "FDR05_down": int(np.nansum((fdr < 0.05) & (Z < 0))),
                     "FDR05_stable_LOO": int(np.nansum((fdr < 0.05) & (out.get("P_loo_max", pd.Series(np.nan, index=out.index)).values < 0.05)))
                     if k >= 3 else ""})
        print(f"{name:45s} k={k:3d}  genes={int(use.sum()):6d}  FDR<0.05: {rows[-1]['FDR05']}", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(HERE + f"C7_signatures{SFX}.tsv", sep="\t", index=False)
    pd.DataFrame(cellrows).to_csv(HERE + f"C7_cells{SFX}.tsv", sep="\t", index=False)  # every primary cell: mapped genes, used or why not
    print(f"\nWritten: {HERE}C7_signatures{SFX}.tsv ({len(S)} signatures; DE = {DE})")


if __name__ == "__main__":
    sys.exit(main())
