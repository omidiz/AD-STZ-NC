"""C9 - figures and a one-page report of a rodent run (descriptive only: no new test, nothing here changes a result).
Inputs (written earlier in the same run): C5_summary.tsv, C5b_deseq2_summary.tsv, C7_signatures.tsv, C8_overlap.tsv (+ _deseq2),
C4a_samples_qc.tsv, ~/ndad_data/meta/<signature>.tsv.gz, ~/ndad_data/overlap/<pair>.tsv.gz, ~/ndad_data/cells/<cell>/de.tsv.gz.
Figures (PNG) go to analysis/rodent/report/ together with README.md, which shows them on GitHub:
  01 overview  : (a) genes at FDR < 0.05 per signature (with k); (b) E1 genes per F1 pair (voom and DESeq2), Spearman rho per pair
  02 F1 scatter: one per pair, combined Z of the nicotine signature v combined Z of the AD signature, E1 genes marked
                 (concordant / discordant) and labelled, E1 counts per direction quadrant
  03 Venn      : per pair, genes at FDR < 0.05 in each signature and in both (descriptive; the F1 test is the conjunction in 02)
  04 volcano   : one per primary nicotine cell (single study): log2FC v -log10 p, FDR < 0.05 marked, top genes labelled
  05 voom v DESeq2 per count cell (sensitivity, protocol 9.1)
  06 QC        : library sizes, outlier flags and sex mismatches per cell (C4a)
Run (Kaggle / server), from the repository root:   python analysis/rodent/C9_report.py"""
import glob, importlib.util, os, sys
from datetime import date
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
REP = HERE + "report/"
META = os.path.expanduser("~/ndad_data/meta")
OVL = os.path.expanduser("~/ndad_data/overlap")
CONC, DISC, UP, DOWN, GREY = "#D55E00", "#0072B2", "#CC3311", "#0077BB", "#BBBBBB"  # colour-blind-safe pairs
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 110})
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
sys.argv = [a for a in sys.argv if a not in ("--de", "--level")]; spec.loader.exec_module(C7)  # voom tables, gene maps and the cell table of C7
FIGS = []  # (file, caption) for README.md


def tsv(name):
    return pd.read_csv(HERE + name, sep="\t", dtype=str).fillna("") if os.path.exists(HERE + name) else pd.DataFrame()


def save(fig, name, caption):
    fig.savefig(REP + name, bbox_inches="tight"); plt.close(fig)
    FIGS.append((name, caption)); print("  ", name, flush=True)


def safe(s):
    return s.replace("/", "-").replace(" ", "_")


def overview(S, O, Od):
    S = S.assign(F=pd.to_numeric(S.FDR05, errors="coerce").fillna(0), k=S.k.astype(int)).sort_values(["Arm", "Signature"])
    fig, ax = plt.subplots(figsize=(8, 0.22 * len(S) + 1.2))
    y = np.arange(len(S))
    ax.barh(y, np.log10(S.F + 1), color=np.where(S.Arm == "NIC", CONC, "#777777"))
    ax.set_yticks(y, [f"{s}  (k={k})" for s, k in zip(S.Signature, S.k)], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("log10(1 + genes at FDR < 0.05)"); ax.set_title("C7 signatures (orange = nicotine, grey = AD model; k = studies)")
    save(fig, "01a_signatures.png", "C7 signatures: genes at FDR < 0.05 per signature (k = number of studies; k = 1 is a single-study signature).")
    if not len(O):
        return
    O = O.assign(E=O.E1_BH.astype(int), r=pd.to_numeric(O.Spearman_Z, errors="coerce"))
    fig, ax = plt.subplots(1, 2, figsize=(12, 0.3 * len(O) + 1.5), gridspec_kw={"width_ratios": [1.2, 0.8]})
    y = np.arange(len(O)); h = 0.4
    ax[0].barh(y - h / 2, O.E, h, color=CONC, label="E1 (voom, primary)")
    if len(Od):
        ax[0].barh(y + h / 2, O.Pair.map(dict(zip(Od.Pair, Od.E1_BH.astype(int)))).fillna(0), h, color=DISC, label="E1 (DESeq2 sensitivity)")
    ax[0].set_yticks(y, O.Pair.str.replace("__x__", " x "), fontsize=7); ax[0].invert_yaxis(); ax[0].legend(fontsize=7, frameon=False)
    ax[0].axvline(10, color="#999999", ls=":", lw=1); ax[0].set_xlabel("E1 genes (conjunction BH-FDR < 0.05); dotted = fallback threshold 10")
    ax[0].set_title("C8 F1 overlap per pair")
    ax[1].barh(y, O.r, color=np.where(O.r > 0, CONC, DISC)); ax[1].axvline(0, color="#333333", lw=0.8)
    ax[1].set_yticks(y, []); ax[1].invert_yaxis(); ax[1].set_xlabel("Spearman rho of the two Z (descriptive)")
    ax[1].set_title("Genome-wide direction (orange +, blue -)")
    save(fig, "01b_F1_pairs.png", "C8 F1 pairs: E1 genes per pair (voom and DESeq2) and the Spearman correlation of the two signatures "
         "(descriptive; inter-gene correlation inflates it).")


def scatter(O):
    for r in O.itertuples():
        f = os.path.join(OVL, r.Pair + ".tsv.gz")
        if not os.path.exists(f):
            continue
        M = pd.read_csv(f, sep="\t")
        hit = M[M.FDR_conj < 0.05]
        fig, ax = plt.subplots(figsize=(6.4, 5.6))
        ax.scatter(M.Z_nic, M.Z_ad, s=3, c=GREY, alpha=0.5, lw=0, rasterized=True)
        ax.scatter(hit.Z_nic, hit.Z_ad, s=14, c=np.where(hit.concordant, CONC, DISC), lw=0)
        for g in hit.nsmallest(15, "P_conj").itertuples():
            ax.annotate(g.symbol, (g.Z_nic, g.Z_ad), fontsize=7, xytext=(3, 2), textcoords="offset points")
        ax.axhline(0, color="#555555", lw=0.6); ax.axvline(0, color="#555555", lw=0.6)
        q = hit.pattern.value_counts()
        for (x, y_, lab) in [(0.98, 0.98, "up/up"), (0.02, 0.02, "down/down"), (0.98, 0.02, "up/down"), (0.02, 0.98, "down/up")]:
            ax.text(x, y_, f"{lab}: {q.get(lab, 0)}", transform=ax.transAxes, ha="right" if x > 0.5 else "left",
                    va="top" if y_ > 0.5 else "bottom", fontsize=8, color="#333333")
        ax.set_xlabel(f"Z nicotine ({r.Nicotine}, k={r.k_nic})"); ax.set_ylabel(f"Z AD model ({r.AD_class}, k={r.k_ad})")
        ax.set_title(f"{r.Species} {r.Tissue}: {r.Nicotine} x {r.AD_class}\nshared genes {r.Shared_genes}, E1 {len(hit)} "
                     f"(orange concordant {int(hit.concordant.sum())}, blue discordant {int((~hit.concordant).sum())}), rho {r.Spearman_Z}",
                     fontsize=9)
        save(fig, f"02_F1_{safe(r.Pair)}.png", f"F1 scatter, {r.Species} {r.Tissue}, {r.Nicotine} x {r.AD_class}: each dot a gene; "
             "coloured = E1 (conjunction BH-FDR < 0.05); quadrant counts = E1 genes per direction pattern (nicotine/AD).")


def venn(O):
    if not len(O):
        return
    nc = 4; nr = int(np.ceil(len(O) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 3.2 * nr)); axs = np.atleast_1d(axs).ravel()
    for ax, r in zip(axs, O.itertuples()):
        ax.set_axis_off(); ax.set_xlim(0, 4); ax.set_ylim(0, 3); ax.set_aspect("equal")
        fn = os.path.join(META, f"{r.Species}__{r.Tissue}__NIC__{r.Nicotine}".replace("/", "-") + ".tsv.gz")
        fa = os.path.join(META, f"{r.Species}__{r.Tissue}__AD__{r.AD_class}".replace("/", "-") + ".tsv.gz")
        if not (os.path.exists(fn) and os.path.exists(fa)):
            continue
        N = pd.read_csv(fn, sep="\t").dropna(subset=["FDR"]); A = pd.read_csv(fa, sep="\t").dropna(subset=["FDR"])
        M = N.merge(A, on="symbol", suffixes=("_n", "_a"))
        sn, sa = M.FDR_n < 0.05, M.FDR_a < 0.05
        both = M[sn & sa]; conc = int((np.sign(both.Z_n) == np.sign(both.Z_a)).sum())
        ax.add_patch(Circle((1.5, 1.4), 1.0, color=CONC, alpha=0.35)); ax.add_patch(Circle((2.5, 1.4), 1.0, color="#777777", alpha=0.35))
        ax.text(1.05, 1.4, str(int((sn & ~sa).sum())), ha="center", va="center", fontsize=11)
        ax.text(2.0, 1.4, str(len(both)), ha="center", va="center", fontsize=11, weight="bold")
        ax.text(2.95, 1.4, str(int((sa & ~sn).sum())), ha="center", va="center", fontsize=11)
        ax.text(2.0, 0.15, f"in both: {conc} same direction, {len(both) - conc} opposite", ha="center", fontsize=7)
        ax.text(2.0, 2.75, f"{r.Species} {r.Tissue}\n{r.Nicotine} (orange) x {r.AD_class} (grey)", ha="center", va="top", fontsize=8)
    for ax in axs[len(O):]:
        ax.set_axis_off()
    save(fig, "03_venn_FDR05.png", "Venn diagrams (descriptive only): genes at FDR < 0.05 in the nicotine signature, in the AD signature, "
         "and in both, among the genes measured in both. Two separately thresholded lists are not the F1 test (protocol 9.3); see 02.")


def volcano(C, R5):
    R5 = R5[R5.Status == "done"]
    P = C[(C.Arm == "NIC") & C.Cell_role.str.startswith("Primary") & C.Cell_id.isin(R5.Cell_id)]
    meth = dict(zip(R5.Cell_id, R5.Method if "Method" in R5 else ["voom"] * len(R5)))
    for r in P.itertuples():
        try:
            d = C7.load_de(r.Cell_id, r.Sp, meth.get(r.Cell_id, "voom"))
        except Exception as e:  # noqa: BLE001
            print("   volcano skipped", r.Cell_id, e); continue
        y = -np.log10(d.P.clip(lower=1e-300)); sig = d.FDR < 0.05
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(d.logFC[~sig], y[~sig], s=3, c=GREY, lw=0, rasterized=True)
        ax.scatter(d.logFC[sig], y[sig], s=8, c=np.where(d.logFC[sig] > 0, UP, DOWN), lw=0)
        for g in d.assign(y=y).nsmallest(10, "P").itertuples():
            ax.annotate(g.Index, (g.logFC, g.y), fontsize=7, xytext=(3, 2), textcoords="offset points")
        ax.set_xlabel("log2 fold change (nicotine v control)"); ax.set_ylabel("-log10 p")
        n0, n1 = R5.set_index("Cell_id").loc[r.Cell_id, ["n_control", "n_case"]]
        ax.set_title(f"{r.Cell_id}: {r.Species.split()[0][:1]}. {r.Species.split()[-1]} {r.Tissue_code}, {r.Class}\n"
                     f"{n0} v {n1}, {meth.get(r.Cell_id, 'voom')}; FDR < 0.05: {int(sig.sum())} (red up, blue down)", fontsize=9)
        save(fig, f"04_volcano_{safe(r.Cell_id)}.png", f"Volcano, {r.Cell_id} ({r.Tissue_code}, {r.Class}; single study).")


def deseq2(R5b):
    ok = R5b[R5b.Status == "done"].copy() if len(R5b) else R5b
    if not len(ok):
        return
    for c in ("rho_stat", "top500_same_sign", "FDR05_voom", "FDR05_deseq2"):
        ok[c] = pd.to_numeric(ok[c], errors="coerce")
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].hist(ok.rho_stat.dropna(), bins=30, color=DISC); ax[0].set_xlabel("Spearman rho, voom t v DESeq2 Wald statistic")
    ax[0].set_title(f"Agreement per cell (n = {len(ok)}; median {ok.rho_stat.median():.3f})")
    ax[1].hist(ok.top500_same_sign.dropna(), bins=30, color=CONC); ax[1].set_xlabel("share of the voom top-500 genes with the same sign")
    ax[1].set_title("Direction of the top genes")
    lim = np.log10(1 + max(ok.FDR05_voom.max(), ok.FDR05_deseq2.max(), 1))
    ax[2].scatter(np.log10(1 + ok.FDR05_voom), np.log10(1 + ok.FDR05_deseq2), s=10, c="#444444")
    ax[2].plot([0, lim], [0, lim], color="#999999", ls=":"); ax[2].set_xlabel("log10(1 + genes at FDR < 0.05), voom")
    ax[2].set_ylabel("log10(1 + genes at FDR < 0.05), DESeq2"); ax[2].set_title("Number of significant genes")
    save(fig, "05_voom_v_DESeq2.png", "DESeq2 sensitivity analysis (protocol 9.1): agreement with limma-voom per RNA-seq count cell.")


def qc(Q):
    if not len(Q):
        return
    Q = Q.assign(L=pd.to_numeric(Q.Library, errors="coerce"), out=Q.Outlier_flag.eq("True"), sx=Q.Sex_mismatch.eq("True"))
    g = Q.groupby("Cell_id").agg(n=("Sample", "size"), out=("out", "sum"), sx=("sx", "sum")).reset_index()
    flag = g[(g.out > 0) | (g.sx > 0)].sort_values(["out", "sx"], ascending=False).head(40)
    fig, ax = plt.subplots(1, 2, figsize=(14, max(4, 0.2 * len(flag) + 1.5)), gridspec_kw={"width_ratios": [1, 1.3]})
    ax[0].hist(np.log10(Q.L.dropna().clip(lower=1)), bins=50, color="#777777")
    ax[0].set_xlabel("log10 library size (reads counted per sample)")
    ax[0].set_title(f"{len(Q)} samples in {Q.Cell_id.nunique()} count cells; outlier flags {int(Q.out.sum())}, sex mismatches {int(Q.sx.sum())}")
    y = np.arange(len(flag))
    ax[1].barh(y - 0.2, flag.out, 0.4, color=CONC, label="outlier flags"); ax[1].barh(y + 0.2, flag.sx, 0.4, color=DISC, label="sex mismatches")
    ax[1].set_yticks(y, [f"{c} (n={n})" for c, n in zip(flag.Cell_id, flag.n)], fontsize=7); ax[1].invert_yaxis()
    ax[1].legend(fontsize=7, frameon=False); ax[1].set_title("Cells with flagged samples (up to 40; no sample is removed automatically)")
    save(fig, "06_QC_samples.png", "Sample QC of the count cells (C4a): library sizes; outlier flags (median correlation below the cell "
         "median - 4 MAD) and sex mismatches (Xist / Y genes v metadata). Flags are reviewed, not applied automatically (protocol 8.2).")


def heat(ax, M, title, vmax=5, star=None):
    """Heat map of Z values (rows x columns of a DataFrame), blue = lower, red = higher; star = boolean frame of cells to mark."""
    im = ax.imshow(M.values.astype(float), cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(M.shape[1]), M.columns, rotation=40, ha="right", fontsize=7); ax.set_yticks(range(M.shape[0]), M.index, fontsize=7)
    ax.set_title(title, fontsize=9)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if star is not None:
        for i, j in zip(*np.where(star.reindex(index=M.index, columns=M.columns).fillna(False).values)):
            ax.text(j, i, "*", ha="center", va="center", fontsize=9)
    return im


def pathways(S):
    F, A, P = tsv("C8b_F2_axes.tsv"), tsv("C8b_axes_signatures.tsv"), tsv("C8b_pathway_pairs.tsv")
    if not len(F):
        return
    num = lambda x: pd.to_numeric(x, errors="coerce")
    # F2: the five axes in the signatures that form pairs, and the conjunction per pair
    insig = sorted(set(F.Pair.str.split("__x__").str[0]) | {f"{r.Species}__{r.Tissue}__AD__{r.AD_class}" for r in F.itertuples()})
    A = A[A.Signature.isin(insig)].assign(Z=lambda d: num(d.Z), P=lambda d: num(d.P))
    Z = A.pivot(index="Signature", columns="name", values="Z"); st = A.pivot(index="Signature", columns="name", values="P") < 0.05
    F = F.assign(pc=num(F.P_conj), zn=num(F.Z_nic), za=num(F.Z_ad), holm=num(F.Holm_all))
    F["v"] = -np.log10(F.pc.clip(lower=1e-12)) * np.where(np.sign(F.zn) == np.sign(F.za), 1, -1)
    C = F.pivot(index="Pair", columns="Axis", values="v").reindex(columns=Z.columns)
    hs = (F.pivot(index="Pair", columns="Axis", values="holm") < 0.05).reindex(columns=Z.columns)
    fig, ax = plt.subplots(1, 2, figsize=(13, 0.22 * max(len(Z), len(C)) + 2.2))
    fig.colorbar(heat(ax[0], Z, "Five axes per signature: combined Z (* = p < 0.05, not corrected)", star=st), ax=ax[0], shrink=0.5, label="Z")
    fig.colorbar(heat(ax[1], C, "F2 per pair: -log10(conjunction p); red = same direction, blue = opposite\n(* = Holm < 0.05 over axes x pairs)",
                      vmax=3, star=hs), ax=ax[1], shrink=0.5, label="signed -log10 p")
    fig.tight_layout()
    save(fig, "07_F2_axes.png", "F2, five biological axes (protocol 9.4): camera test per study, weighted Z per signature, conjunction "
         "(maximum p) per pair, Holm over axes x pairs. Left: every signature that is part of a pair. Right: the pairs.")
    # exploratory: set-level agreement per pair
    if len(P):
        P = P.assign(r=num(P.Spearman_setZ)).sort_values("r")
        nh = sum(num(P[c]).fillna(0) for c in P.columns if c.endswith("_FDR05"))
        fig, ax = plt.subplots(figsize=(8.5, 0.25 * len(P) + 1.5)); y = np.arange(len(P))
        ax.barh(y, P.r, color=np.where(P.r >= 0, CONC, DISC)); ax.axvline(0, color="k", lw=0.6)
        ax.set_yticks(y, [f"{p}  (k {a}/{b})" for p, a, b in zip(P.Pair, P.k_nic, P.k_ad)], fontsize=7)
        for yi, (r, n) in enumerate(zip(P.r, nh)):
            ax.text(r + (0.01 if r >= 0 else -0.01), yi, f"{int(n)} sets", va="center", ha="left" if r >= 0 else "right", fontsize=6)
        ax.set_xlabel("Spearman correlation of set-level Z (KEGG pathways + hallmark sets)")
        ax.set_title("Exploratory: agreement of the two signatures at the level of gene sets\n(number = sets at conjunction FDR < 0.05)")
        save(fig, "08_pathway_pairs.png", "Exploratory gene-set analysis (all KEGG pathways and hallmark sets): Spearman correlation of the "
             "set-level Z of the nicotine and the AD-model signature, and the number of sets at conjunction BH-FDR < 0.05. Descriptive: "
             "gene sets overlap, so the correlation has no p-value.")
    # exploratory: hallmark sets in every tissue that has a pair
    PW = os.path.expanduser("~/ndad_data/pathways")
    for (sp, tis), g in S[S.Signature.isin(insig)].groupby(["Species", "Tissue"]):
        cols = {}
        for r in g.sort_values(["Arm", "Signature"], ascending=[False, True]).itertuples():
            f = os.path.join(PW, r.Signature + ".tsv.gz")
            if os.path.exists(f):
                t = pd.read_csv(f, sep="\t"); t = t[t.collection == "HALLMARK"].set_index("name")
                cols[f"{r.Arm} {r.Class} (k={r.k})"] = (t.Z, t.FDR < 0.05)
        if len(cols) < 2:
            continue
        Z = pd.DataFrame({c: v[0] for c, v in cols.items()}); st = pd.DataFrame({c: v[1] for c, v in cols.items()})
        Z = Z.loc[Z.abs().max(axis=1).sort_values(ascending=False).index]
        fig, ax = plt.subplots(figsize=(1.6 + 0.75 * Z.shape[1], 0.19 * len(Z) + 2))
        fig.colorbar(heat(ax, Z, f"Hallmark gene sets, {sp} {tis}: combined Z (* = FDR < 0.05)", vmax=6, star=st), ax=ax, shrink=0.4, label="Z")
        save(fig, f"09_hallmark_{sp}__{safe(tis)}.png", f"Exploratory: hallmark gene sets in the nicotine (NIC) and AD-model signatures of {sp} {tis} "
             "(camera per study, weighted Z; * = BH-FDR < 0.05 inside the signature).")


def levels():
    """Secondary levels of C7 (2 = tissue family x exposure group, 3 = whole brain per species): one overview figure per level."""
    num = lambda x: pd.to_numeric(x, errors="coerce")
    title = {2: "Level 2 (secondary): tissue family x exposure group", 3: "Level 3 (secondary): all brain tissues of the species"}
    for L in (2, 3):
        S, O, F, P = (tsv(f"{n}_L{L}.tsv") for n in ("C7_signatures", "C8_overlap", "C8b_F2_axes", "C8b_pathway_pairs"))
        if not len(S) or not len(O):
            continue
        S = S.assign(F=num(S.FDR05).fillna(0)).sort_values(["Species", "Tissue", "Arm", "Class"])
        O = O.assign(E=num(O.E1_BH).fillna(0), r=num(O.Spearman_Z))
        fig, ax = plt.subplots(1, 3, figsize=(17, 0.24 * max(len(S), len(O)) + 2.4), gridspec_kw={"width_ratios": [1, 1, 1.1]})
        y = np.arange(len(S))
        ax[0].barh(y, np.log10(S.F + 1), color=np.where(S.Arm == "NIC", CONC, "#777777"))
        ax[0].set_yticks(y, [f"{s}  (k={k})" for s, k in zip(S.Signature, S.k)], fontsize=6.5); ax[0].invert_yaxis()
        ax[0].set_xlabel("log10(1 + genes at FDR < 0.05)"); ax[0].set_title("Signatures (orange = nicotine, grey = AD model)", fontsize=9)
        y = np.arange(len(O))
        ax[1].barh(y, O.r, color=np.where(O.r >= 0, CONC, DISC)); ax[1].axvline(0, color="k", lw=0.6)
        ax[1].set_yticks(y, [f"{p}  (k {a}/{b})" for p, a, b in zip(O.Pair, O.k_nic, O.k_ad)], fontsize=6.5); ax[1].invert_yaxis()
        for yi, (r, e) in enumerate(zip(O.r, O.E)):
            ax[1].text(max(r, 0) + 0.005, yi, f"E1 = {int(e)}", va="center", ha="left", fontsize=6)  # right of the bar, or of zero
        ax[1].set_xlabel("Spearman correlation of gene-level Z"); ax[1].set_title("F1 per pair: E1 genes and correlation (descriptive)", fontsize=9)
        if len(F):
            F = F.assign(pc=num(F.P_conj), zn=num(F.Z_nic), za=num(F.Z_ad), holm=num(F.Holm_all))
            F["v"] = -np.log10(F.pc.clip(lower=1e-12)) * np.where(np.sign(F.zn) == np.sign(F.za), 1, -1)
            C = F.pivot(index="Pair", columns="Axis", values="v").reindex(O.Pair).dropna(how="all")
            fig.colorbar(heat(ax[2], C, "F2 per pair: signed -log10(conjunction p) (* = Holm < 0.05)", vmax=3,
                              star=F.pivot(index="Pair", columns="Axis", values="holm") < 0.05), ax=ax[2], shrink=0.5)
        else:
            ax[2].axis("off")
        fig.suptitle(title[L], fontsize=11); fig.tight_layout()
        save(fig, f"10_level{L}.png", f"{title[L]}. Rule fixed on 2026-11-11 after the level-1 results (C7_signatures.py); nicotine groups: "
             "chronic = repeated + CPP + self-administration, withdrawal; AD: every model class and 'AD-all'. Left: signatures. "
             "Middle: gene-level F1 (E1 genes, Spearman correlation). Right: the five axes (F2).")


def rrho():
    """H1 (C8c): observed correlation of every pair against its permutation null, and rank-rank overlap maps of the main pairs."""
    num = lambda x: pd.to_numeric(x, errors="coerce")
    names = {"UU": "nicotine up / AD up", "DD": "nicotine down / AD down", "UD": "nicotine up / AD down", "DU": "nicotine down / AD up"}
    for L, sfx in ((1, ""), (2, "_L2"), (3, "_L3")):
        R = tsv(f"C8c_rrho{sfx}.tsv")
        if not len(R):
            continue
        R = R.assign(r=num(R.Spearman), lo=num(R.get("Perm_q025")), hi=num(R.get("Perm_q975")), p=num(R.get("P_perm")), q=num(R.get("FDR_perm")))
        fig, ax = plt.subplots(figsize=(9, 0.26 * len(R) + 1.6)); y = np.arange(len(R))
        ax.hlines(y, R.lo, R.hi, color="#999999", lw=4, alpha=0.6, label="95 % of the permuted nicotine labels")
        ax.scatter(R.r, y, color=np.where(R.r >= 0, CONC, DISC), zorder=3, s=22, label="observed")
        ax.axvline(0, color="k", lw=0.6)
        for yi, (r, p, q) in enumerate(zip(R.r, R.p, R.q)):
            if not np.isnan(p):
                ax.text(max(r, R.hi.iloc[yi] if not np.isnan(R.hi.iloc[yi]) else r) + 0.01, yi, f"p = {p:.3f}" + ("  *" if q < 0.05 else ""), va="center", fontsize=6)
        ax.set_yticks(y, [f"{p}  (k {a}/{b})" for p, a, b in zip(R.Pair, R.k_nic, R.k_ad)], fontsize=6.5); ax.invert_yaxis()
        ax.set_xlabel("Spearman correlation of gene-level Z (nicotine v AD model)"); ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.9 / (0.26 * len(R) + 1.6)), ncol=2, frameon=False)
        ax.set_title(f"H1, level {L}: observed correlation and its permutation null (* = BH < 0.05 over the pairs)", fontsize=9)
        save(fig, f"11_H1_level{L}.png", f"H1 (protocol 9.5), level {L}: Spearman correlation of the two signatures over all shared genes (dot) and the "
             "central 95 % of the same statistic after permuting the nicotine group labels inside the covariate blocks (grey bar). "
             "p = two-sided Monte-Carlo permutation p; with few animals the smallest possible p is limited (column Allocations of the table).")
        show = pd.concat([R[R.p < 0.05], R.reindex(R.r.abs().sort_values(ascending=False).index).head(3)]).drop_duplicates("Pair").head(8)
        for r in show.itertuples():
            f = os.path.join(os.path.expanduser("~/ndad_data/rrho" + sfx), r.Pair + ".npz")
            if not os.path.exists(f):
                continue
            Q = np.load(f); vmax = max(float(Q[k].max()) for k in names)
            fig, ax = plt.subplots(2, 2, figsize=(7.5, 6.6))
            for a_, k in zip(ax.ravel(), ["UU", "UD", "DU", "DD"]):
                im = a_.imshow(Q[k], origin="lower", cmap="magma", vmin=0, vmax=vmax, aspect="auto")
                a_.set_title(names[k], fontsize=8); a_.set_xticks([]); a_.set_yticks([])
                a_.set_xlabel("AD list: strongest genes -> all on that side", fontsize=6); a_.set_ylabel("nicotine list: strongest -> all", fontsize=6)
            fig.colorbar(im, ax=ax, shrink=0.6, label="-log10 hypergeometric p of the overlap (display only)")
            fig.suptitle(f"{r.Pair}\nrho = {r.r:+.3f}, permutation p = {r.p:.3f}" if not np.isnan(r.p) else r.Pair, fontsize=8)
            save(fig, f"12_rrho{sfx}_{safe(r.Pair)}.png", f"Rank-rank overlap, {r.Pair} (level {L}): four quadrants as in RRHO2 (top row left = same direction up, "
                 "bottom row right = same direction down; the other two = opposite directions). The map shows where in the two rankings the overlap lies; "
                 "its values are not p-values of a test (genes are correlated). The test is the permutation p in the title.")


def replication():
    """C8d: replication cells against the rat ICV-STZ signature (pre-specified, one-sided)."""
    R = tsv("C8d_replication.tsv")
    if not len(R):
        return
    num = lambda x: pd.to_numeric(x, errors="coerce")
    R = R.assign(r=num(R.Spearman), lo=num(R.Perm_q025), hi=num(R.Perm_q975), p=num(R.P_one_sided))
    fig, ax = plt.subplots(figsize=(9, 0.32 * len(R) + 1.6)); y = np.arange(len(R))
    ax.hlines(y, R.lo, R.hi, color="#999999", lw=4, alpha=0.6); ax.axvline(0, color="k", lw=0.6)
    ax.scatter(R.r, y, color=np.where(R.Role == "pre-specified test", CONC, "#555555"), zorder=3, s=26)
    for yi, r in enumerate(R.itertuples()):
        ax.text(max(r.r, r.hi) + 0.01, yi, f"one-sided p = {r.p:.4f}" + (f"  -> {r.Outcome}" if r.Outcome else ""), va="center", fontsize=6.5)
    ax.set_yticks(y, [f"{u}  x  {ref.split('__')[-1]}" for u, ref in zip(R.Unit, R.Reference)], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("Spearman correlation of gene-level z with the rat hippocampus AD-model signature")
    ax.set_title("Replication of the rat nicotine x ICV-STZ result (orange = pre-specified test, grey = descriptive)", fontsize=9)
    save(fig, "13_replication.png", "Replication test fixed on 2026-11-12 (C8d_replication.py): nicotine cells that had no part in the discovery "
         "against the rat hippocampus ICV-STZ signature; dot = observed correlation, grey bar = central 95 % after permuting the nicotine labels; "
         "one-sided p for a positive correlation. The outcome is decided by the combined replication signature only.")


def network():
    """C10 / C10b: AD-model co-expression modules (reference cohort of each tissue family) and the nicotine signatures in them."""
    Mo, Ov, An = tsv("C10_modules.tsv"), tsv("C10b_module_overlap.tsv"), tsv("C10b_module_annotation.tsv")
    if not len(Mo):
        return
    num = lambda x: pd.to_numeric(x, errors="coerce")
    top = dict(zip(An.Module, An.Top_sets.str.split(";").str[0].str.replace(r" \(\d+/\d+\)", "", regex=True))) if len(An) else {}
    for fam, m in Mo.groupby("Family"):
        m = m.assign(t=num(m.t_ref), q=num(m.FDR_ref), g=num(m.Genes)).sort_values("t", ascending=False)
        ad, pre = m.AD_associated.astype(str).str.upper() == "TRUE", m.Preserved.astype(str).str.upper() == "TRUE"  # R writes TRUE / FALSE
        o = Ov[Ov.Family == fam] if len(Ov) else Ov
        fig, ax = plt.subplots(1, 2, figsize=(15, 0.27 * len(m) + 2.6), gridspec_kw={"width_ratios": [1, 1.25]})
        y = np.arange(len(m))
        ax[0].barh(y, m.t, color=np.where(ad & pre, "#B2182B", np.where(ad, "#EF8A62", GREY)))
        ax[0].set_yticks(y, [f"{mod.split('_')[-1]} ({int(g)} genes)  {str(top.get(mod, ''))[:38]}" for mod, g in zip(m.Module, m.g)], fontsize=6.5)
        ax[0].invert_yaxis()  # same row order as the heat map on the right
        ax[0].axvline(0, color="k", lw=0.6); ax[0].set_xlabel("eigengene difference AD model v control (t), reference cohort")
        ax[0].set_title(f"{fam}: modules of {m.Reference.iloc[0]}\ndark red = AD-associated (BH < 0.05) and preserved; light = AD-associated only", fontsize=8.5)
        if len(o):
            o = o.assign(d=num(o.Diff_meanZ), q=num(o.get("FDR")), col="L" + o.Level.astype(str) + " " + o.Nicotine_signature.str.replace("mouse__", "").str.replace("__NIC__", " "))
            D = o.pivot(index="Module", columns="col", values="d").reindex(m.Module)
            st = (o.pivot(index="Module", columns="col", values="q") < 0.05).reindex(m.Module)
            D.index = [x.split("_")[-1] for x in D.index]; st.index = D.index
            fig.colorbar(heat(ax[1], D, "Nicotine signatures in the modules: mean Z of module genes minus the other genes\n(* = permutation BH < 0.05)",
                              vmax=max(0.5, float(np.nanmax(np.abs(D.values)))), star=st), ax=ax[1], shrink=0.5)
        else:
            ax[1].axis("off")
        fig.tight_layout()
        save(fig, f"14_modules_{fam}.png", f"Module-level route (protocol 9.3), {fam}. Left: WGCNA modules of the largest AD-model cohort of the family, "
             "their eigengene difference between AD-model and control animals, and the first over-represented gene set. Right: the same modules in the "
             "nicotine signatures of levels 1-3 (L1, L2, L3); red = module genes higher than the other genes under nicotine, blue = lower; the test "
             "permutes the nicotine labels.")


def mirna():
    """C11: miRNAs whose experimentally supported targets are over-represented in the AD-associated modules (inside one experiment)."""
    T = tsv("C11_mirna_calls.tsv")
    if not len(T):
        return
    num = lambda x: pd.to_numeric(x, errors="coerce")
    yes = lambda c: c.astype(str).str.upper() == "TRUE"
    T = T.assign(fold=num(T.Best_fold), k=num(T.Best_targets), t=num(T.AD_t), g=num(T.Module_genes), n=num(T.Called_in), q=num(T.Min_FDR))
    T = T[yes(T.AD_associated)]
    for fam, t in T.groupby("Family"):
        mods = t.groupby("Module").t.first().sort_values(ascending=False).index.tolist()
        n = len(mods); nc = min(4, n); nr = int(np.ceil(n / nc))
        fig, axes = plt.subplots(nr, nc, figsize=(4.6 * nc, 2.9 * nr), squeeze=False)
        for ax in axes.ravel()[n:]:
            ax.axis("off")
        for ax, mod in zip(axes.ravel(), mods):
            m = t[t.Module == mod].sort_values(["n", "q"], ascending=[False, True]).head(8).iloc[::-1]
            pre = yes(m.Preserved).iloc[0]
            ax.barh(range(len(m)), m.fold, color="#B2182B" if m.t.iloc[0] > 0 else "#2166AC", alpha=1 if pre else 0.55)
            ax.set_yticks(range(len(m)), [x.replace("mmu-", "") + (" \u2020" if b else "") for x, b in zip(m.miRNA, yes(m.Called_brain))], fontsize=7)
            for i, r in enumerate(m.itertuples()):
                ax.text(r.fold, i, f" {int(r.k)}; {int(r.n)}/{r.Tested_in}", va="center", fontsize=6.5)
            ax.axvline(1, color="k", lw=0.6); ax.set_xlim(0, max(2.0, float(m.fold.max()) * 1.3))
            ax.set_title(f"{mod.split('_')[-1]} ({int(m.g.iloc[0])} genes), AD t = {m.t.iloc[0]:+.1f}{', preserved' if pre else ''}", fontsize=8)
            ax.set_xlabel("observed / expected targets in the module", fontsize=7)
        fig.suptitle(f"{fam}: miRNAs with more supported targets in the AD-associated modules than expected (hypotheses; no miRNA was measured here)", fontsize=9.5)
        fig.tight_layout()
        save(fig, f"15_mirna_targets_{fam}.png", f"miRNA layer A (protocol 9.12), {fam}. For each AD-associated module of the AD-model network (C10): the "
             "miRNAs whose experimentally supported targets (DIANA-TarBase v9, mouse) are over-represented among the module genes. The test is made inside "
             "one target-mapping experiment, against the targets of the other miRNAs of that experiment with the same target load (BH < 0.05, at least 5 "
             "targets; up to eight miRNAs per module). Bar = observed / expected number of targets in the experiment with the smallest p; label = targets in "
             "the module; experiments with a call / experiments that tested the pair. Red = module up in the AD models, blue = down; pale = module not "
             "preserved in the other cohorts; a dagger marks a call in a brain or neuron experiment. Modules without a call are not drawn. These are "
             "regulatory hypotheses: a miRNA that drives a module would be expected to change in the opposite direction, which only miRNA expression "
             "data can show.")


def mirna_expr():
    """C12: miRNA expression signatures of the AD models and of nicotine, and the nicotine x AD comparison at whole-brain level."""
    S, P = tsv("C12_mirna_signatures.tsv"), tsv("C12_mirna_pairs.tsv")
    if not len(S) or not os.path.exists(HERE + "C12_mirna_meta.tsv.gz"):
        return
    M = pd.read_csv(HERE + "C12_mirna_meta.tsv.gz", sep="\t")
    M["key"] = "L" + M.Level.astype(str) + " " + M.Signature
    k = dict(zip("L" + S.Level + " " + S.Signature, S.k))
    cols = [c for c in ["L2 mouse__HIPPOCAMPUS__AD__Amyloid", "L2 mouse__HIPPOCAMPUS__AD__Tau", "L2 mouse__HIPPOCAMPUS__AD__AD-all", "L2 mouse__CORTEX__AD__Amyloid",
                        "L2 mouse__CORTEX__AD__Tau", "L2 mouse__CORTEX__AD__AD-all", "L3 mouse__BRAIN__AD__AD-all", "L3 mouse__BRAIN__NIC__chronic",
                        "L3 mouse__BRAIN__NIC__withdrawal", "L1 mouse__MHb__NIC__Nic-withdrawal", "L1 mouse__IPN__NIC__Nic-withdrawal",
                        "L1 mouse__STR__NIC__Nic-withdrawal"] if c in k]
    Z = M.pivot(index="miRNA", columns="key", values="Z").reindex(columns=cols); Q = M.pivot(index="miRNA", columns="key", values="FDR").reindex(columns=cols)
    ad = [c for c in cols if "AD-all" in c and c.startswith("L2")]
    if not ad:
        return
    score = Z[ad].abs().where(Q[ad] < 0.05).max(axis=1).dropna().sort_values(ascending=False)
    rows = score.index[:35]
    rows = Z.loc[rows, ad].mean(axis=1).sort_values(ascending=False).index
    D = Z.loc[rows]; st = (Q.loc[rows] < 0.05)
    lab = [c.replace("mouse__", "").replace("__AD__", " ").replace("__NIC__", " nicotine ") + f" (k={k[c]})" for c in cols]
    D.columns = lab; st.columns = lab; D.index = [r.replace("mmu-", "") for r in D.index]; st.index = D.index
    fig, ax = plt.subplots(1, 2, figsize=(15, 8.5), gridspec_kw={"width_ratios": [1.25, 1]})
    fig.colorbar(heat(ax[0], D, "miRNAs changed in the AD models (BH < 0.05 in the hippocampus or cortex 'AD-all' signature)\n"
                      "combined Z in the AD and the nicotine miRNA signatures (* = BH < 0.05; grey = not measured)", vmax=6, star=st), ax=ax[0], shrink=0.5)
    ax[0].set_facecolor("#DDDDDD")
    a = M[M.key == "L3 mouse__BRAIN__AD__AD-all"].set_index("miRNA")
    colors = {"L3 mouse__BRAIN__NIC__chronic": "#4D4D4D", "L3 mouse__BRAIN__NIC__withdrawal": "#B2182B"}
    for key, c in colors.items():
        n = M[M.key == key].set_index("miRNA")
        common = a.index.intersection(n.index)
        if len(common) < 50:
            continue
        r = P[(P.Level == "3") & (P.Nicotine == key[3:]) & (P.AD == "mouse__BRAIN__AD__AD-all")] if len(P) else P
        rho = f"rho = {float(r.Spearman_rho.iloc[0]):+.2f}, p = {float(r.P_rho.iloc[0]):.2f}" if len(r) else ""
        ax[1].scatter(a.Z[common], n.Z[common], s=7, color=c, alpha=0.55, label=f"{key.split('__')[-1]} (k={k[key]}; {len(common)} miRNAs; {rho})")
    ax[1].axhline(0, color="k", lw=0.5); ax[1].axvline(0, color="k", lw=0.5)
    ax[1].set_xlabel("combined Z, AD models (whole brain, AD-all)"); ax[1].set_ylabel("combined Z, nicotine (whole brain)")
    ax[1].set_title("Nicotine x AD at the miRNA layer (level 3, exploratory:\nthe two arms share no tissue in the miRNA data)", fontsize=9)
    ax[1].legend(fontsize=7, loc="upper left", frameon=False)
    fig.tight_layout()
    save(fig, "16_mirna_expression.png", "miRNA layer B (protocol 9.12). Left: the miRNAs most changed in the AD-model miRNA signatures (hippocampus and cortex "
         "families, all AD classes together), with their combined Z in each AD and nicotine miRNA signature; red = higher than control, blue = lower; "
         "k = number of independent studies. Right: every miRNA measured in both arms at whole-brain level, AD models (x) against nicotine (y). "
         "The nicotine miRNA data come from the habenula, interpeduncular nucleus and striatum and the AD data from hippocampus and cortex, so this "
         "comparison is exploratory.")


def sensitivity():
    """C13: Spearman rho of every level-2 and level-3 pair in each sensitivity variant, and the leave-one-study-out range."""
    P, L = tsv("C13_sensitivity_pairs.tsv"), tsv("C13_sensitivity_loso.tsv")
    if not len(P):
        return
    num = lambda x: pd.to_numeric(x, errors="coerce")
    P = P.assign(rho=num(P.Spearman_Z), f1=num(P.F1_BH))
    P = P[P.Level.isin(["2", "3"])]
    P["row"] = "L" + P.Level + " " + P.Pair.str.replace("__NIC__", " ").str.replace("__x__", " x ").str.replace("__", " ")
    order = list(dict.fromkeys(P.Variant))
    rows = sorted(P[P.Variant == "primary"].row, key=lambda r: (r.split()[1], r))
    D = P.pivot(index="row", columns="Variant", values="rho").reindex(index=rows, columns=order)
    st = (P.pivot(index="row", columns="Variant", values="f1").reindex(index=rows, columns=order) >= 10)
    if len(L):
        L = L.assign(rho=num(L.Spearman_Z), row="L" + L.Level + " " + L.Pair.str.replace("__NIC__", " ").str.replace("__x__", " x ").str.replace("__", " "))
        g = L.groupby("row").rho
        D["leave-one-out: lowest"] = g.min().reindex(rows); D["leave-one-out: highest"] = g.max().reindex(rows)
    fig, ax = plt.subplots(figsize=(11, 0.24 * len(D) + 2.8))
    im = heat(ax, D, "Sensitivity analyses: Spearman rho of the nicotine and AD-model signatures, levels 2 and 3\n"
              "(* = at least 10 shared genes in F1; grey = pair not formed in that variant)", vmax=0.4, star=st)
    ax.set_facecolor("#DDDDDD")
    for i in range(D.shape[0]):
        for j in range(D.shape[1]):
            if pd.notna(D.values[i, j]):
                ax.text(j, i, f"{D.values[i, j]:+.2f}", ha="center", va="center", fontsize=5.5, color="#333333")
    fig.colorbar(im, ax=ax, shrink=0.4)
    fig.tight_layout()
    save(fig, "17_sensitivity.png", "Sensitivity analyses (protocol 9.14). Each row is a nicotine x AD-model pair of level 2 (tissue family) or level 3 "
         "(whole brain); each column is the analysis repeated with one change: sequencing or array cells only, nicotine exposure of at least 7 days, "
         "evidence tiers R-1 and R-2 only, without batch-flagged cells, adults only, without sex-confounded cells, without the strain-dependent genes. "
         "The last two columns give the lowest and highest rho when one study at a time is left out. Numbers are Spearman rho of the combined Z over "
         "all common genes; a star would mark a variant with at least 10 shared genes.")


def main():
    os.makedirs(REP, exist_ok=True)
    for f in glob.glob(REP + "*.png"):
        os.remove(f)
    S, O, Od = tsv("C7_signatures.tsv"), tsv("C8_overlap.tsv"), tsv("C8_overlap_deseq2.tsv")
    R5, R5b, Q = tsv("C5_summary.tsv"), tsv("C5b_deseq2_summary.tsv"), tsv("C4a_samples_qc.tsv")
    C = C7.cell_table()
    for step, fn in [("overview", lambda: overview(S, O, Od)), ("F1 scatter", lambda: scatter(O)), ("Venn", lambda: venn(O)),
                     ("volcano", lambda: volcano(C, R5)), ("voom v DESeq2", lambda: deseq2(R5b)), ("QC", lambda: qc(Q)),
                     ("pathways (F2, gene sets)", lambda: pathways(S)), ("levels 2 and 3 (secondary)", levels), ("H1 (rank-rank overlap, permutation)", rrho), ("replication", replication), ("network modules", network), ("miRNA targets in the modules", mirna), ("miRNA expression", mirna_expr), ("sensitivity analyses", sensitivity)]:
        print(step, flush=True)
        try:
            fn()
        except Exception as e:  # noqa: BLE001  one failing figure must not stop the report
            print("   FAILED:", step, e, flush=True)
    with open(REP + "README.md", "w") as h:
        h.write(f"# Rodent arm: figures of the latest run ({date.today()})\n\nDescriptive figures made by `analysis/rodent/C9_report.py` "
                "from the tables of this run (C4a, C5, C5b, C7, C8, C8b). Main results are in the TSV tables of `analysis/rodent/`.\n\n")
        for f, cap in FIGS:
            h.write(f"### {f[:-4]}\n{cap}\n\n![{f}]({f})\n\n")
    print(f"\nWritten: {REP} ({len(FIGS)} figures + README.md)")


if __name__ == "__main__":
    sys.exit(main())
