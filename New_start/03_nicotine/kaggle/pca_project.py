"""PCA of one nicotine project, made the standard DESeq2 way (for the supervisor's request of 2026-11-22: "PCA plots of project 1").
Method (as DESeq2 vst + plotPCA): STAR + featureCounts gene counts -> variance stabilising transformation (pydeseq2 vst, blind to the
groups) -> the 500 genes of highest variance -> PCA (centred, not scaled). Done separately for every set of samples shown.
Pages of the PDF:
  1  each tissue, all its samples (both experiments: CPP and withdrawal, nicotine and saline)
  2  each comparison analysed for DEG (the samples of that comparison only)
  3  all samples of the project, coloured by tissue (check that the tissues separate)
  4  the 10 genes with the largest loadings on PC1 and PC2 of each plot of pages 1 and 2
Output: results/qc/pca_<project>/<project>_PCA.pdf, one PNG per plot, pca_coordinates.tsv, pca_top_genes.tsv
Run:    python New_start/03_nicotine/kaggle/pca_project.py PRJNA1533848 [CPP]
        (optional 2nd argument: keep only that experiment; output then in results/qc/pca_<project>_<experiment>/)"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference

PROJ = sys.argv[1] if len(sys.argv) > 1 else "PRJNA1533848"
EXP = sys.argv[2] if len(sys.argv) > 2 else ""
NIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CNT = os.path.join(NIC, "results", "counts")
OUT = os.path.join(NIC, "results", "qc", f"pca_{PROJ}" + (f"_{EXP}" if EXP else "")); os.makedirs(OUT, exist_ok=True)
G = pd.read_csv(os.path.join(NIC, "results", "genes.tsv.gz"), sep="\t", dtype=str).set_index("gene_id").gene_name
NTOP = 500

comps = sorted(f[:-len("_samples.tsv")] for f in os.listdir(CNT) if f.startswith(PROJ + "_") and f.endswith("_samples.tsv")
               and (not EXP or f[:-len("_samples.tsv")].endswith("_" + EXP)))
S, C = [], []
for c in comps:
    s = pd.read_csv(os.path.join(CNT, f"{c}_samples.tsv"), sep="\t", dtype=str)
    s["Experiment"] = c[len(PROJ) + 1:].split("_", 1)[1]; s["Tissue"] = c[len(PROJ) + 1:].split("_", 1)[0]
    S.append(s); C.append(pd.read_csv(os.path.join(CNT, f"{c}_featurecounts.tsv.gz"), sep="\t", index_col=0))
S = pd.concat(S).drop_duplicates("Run").set_index("Run")
C = pd.concat(C, axis=1); C = C.loc[:, ~C.columns.duplicated()][S.index]
S["Label"] = S.Experiment + " " + S.Group.map({"treated": "nicotine", "control": "saline"})
COL = {}
for e, pair in zip(sorted(S.Experiment.unique()), [("#d62728", "#1f77b4"), ("#ff7f0e", "#2ca02c"), ("#9467bd", "#8c564b")]):
    COL[f"{e} nicotine"], COL[f"{e} saline"] = pair
MARK = {t: m for t, m in zip(sorted(S.Tissue.unique()), "o^sD")}
inf = DefaultInference(n_cpus=4)


def pca(runs):
    """VST (blind) on the given samples, top NTOP variable genes, PCA. Returns coordinates, variance fractions, loadings."""
    cnt = C[runs]; cnt = cnt[cnt.sum(axis=1) > 0]
    meta = pd.DataFrame({"x": ["a"] * len(runs)}, index=runs)
    dds = DeseqDataSet(counts=cnt.T.astype(int), metadata=meta, design="~1", inference=inf, quiet=True)
    dds.fit_size_factors(); dds.vst(use_design=False)
    v = pd.DataFrame(dds.layers["vst_counts"], index=runs, columns=cnt.index)
    top = v.var().sort_values(ascending=False).index[:NTOP]
    X = v[top] - v[top].mean()
    u, s, vt = np.linalg.svd(X.values, full_matrices=False)
    return pd.DataFrame(u * s, index=runs).iloc[:, :3], s ** 2 / (s ** 2).sum(), pd.DataFrame(vt[:3].T, index=top)


def draw(ax, runs, title, colour_by="Label"):
    pc, var, load = pca(runs)
    for r in runs:
        lab = S.Label[r] if colour_by == "Label" else S.Tissue[r]
        c = COL[lab] if colour_by == "Label" else {"HIP": "#1b9e77", "PFC": "#7570b3"}.get(lab, "k")
        ax.scatter(pc.loc[r, 0], pc.loc[r, 1], c=c, marker=MARK[S.Tissue[r]], s=45, edgecolor="k", lw=0.4, label=lab)
        ax.annotate(S.Sample[r].replace("_HIP", "").replace("_PFC", "") if colour_by == "Label" else S.Sample[r],
                    (pc.loc[r, 0], pc.loc[r, 1]), fontsize=6, xytext=(3, 3), textcoords="offset points")
    h, l = ax.get_legend_handles_labels(); u = dict(zip(l, h))
    ax.legend(u.values(), u.keys(), fontsize=6.5, loc="best", framealpha=0.7)
    ax.set_xlabel(f"PC1 ({var[0]:.0%} of variance)", fontsize=8); ax.set_ylabel(f"PC2 ({var[1]:.0%} of variance)", fontsize=8)
    ax.set_title(title + f"\n{len(runs)} samples; VST, top {NTOP} variable genes", fontsize=9); ax.tick_params(labelsize=7)
    ax.axhline(0, c="#dddddd", lw=0.5, zorder=0); ax.axvline(0, c="#dddddd", lw=0.5, zorder=0)
    return pc, var, load


coords, tops = [], []
TAG = PROJ + (f"_{EXP}" if EXP else "")
pdf = PdfPages(os.path.join(OUT, f"{TAG}_PCA.pdf"))
note = (f"{PROJ}. Counts: STAR 2.7.11b + featureCounts (GRCm39, Ensembl 112). Transformation: DESeq2 variance stabilising transformation "
        f"(blind), the {NTOP} most variable genes, PCA on centred values (as DESeq2 plotPCA).")


def save(fig, name):
    fig.text(0.01, 0.005, note, fontsize=6.5, color="#555555", wrap=True)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); pdf.savefig(fig); fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=150); plt.close(fig)


def add_top(name, var, load):
    for k in (0, 1):
        l = load[k].abs().sort_values(ascending=False).head(10)
        tops.append(dict(Plot=name, PC=f"PC{k + 1} ({var[k]:.0%})",
                         Genes=", ".join(f"{G.get(g, g)} ({'+' if load.loc[g, k] > 0 else '-'})" for g in l.index)))


# page 1: each tissue, all samples
tis = sorted(S.Tissue.unique())
fig, axs = plt.subplots(1, len(tis), figsize=(6.2 * len(tis), 5.4), squeeze=False)
for ax, t in zip(axs[0], tis):
    runs = list(S.index[S.Tissue == t]); pc, var, load = draw(ax, runs, f"{PROJ}: {t}, " + (f"{EXP} (nicotine v saline)" if EXP else "all samples"))
    coords.append(pc.assign(Plot=f"{t}_all")); add_top(f"{t}, " + (EXP or "all samples"), var, load)
fig.suptitle(f"{PROJ}: PCA per tissue" + (f", {EXP} samples only" if EXP else " (all experiments)"), fontsize=11, weight="bold")
save(fig, f"{TAG}_PCA_per_tissue")
# page 2: each analysed comparison (with one experiment it equals page 1: skipped)
n = len(comps) if not EXP else 0; ncol = 2; nrow = max(1, int(np.ceil(n / ncol)))
fig, axs = plt.subplots(nrow, ncol, figsize=(12.4, 5.2 * nrow), squeeze=False)
for ax, c in zip(axs.flat, comps[:n]):
    t, e = c[len(PROJ) + 1:].split("_", 1)
    runs = list(S.index[(S.Tissue == t) & (S.Experiment == e)]); pc, var, load = draw(ax, runs, f"{c}")
    coords.append(pc.assign(Plot=c)); add_top(c, var, load)
for ax in list(axs.flat)[n:]:
    ax.axis("off")
if n:
    fig.suptitle(f"{PROJ}: PCA of each comparison analysed for DEG", fontsize=11, weight="bold"); save(fig, f"{TAG}_PCA_per_comparison")
else:
    plt.close(fig)
# page 3: whole project by tissue
fig, ax = plt.subplots(figsize=(7.5, 6))
pc, var, _ = draw(ax, list(S.index), f"{PROJ}: all {EXP} samples".replace("  ", " "), colour_by="Tissue"); coords.append(pc.assign(Plot="all"))
fig.suptitle(f"{PROJ}: PCA of all samples (tissue check)", fontsize=11, weight="bold"); save(fig, f"{TAG}_PCA_all_samples")
# page 4: top genes
T = pd.DataFrame(tops)
fig, ax = plt.subplots(figsize=(11.7, 8.3)); ax.axis("off")
txt = [f"{PROJ}: genes with the largest loadings on PC1 and PC2 (sign = direction on the axis)", ""]
for _, r in T.iterrows():
    txt += [f"{r.Plot}  {r.PC}:", "   " + r.Genes, ""]
ax.text(0, 1, "\n".join(txt), va="top", fontsize=8, family="monospace")
pdf.savefig(fig); plt.close(fig); pdf.close()
P = pd.concat(coords).rename(columns={0: "PC1", 1: "PC2", 2: "PC3"})
P.insert(0, "Sample", S.Sample.reindex(P.index).values)
P.round(3).to_csv(os.path.join(OUT, "pca_coordinates.tsv"), sep="\t", index_label="Run")
T.to_csv(os.path.join(OUT, "pca_top_genes.tsv"), sep="\t", index=False)
print(T.to_string())
