"""DEG stage of the nicotine side: report of run_de.R (descriptive only; no new test).
Primary result = STAR + featureCounts with DESeq2 (the method of the supervisor's file); the other three combinations show how stable
each DEG is (column Methods = in how many of the four combinations the gene has adjusted p < 0.05).
Outputs (New_start/03_nicotine/de/results/): DEG_report.md, DEG_lists.xlsx (one sheet per analysis: the primary DEGs with the values of
all four combinations), figures/volcano_<analysis>.png, figures/deg_counts.png.
Run (Kaggle, after run_de.R):   python New_start/03_nicotine/de/summarize_de.py"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(DE, "results"); FIG = os.path.join(RES, "figures")
os.makedirs(FIG, exist_ok=True)
A = pd.read_csv(os.path.join(DE, "de_analyses.tsv"), sep="\t", dtype=str).fillna("")
SUM = pd.read_csv(os.path.join(RES, "de_summary.tsv"), sep="\t")
COMBOS = [("featurecounts", "DESeq2"), ("featurecounts", "limma-voom"), ("salmon", "DESeq2"), ("salmon", "limma-voom")]

def load(an, src, m):
    p = os.path.join(RES, an, f"{src}_{m}.tsv.gz")
    return pd.read_csv(p, sep="\t").set_index("gene_id") if os.path.exists(p) else None

def md(df):
    """Markdown table without the tabulate package."""
    h = "| " + " | ".join(map(str, df.columns)) + " |\n|" + "---|" * len(df.columns)
    return h + "".join("\n| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in df.itertuples(index=False))

lists = {}; rows = []
for _, a in A.iterrows():
    t = {c: load(a.Analysis, *c) for c in COMBOS}
    if t[COMBOS[0]] is None:
        continue
    prim = t[COMBOS[0]]
    sig = {c: set(d.index[d.padj < 0.05]) if d is not None else set() for c, d in t.items()}
    allg = set().union(*sig.values())
    k = pd.Series({g: sum(g in s for s in sig.values()) for g in allg}, dtype=int)
    # agreement of the primary log2 fold changes with the other combinations (Spearman, genes in both)
    agree = {}
    for c in COMBOS[1:]:
        if t[c] is not None:
            com = prim.index.intersection(t[c].index)
            agree[f"{c[0]}+{c[1]}"] = round(prim.log2FC[com].rank().corr(t[c].log2FC[com].rank()), 3)
    rows.append(dict(Analysis=a.Analysis, Set=a.Set, Tissue=a.Tissue, Primary_DEG=len(sig[COMBOS[0]]),
                     In_all_4=int((k == 4).sum()), In_3plus=int((k >= 3).sum()), Any_method=len(allg),
                     **{f"rho_{n}": v for n, v in agree.items()}))
    # list: primary DEGs + genes significant in at least 3 of 4 combinations
    genes = sorted(sig[COMBOS[0]] | set(k.index[k >= 3]), key=lambda g: prim.pvalue.get(g, 1))
    L = pd.DataFrame(index=genes)
    L["gene_name"] = [prim.gene_name.get(g, "") for g in genes]
    L["Methods"] = [int(k.get(g, 0)) for g in genes]
    for c in COMBOS:
        d = t[c]
        if d is None:
            continue
        n = f"{'STAR' if c[0] == 'featurecounts' else 'salmon'}_{c[1]}"
        L[f"{n}_log2FC"] = d.log2FC.reindex(genes).round(3); L[f"{n}_padj"] = d.padj.reindex(genes)
    lists[a.Analysis] = L
    # volcano of the primary result
    fig, ax = plt.subplots(figsize=(5, 4))
    p = prim.dropna(subset=["pvalue"]); s = p.padj < 0.05
    ax.scatter(p.log2FC[~s], -np.log10(p.pvalue[~s]), s=3, c="#bbbbbb")
    ax.scatter(p.log2FC[s & (p.log2FC > 0)], -np.log10(p.pvalue[s & (p.log2FC > 0)]), s=5, c="#d62728", label="up")
    ax.scatter(p.log2FC[s & (p.log2FC < 0)], -np.log10(p.pvalue[s & (p.log2FC < 0)]), s=5, c="#1f77b4", label="down")
    for g in p[s].head(12).index:
        ax.annotate(p.gene_name[g], (p.log2FC[g], -np.log10(p.pvalue[g])), fontsize=6)
    ax.set_xlabel("log2 fold change (treated v control)"); ax.set_ylabel("-log10 p")
    ax.set_title(f"{a.Analysis}: {int(s.sum())} DEG (FDR < 0.05)\nSTAR + featureCounts, DESeq2", fontsize=8)
    if s.any(): ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, f"volcano_{a.Analysis}.png"), dpi=150); plt.close(fig)

C = pd.DataFrame(rows)
with pd.ExcelWriter(os.path.join(RES, "DEG_lists.xlsx")) as w:
    SUM.to_excel(w, sheet_name="Summary_all_methods", index=False)
    C.to_excel(w, sheet_name="Agreement", index=False)
    for an, L in lists.items():
        L.reset_index().rename(columns={"index": "gene_id"}).to_excel(w, sheet_name=an[:31], index=False)

# bar chart of the DEG numbers
P = SUM[(SUM.Counts == "featurecounts") & (SUM.Method == "DESeq2")].set_index("Analysis").reindex(A.Analysis)
fig, ax = plt.subplots(figsize=(9, 4))
ax.bar(range(len(P)), P.Up, color="#d62728", label="up"); ax.bar(range(len(P)), -P.Down, color="#1f77b4", label="down")
ax.set_xticks(range(len(P))); ax.set_xticklabels(P.index, rotation=60, ha="right", fontsize=7); ax.axhline(0, c="k", lw=0.5)
ax.set_ylabel("DEG (FDR < 0.05)"); ax.set_title("Primary result: STAR + featureCounts, DESeq2", fontsize=9); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "deg_counts.png"), dpi=150); plt.close(fig)

M = ["# Nicotine side: differentially expressed genes (DEG)", "",
     "DEG = adjusted p < 0.05 (Benjamini-Hochberg). Primary result: STAR + featureCounts with DESeq2. Methods = in how many of the four "
     "combinations (STAR or salmon counts x DESeq2 or limma-voom) a gene is a DEG.", "",
     "## DEG numbers, all four combinations", "",
     "| Analysis | Set | n (treated v control) | Covariates | STAR+DESeq2 (up/down) | STAR+voom | salmon+DESeq2 | salmon+voom |", "|---|---|---|---|---|---|---|---|"]
for _, a in A.iterrows():
    z = SUM[SUM.Analysis == a.Analysis].set_index(["Counts", "Method"])
    if z.empty:
        M.append(f"| {a.Analysis} | {a.Set} | failed | | | | | |"); continue
    f = lambda c: (f"{int(z.loc[c, 'DEG_FDR05'])} ({int(z.loc[c, 'Up'])}/{int(z.loc[c, 'Down'])})" if c in z.index else "-")
    r0 = z.iloc[0]
    M.append(f"| {a.Analysis} | {a.Set} | {r0.n_treated} v {r0.n_control} | {r0.Covariates_used if isinstance(r0.Covariates_used, str) else '-'} | "
             f"{f(('featurecounts', 'DESeq2'))} | {f(('featurecounts', 'limma-voom'))} | {f(('salmon', 'DESeq2'))} | {f(('salmon', 'limma-voom'))} |")
M += ["", "## Stability across methods", "", md(C), "",
      "rho = Spearman correlation of the log2 fold changes of the primary result with each other combination (genes in both).", "",
      "## Top primary DEGs per analysis", ""]
for an, L in lists.items():
    top = L[L.get("STAR_DESeq2_padj", pd.Series(dtype=float)) < 0.05].head(15)
    if len(top):
        M.append(f"**{an}:** " + ", ".join(f"{n} ({fc:+.2f}, {k}/4)" for n, fc, k in zip(top.gene_name, top.STAR_DESeq2_log2FC, top.Methods)))
        M.append("")
M += ["## Figures", "", "![DEG numbers](figures/deg_counts.png)", ""] + [f"![{a}](figures/volcano_{a}.png)" for a in A.Analysis]
open(os.path.join(RES, "DEG_report.md"), "w").write("\n".join(M))
print("\n".join(M[:40]))
