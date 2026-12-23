"""QC notebook of the nicotine stage (new start, 2026-11-18): count tables per comparison and the quality-control report.
Reads the per-sample results pushed by the counting notebooks (New_start/03_nicotine/results/samples/<run>/), the design sheet
(design_samples.tsv) and the gene table of the STAR index (results/genes.tsv.gz). Nothing is removed: every sample is only flagged;
the researcher decides on the flags before the differential-expression step.

Outputs (New_start/03_nicotine/results/):
  counts/<comparison>_featurecounts.tsv.gz   genes x samples, STAR + featureCounts counts
  counts/<comparison>_salmon.tsv.gz          genes x samples, salmon NumReads summed per gene, rounded
  counts/<comparison>_samples.tsv            the samples of the comparison: group, covariates, QC values, flags
  qc/qc_samples.tsv                           one row per sample: reads, trimming, mapping, assignment, sex from the data, outliers
  qc/QC_report.md + qc/figures/*.png          the report (tables and figures)
Flags (thresholds fixed here before any count was seen):
  LOWMAP      STAR uniquely mapped < 60 % or salmon mapping rate < 50 %
  LOWASSIGN   featureCounts assigned < 40 %
  LOWLIB      assigned read (pairs) < 5 million
  SEXCHECK    sex read from the data differs from the sex in the design sheet
  OUTLIER     median correlation with the other samples of the comparison below (median - 4 MAD) of the comparison
  METHODDIFF  Spearman correlation of salmon and featureCounts gene counts in the sample below 0.9
Run (QC notebook, from run.sh):   python New_start/03_nicotine/kaggle/assemble_qc.py"""
import glob, json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NIC = os.path.abspath(os.path.join(HERE, ".."))
RES = os.path.join(NIC, "results")
os.makedirs(os.path.join(RES, "counts"), exist_ok=True); os.makedirs(os.path.join(RES, "qc", "figures"), exist_ok=True)

design = pd.read_csv(os.path.join(NIC, "design_samples.tsv"), sep="\t", dtype=str).fillna("")
genes = pd.read_csv(os.path.join(RES, "genes.tsv.gz"), sep="\t").set_index("gene_id")
SEXG = {"Xist": "F", "Ddx3y": "M", "Eif2s3y": "M", "Kdm5d": "M", "Uty": "M"}
sex_ids = {n: genes.index[genes.gene_name == n].tolist() for n in SEXG}

def read_sample(run):
    d = os.path.join(RES, "samples", run)
    if not os.path.exists(os.path.join(d, "qc.json")):
        return None
    qc = json.load(open(os.path.join(d, "qc.json")))
    fc = pd.read_csv(os.path.join(d, "featurecounts.tsv.gz"), sep="\t").set_index("gene_id")["count"]
    sa = pd.read_csv(os.path.join(d, "salmon_gene.tsv.gz"), sep="\t").set_index("gene_id")["NumReads"].round().astype(int)
    return qc, fc, sa

def logcpm(m):
    return np.log2(m / m.sum(axis=0) * 1e6 + 1)

rows, mats = [], {}
for run in design.Run.unique():
    r = read_sample(run)
    if r is None:
        rows.append(dict(Run=run, Status="not counted yet")); continue
    qc, fc, sa = r
    mats[run] = (fc, sa)
    lc = logcpm(fc.to_frame())
    expr = {n: float(lc.reindex(ids).max().iloc[0]) if ids else np.nan for n, ids in sex_ids.items()}
    y = np.nanmean([expr[n] for n in SEXG if SEXG[n] == "M"])
    sex = "female" if expr["Xist"] - y > 2 else ("male" if y - expr["Xist"] > 2 else "unclear")
    common = fc.index.intersection(sa.index)
    rho = pd.Series(fc[common]).rank().corr(pd.Series(sa[common]).rank())
    rows.append(dict(Run=run, Status="counted", **{k: qc.get(k) for k in ("Reads_in", "Reads_after_fastp", "Q30_after", "Duplication",
                     "Salmon_mapping_rate", "Library_type", "STAR_unique_pct", "STAR_multi_pct", "featureCounts_assigned_pct",
                     "featureCounts_assigned", "Total_min")},
                     Xist_log2cpm=round(expr["Xist"], 2), Ychr_log2cpm=round(y, 2), Sex_from_data=sex, Salmon_vs_featureCounts_rho=round(rho, 3)))
Q = pd.DataFrame(rows)
D = design.merge(Q, on="Run", how="left")

flags = {}
def flag(run, f):
    flags.setdefault(run, []).append(f)
for _, r in D[D.Status == "counted"].iterrows():
    if (r.STAR_unique_pct or 0) < 60 or (r.Salmon_mapping_rate or 0) < 50: flag(r.Run, "LOWMAP")
    if (r.featureCounts_assigned_pct or 0) < 40: flag(r.Run, "LOWASSIGN")
    if (r.featureCounts_assigned or 0) < 5e6: flag(r.Run, "LOWLIB")
    if r.Sex in ("male", "female") and r.Sex_from_data in ("male", "female") and r.Sex != r.Sex_from_data: flag(r.Run, "SEXCHECK")
    if (r.Salmon_vs_featureCounts_rho or 1) < 0.9: flag(r.Run, "METHODDIFF")

# per comparison: count tables, outliers, PCA
pca_files = []
for comp, y in D.groupby("Comparison", sort=False):
    done = y[y.Status == "counted"]
    if len(done) < 3:
        continue
    fcm = pd.concat({r: mats[r][0] for r in done.Run}, axis=1).fillna(0).astype(int)
    sam = pd.concat({r: mats[r][1] for r in done.Run}, axis=1).fillna(0).astype(int)
    fcm.to_csv(os.path.join(RES, "counts", f"{comp}_featurecounts.tsv.gz"), sep="\t")
    sam.to_csv(os.path.join(RES, "counts", f"{comp}_salmon.tsv.gz"), sep="\t")
    lc = logcpm(fcm)
    top = lc.loc[lc.mean(axis=1).sort_values(ascending=False).index[:2000]]
    cv = top.corr().to_numpy(copy=True); np.fill_diagonal(cv, np.nan)
    med = pd.Series(np.nanmedian(cv, axis=0), index=top.columns)
    mad = (med - med.median()).abs().median()
    for run in med.index[med < med.median() - 4 * max(mad, 1e-3)]:
        flag(run, "OUTLIER")
    D.loc[D.Run.isin(med.index) & (D.Comparison == comp), "Median_corr"] = D.Run.map(med.round(4))
    # PCA (2000 most expressed genes, centred)
    X = (top.T - top.T.mean()).values
    u, s, vt = np.linalg.svd(X, full_matrices=False); pc = u[:, :2] * s[:2]; var = s ** 2 / (s ** 2).sum()
    fig, ax = plt.subplots(figsize=(5, 4))
    for grp, col in (("treated", "#d95f02"), ("control", "#1b9e77")):
        idx = [i for i, r in enumerate(top.columns) if done.set_index("Run").Group[r] == grp]
        ax.scatter(pc[idx, 0], pc[idx, 1], c=col, label=grp, s=40)
    for i, r in enumerate(top.columns):
        ax.annotate(done.set_index("Run").Sample[r], (pc[i, 0], pc[i, 1]), fontsize=6)
    ax.set_xlabel(f"PC1 ({var[0]:.0%})"); ax.set_ylabel(f"PC2 ({var[1]:.0%})"); ax.set_title(comp, fontsize=9); ax.legend(fontsize=7)
    fn = f"pca_{comp}.png"; fig.tight_layout(); fig.savefig(os.path.join(RES, "qc", "figures", fn), dpi=150); plt.close(fig)
    pca_files.append((comp, fn))

D["Flags"] = D.Run.map(lambda r: ", ".join(flags.get(r, [])))
# smokingMouse pregnancy (written by smokingmouse_coldata.sh, if it ran)
pf = os.path.join(RES, "qc", "smokingmouse_coldata.tsv")
if os.path.exists(pf):
    cd = pd.read_csv(pf, sep="\t", dtype=str)
    pcol = [c for c in cd.columns if "preg" in c.lower()]
    key = None
    for c in cd.columns:
        vals = set(cd[c].astype(str).str.replace("Sample_", "", regex=False))
        if len(vals & set(D.Sample)) >= 10:
            key = c; break
    if pcol and key:
        m = dict(zip(cd[key].astype(str).str.replace("Sample_", "", regex=False), cd[pcol[0]]))
        D["Pregnancy"] = np.where(D.Comparison.str.startswith("PRJNA1175674"), D.Sample.map(m).fillna("not found"), D.get("Pregnancy", ""))
D.to_csv(os.path.join(RES, "qc", "qc_samples.tsv"), sep="\t", index=False)
for comp, y in D[D.Status == "counted"].groupby("Comparison", sort=False):
    y.to_csv(os.path.join(RES, "counts", f"{comp}_samples.tsv"), sep="\t", index=False)

# overview figure: mapping and assignment per sample
c = D[D.Status == "counted"]
if len(c):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, col, lab in zip(axes, ["STAR_unique_pct", "featureCounts_assigned_pct", "Salmon_mapping_rate"],
                            ["STAR uniquely mapped (%)", "featureCounts assigned (%)", "salmon mapping rate (%)"]):
        for i, (comp, y) in enumerate(c.groupby("Comparison", sort=False)):
            ax.scatter([i] * len(y), y[col].astype(float), s=12)
        ax.set_xticks(range(c.Comparison.nunique())); ax.set_xticklabels(c.Comparison.unique(), rotation=90, fontsize=6); ax.set_title(lab, fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "qc", "figures", "mapping_overview.png"), dpi=150); plt.close(fig)

# report
L = ["# Nicotine stage: quality control of the counted samples", "",
     f"Samples in the design: {D.Run.nunique()}; counted: {(D.Status == 'counted').sum()}; not counted yet: {(D.Status != 'counted').sum()}.", "",
     "Flags (nothing is removed; thresholds fixed before any count was seen): LOWMAP (STAR unique < 60 % or salmon < 50 %), "
     "LOWASSIGN (featureCounts assigned < 40 %), LOWLIB (< 5 million assigned), SEXCHECK (sex from the data differs from the design), "
     "OUTLIER (median correlation below median - 4 MAD of its comparison), METHODDIFF (salmon v featureCounts rho < 0.9).", "",
     "## Per comparison", "", "| Comparison | Counted (treated v control) | Median STAR unique % | Median assigned % | Median salmon % | Sex from the data | Flagged samples |",
     "|---|---|---|---|---|---|---|"]
for comp, y in D.groupby("Comparison", sort=False):
    z = y[y.Status == "counted"]
    sx = ", ".join(f"{k} {v}" for k, v in z.Sex_from_data.value_counts().items())
    L.append(f"| {comp} | {(z.Group == 'treated').sum()} v {(z.Group == 'control').sum()} | {z.STAR_unique_pct.astype(float).median():.1f} | "
             f"{z.featureCounts_assigned_pct.astype(float).median():.1f} | {z.Salmon_mapping_rate.astype(float).median():.1f} | {sx} | "
             f"{', '.join(f'{s} ({f})' for s, f in zip(z.Sample, z.Flags) if f) or '-'} |")
L += ["", "## Sex of the animals (from Xist and Y-chromosome genes) by group", "", "| Comparison | Group | Sex from the data |", "|---|---|---|"]
for (comp, grp), z in D[D.Status == "counted"].groupby(["Comparison", "Group"], sort=False):
    L.append(f"| {comp} | {grp} | {', '.join(f'{k} {v}' for k, v in z.Sex_from_data.value_counts().items())} |")
if "Pregnancy" in D:
    z = D[D.Comparison.str.startswith("PRJNA1175674")]
    L += ["", "## smokingMouse: pregnancy by group", "", "| Comparison | Group | Pregnancy |", "|---|---|---|"]
    for (comp, grp), w in z.groupby(["Comparison", "Group"], sort=False):
        L.append(f"| {comp} | {grp} | {', '.join(f'{k} {v}' for k, v in w.Pregnancy.value_counts().items())} |")
L += ["", "## Figures", "", "![mapping](figures/mapping_overview.png)", ""] + [f"### {c}\n\n![pca](figures/{f})\n" for c, f in pca_files]
L += ["", "Per-sample values: qc_samples.tsv. Count tables: ../counts/."]
open(os.path.join(RES, "qc", "QC_report.md"), "w").write("\n".join(L))
print("\n".join(L[:40]))
