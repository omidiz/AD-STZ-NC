"""Read quality before and after trimming, per project (nicotine side; for the supervisor's request of 2026-11-20).
Source: the fastp JSON of every sample (results/samples/<run>/fastp.json, written by quantify.py). fastp computes the same
per-position metrics as FastQC (mean quality, base / GC / N content, length) on the raw reads and again on the trimmed reads.
One page per project:
  A  mean Phred quality per position, before (grey) and after (colour) trimming, read 1 (and read 2 if paired-end)
  B  GC % per position, before and after
  C  N % per position, before trimming
  D  per sample: % of reads in which an adapter was found and cut, % of reads kept
  E  per sample: mean read length before and after
  F  text: adapter sequence(s) detected, fastp settings, totals
Output: results/qc/multiqc/<project>_before_after_trim.pdf and .png (the PDF page is put in front of the MultiQC pages
        in <project>_QC_report.pdf; see results/qc/multiqc/README.md)
Run:   python New_start/03_nicotine/kaggle/fastp_before_after.py"""
import json
import os
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

NIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(NIC, "results", "qc", "multiqc"); os.makedirs(OUT, exist_ok=True)
R = pd.read_csv(os.path.join(NIC, "kaggle", "runs.tsv"), sep="\t", dtype=str)
R["Project"] = R.Comparison.str.split("_").str[0]
R = R.drop_duplicates("Run")


def curve(d, key, metric):
    c = d[key]["quality_curves" if metric == "mean" else "content_curves"][metric]
    return np.asarray(c, float) * (1 if metric == "mean" else 100)


for proj, g in R.groupby("Project", sort=False):
    J = {}
    for _, r in g.iterrows():
        p = os.path.join(NIC, "results", "samples", r.Run, "fastp.json")
        if os.path.exists(p):
            J[r.Run] = (r.Sample, json.load(open(p)))
    if not J:
        continue
    paired = any("read2_before_filtering" in d for _, d in J.values())
    reads = ["read1", "read2"] if paired else ["read1"]
    fig = plt.figure(figsize=(16.5, 11.7 if paired else 8.6))   # A4 landscape scale
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1 if paired else 0.001, 1.15], hspace=0.45 if paired else 0.3, wspace=0.25)
    fig.suptitle(f"{proj}: read quality before and after trimming (fastp 1.4.0; {len(J)} runs, "
                 f"{'paired-end' if paired else 'single-end'})", fontsize=13, weight="bold")
    # A, B, C
    for col, (metric, title, ylab) in enumerate([("mean", "A  Mean quality per position", "Phred score"),
                                                   ("GC", "B  GC content per position", "GC %"),
                                                   ("N", "C  N content per position (raw reads)", "N %")]):
        for row, rd in enumerate(reads[:2] if col < 2 else reads[:1]):
            ax = fig.add_subplot(gs[row, col]) if (col < 2 or row == 0) else None
            if ax is None:
                continue
            for _, d in J.values():
                if f"{rd}_before_filtering" not in d:
                    continue
                b = curve(d, f"{rd}_before_filtering", metric)
                ax.plot(np.arange(1, len(b) + 1), b, c="#9e9e9e", lw=0.7, alpha=0.7)
                if metric != "N":
                    a = curve(d, f"{rd}_after_filtering", metric)
                    ax.plot(np.arange(1, len(a) + 1), a, c="#1f77b4", lw=0.7, alpha=0.7)
            if metric == "mean":
                ax.axhspan(0, 20, color="#f8d7da", zorder=0); ax.axhspan(20, 28, color="#fff3cd", zorder=0)
                ax.axhspan(28, 42, color="#d4edda", zorder=0); ax.set_ylim(0, 42)
            if metric == "GC":
                ax.set_ylim(0, 100)
            if metric == "N":
                ax.set_ylim(0, max(1.0, ax.get_ylim()[1]))
            ax.set_title(f"{title}, {rd.replace('read', 'read ')}", fontsize=9, loc="left")
            ax.set_xlabel("position in read (bp)", fontsize=8); ax.set_ylabel(ylab, fontsize=8); ax.tick_params(labelsize=7)
            if metric != "N":
                ax.plot([], [], c="#9e9e9e", label="before trimming"); ax.plot([], [], c="#1f77b4", label="after trimming")
                ax.legend(fontsize=7, loc="lower left")
    if not paired:   # the free cells of row 2
        fig.add_subplot(gs[1, 0]).axis("off"); fig.add_subplot(gs[1, 1]).axis("off")
    fig.add_subplot(gs[1, 2]).axis("off")
    # D and E
    rows = []
    for run, (smp, d) in J.items():
        tot = d["summary"]["before_filtering"]["total_reads"]
        ac = d.get("adapter_cutting") or {}
        rows.append(dict(label=f"{smp} ({run})",
                         adapter=100 * ac.get("adapter_trimmed_reads", 0) / tot,
                         kept=100 * d["filtering_result"]["passed_filter_reads"] / tot,
                         len_b=d["summary"]["before_filtering"]["read1_mean_length"],
                         len_a=d["summary"]["after_filtering"]["read1_mean_length"]))
    T = pd.DataFrame(rows)
    y = np.arange(len(T))
    ax = fig.add_subplot(gs[2, 0])
    ax.barh(y - 0.2, T.adapter, height=0.4, color="#d62728", label="reads with adapter cut")
    ax.barh(y + 0.2, T.kept, height=0.4, color="#2ca02c", label="reads kept")
    ax.set_yticks(y); ax.set_yticklabels(T.label, fontsize=max(3.5, 7 - len(T) / 12)); ax.invert_yaxis()
    ax.set_xlim(0, 100); ax.set_xlabel("% of raw reads", fontsize=8); ax.tick_params(axis="x", labelsize=7)
    ax.set_title("D  Adapters cut and reads kept, per sample", fontsize=9, loc="left"); ax.legend(fontsize=7, loc="lower right")
    ax = fig.add_subplot(gs[2, 1])
    ax.barh(y - 0.2, T.len_b, height=0.4, color="#9e9e9e", label="before")
    ax.barh(y + 0.2, T.len_a, height=0.4, color="#1f77b4", label="after")
    ax.set_yticks(y); ax.set_yticklabels([]); ax.invert_yaxis()
    ax.set_xlabel("mean read-1 length (bp)", fontsize=8); ax.tick_params(axis="x", labelsize=7)
    ax.set_title("E  Mean read length, per sample", fontsize=9, loc="left"); ax.legend(fontsize=7, loc="lower right")
    # F
    seqs = Counter()
    for _, d in J.values():
        ac = d.get("adapter_cutting") or {}
        for k in ("read1_adapter_sequence", "read2_adapter_sequence"):
            if ac.get(k) and ac[k] != "unspecified":
                seqs[ac[k]] += 1
    tb = sum(d["summary"]["before_filtering"]["total_reads"] for _, d in J.values())
    ta = sum(d["summary"]["after_filtering"]["total_reads"] for _, d in J.values())
    q30b = np.mean([d["summary"]["before_filtering"]["q30_rate"] for _, d in J.values()]) * 100
    q30a = np.mean([d["summary"]["after_filtering"]["q30_rate"] for _, d in J.values()]) * 100
    known = {"GATCGGAAGAGC": "Illumina TruSeq", "CTGTCTCTTATA": "Nextera", "AAGTCGGAGGCCAAGCGGTC": "MGI/BGI",
             "AAGTCGGATCGTAGCCATGTCGTTC": "MGI/BGI"}
    lines = [f"Runs: {len(J)}   raw reads: {tb / 1e6:,.0f} M   kept: {ta / 1e6:,.0f} M ({100 * ta / tb:.2f} %)",
             f"Q30 bases: {q30b:.1f} % before, {q30a:.1f} % after (mean of samples)",
             f"Reads with adapter cut: median {T.adapter.median():.1f} % (range {T.adapter.min():.1f}-{T.adapter.max():.1f} %)",
             "", "Adapter sequence(s) detected by fastp (runs):"]
    for s, n in seqs.most_common(4):
        name = next((v for k, v in known.items() if k in s[:20]), "")
        lines.append(f"  {s[:34]}{'...' if len(s) > 34 else ''}  {name}  ({n})")
    if not seqs:
        lines.append("  none named; " + ("cut by read-pair overlap analysis" if paired else "no adapter found"))
    lines += ["", "fastp settings: adapter auto-detection" + (" (--detect_adapter_for_pe, read-pair overlap)" if paired else ""),
              "  quality filter: base Q < 15 unqualified; read removed if > 40 % unqualified bases,",
              "  > 5 N bases, or < 15 bp after trimming; polyG trimming on NovaSeq/NextSeq data.",
              "Grey = raw reads (as FastQC would see them); blue = after trimming.",
              "Plot background in A: green Q >= 28, yellow 20-28, red < 20 (FastQC scale)."]
    ax = fig.add_subplot(gs[2, 2]); ax.axis("off")
    ax.text(0, 1, "F  Summary\n\n" + "\n".join(lines), va="top", ha="left", fontsize=8, family="monospace")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{proj}_before_after_trim.{ext}"), dpi=110 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(proj, len(J), "runs", "paired" if paired else "single", dict(seqs.most_common(2)))
