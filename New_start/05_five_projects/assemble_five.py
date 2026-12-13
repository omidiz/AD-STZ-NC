"""Five-project stage (supervisor's final instructions, 2026-12-01), step 1 of the final notebook: count tables and sample tables.
Reads the per-sample outputs of the counting notebooks (03_nicotine/results/samples/<run>/featurecounts.tsv.gz, qc.json) for
  1 PRJNA873087   WT-Nicotine and WT-Water (PFC; 4 + 4; counted in the nicotine stage)
  2 PRJNA1177499  NAc nicotine and saline (4 + 4)
  3 PRJNA480998   NAc mRNA, all 5 groups (24)
  4 PRJNA1231526  hippocampus nicotine and saline (6 + 6); PFC LPS and saline (4 + 4)
  5 PRJNA342656   APP/PS1 hippocampus, 7 and 18 months, nicotine and control (3 per group; counted in the nicotine stage)
and writes work/counts_<project>.tsv.gz (gene_id, one column per run: STAR + featureCounts) and work/samples_<project>.tsv
(run, sample, group, sex from the data: Xist v Y-chromosome genes, and the read QC of each run).
Run from the repository root:  python New_start/05_five_projects/assemble_five.py"""
import json
import os

import numpy as np
import pandas as pd

D = "New_start/05_five_projects/"; NIC = "New_start/03_nicotine/"
SMP = NIC + "results/samples/"; W = D + "work/"; os.makedirs(W, exist_ok=True)
SEXG = {"Xist": "ENSMUSG00000086503", "Ddx3y": "ENSMUSG00000069045", "Eif2s3y": "ENSMUSG00000069049",
        "Kdm5d": "ENSMUSG00000056673", "Uty": "ENSMUSG00000068457"}
QCK = ["Reads_in", "Reads_after_fastp", "Q30_after", "Duplication", "Adapter_trimmed_reads", "Salmon_mapping_rate", "Library_type",
       "STAR_unique_pct", "featureCounts_assigned_pct", "featureCounts_assigned"]

P = {}
w = pd.read_csv(NIC + "results/counts/PRJNA873087_PFC_WT_samples.tsv", sep="\t", dtype=str)
P["PRJNA873087"] = pd.DataFrame({"Run": w.Run, "Sample": w.Sample, "Region": "PFC",
                                 "Group": w.Group.map({"treated": "WT-Nicotine", "control": "WT-Water"})})
r = pd.read_csv(D + "runs_new.tsv", sep="\t", dtype=str)
lab = {"nicotine": "Nicotine", "saline": "Saline", "lps": "LPS", "NIC": "Nicotine", "TA": "Control (TA)", "NAWD": "Withdrawal 48 h",
       "NLWD": "Withdrawal 4 wk", "TAL": "Long control (TAL)"}
for proj in ("PRJNA1177499", "PRJNA480998", "PRJNA1231526"):
    x = r[r.Comparison.str.startswith(proj)]
    P[proj] = pd.DataFrame({"Run": x.Run, "Sample": x.Sample, "Region": x.Comparison.str.split("_").str[1],
                            "Group": x.Group.map(lab)})
a = pd.read_csv(NIC + "results/counts/PRJNA342656_HIP_APPPS1_samples.tsv", sep="\t", dtype=str)
age = a.Sample.str.extract(r"^(\d+)M")[0] + "M"
P["PRJNA342656"] = pd.DataFrame({"Run": a.Run, "Sample": a.Sample, "Region": "HIP",
                                 "Group": age + np.where(a.Sample.str.contains("Nic"), "-Nicotine", "-Control"), "Age": age})

# supervisor, 2026-12-13: PRJNA1177499 without Saline_3 and Nicotine_2 (both apart in the PCA; Nicotine_2: olfactory-epithelium genes)
EXCLUDE = {"PRJNA1177499": ["Saline_3", "Nicotine_2"]}
summary = []
for proj, s in P.items():
    cols, qrows = {}, []
    for run in s.Run:
        d = SMP + run
        if not os.path.exists(d + "/qc.json"):
            qrows.append(dict(Run=run, Status="not counted")); continue
        q = json.load(open(d + "/qc.json"))
        fc = pd.read_csv(d + "/featurecounts.tsv.gz", sep="\t").set_index("gene_id")["count"]
        cols[run] = fc
        lc = np.log2(fc / fc.sum() * 1e6 + 1)
        xi = lc.get(SEXG["Xist"], 0.0); y = np.mean([lc.get(SEXG[g], 0.0) for g in ("Ddx3y", "Eif2s3y", "Kdm5d", "Uty")])
        sex = "female" if xi - y > 2 else ("male" if y - xi > 2 else "unclear")
        qrows.append(dict(Run=run, Status="counted", **{k: q.get(k) for k in QCK}, Xist_log2cpm=round(xi, 2), Y_genes_log2cpm=round(y, 2),
                          Sex_from_data=sex))
    S = s.merge(pd.DataFrame(qrows), on="Run", how="left")
    S.loc[S.Sample.isin(EXCLUDE.get(proj, [])), "Status"] = "excluded (supervisor 2026-12-13)"
    S.to_csv(W + f"samples_{proj}.tsv", sep="\t", index=False)
    if cols:
        C = pd.DataFrame(cols).fillna(0).astype(int)
        C.index.name = "gene_id"
        C.to_csv(W + f"counts_{proj}.tsv.gz", sep="\t")
    summary.append(dict(Project=proj, Runs=len(S), Counted=int((S.Status == "counted").sum()), Excluded=int(S.Status.str.startswith("excluded").sum())))
print(pd.DataFrame(summary).to_string(index=False))
missing = sum(x["Runs"] - x["Counted"] - x["Excluded"] for x in summary)
if missing:
    print(f"WARNING: {missing} runs not counted yet")
