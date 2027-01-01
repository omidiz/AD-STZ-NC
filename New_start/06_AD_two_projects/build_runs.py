"""Stage 6 (two AD projects, supervisor's request of 1405-11-11): the runs to count in Kaggle, with the same pipeline as before
(03_nicotine/kaggle/quantify.py --runs New_start/06_AD_two_projects/runs_new.tsv).
  PRJNA707410  (GSE168430)  hippocampus, App NL-F (3, 9, 18 m) and App NL-G-F (3, 6, 9 m) with their own WT; all 48 samples
                            (2 runs per sample; the runs of one sample are summed when the count table is made)
  PRJNA1301423 (GSE304521)  hippocampus, 6 months: APP/PS1 v WT, Batch2 (no treatment) and Batch1 (vehicle); 32 samples.
                            The C-176 and Rela-cKO groups are not used. poly(I:C) v vehicle (Batch3) is taken from the authors'
                            count file (HTSeq pair counts), so it is not counted here.
Sources: sources_ENA_GEO_2027-01-01/ (ENA filereports and GEO sample tables).
Shards: largest first onto the least loaded shard (by FASTQ bytes).
Run from the repository root:  python New_start/06_AD_two_projects/build_runs.py [n_shards]"""
import re, sys
import pandas as pd

D = "New_start/06_AD_two_projects/"; S = D + "sources_ENA_GEO_2027-01-01/"
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 24
rd = lambda f: pd.read_csv(S + f, sep="\t", dtype=str)
rows = []
def add(f, comp, sample, group, batch):
    rows.append(dict(Run=f.run_accession, Comparison=comp, Sample=sample, Group=group, Batch=batch,
                     library_layout=f.library_layout, read_count=f.read_count, instrument_model=f.instrument_model,
                     bytes=sum(int(x) for x in str(f.fastq_bytes).split(";")),
                     fastq_https=",".join("https://" + u for u in f.fastq_ftp.split(";")), fastq_md5=",".join(f.fastq_md5.split(";"))))

# PRJNA707410: GSM = sample_alias; condition e.g. App-NL-G-F_9m; processing batch B1-B4 (NL-F set), B5-B8 (NL-G-F set)
g = rd("GSE168430_samples.tsv").set_index("geo_accession")
for f in rd("PRJNA707410.filereport.tsv").itertuples():
    x = g.loc[f.sample_alias]
    grp = x["condition"].replace("App-NL-G-F", "NLGF").replace("App-NL-F", "NLF")
    add(f, "PRJNA707410_HIP", f"{grp}_{x['processing batch']}", grp, x["processing batch"])

# PRJNA1301423: GSM in the experiment title; library name (e.g. AD_1F, CtrlVeh_5M) as the sample name
g = rd("GSE304521_samples.tsv").set_index("geo_accession")
KEEP = {"control": "WT", "Alzheimer": "APPPS1", "control vehicle": "WT_vehicle", "Alzheimer vehicle": "APPPS1_vehicle"}
for f in rd("PRJNA1301423.filereport.tsv").itertuples():
    x = g.loc[re.search(r"GSM\d+", f.experiment_title).group(0)]
    grp = x.title.replace("Hippocampus, ", "").rsplit(",", 1)[0].rsplit(" ", 1)[0]
    if grp in KEEP:
        add(f, "PRJNA1301423_HIP", x.description.replace("Library name: ", ""), KEEP[grp], x.batch)

R = pd.DataFrame(rows).sort_values("bytes", ascending=False)
load = [0] * NS; sh = []
for b in R.bytes:
    i = load.index(min(load)); sh.append(i); load[i] += b
R["Shard"] = sh
R = R.sort_values(["Comparison", "Group", "Sample", "Run"])
R.to_csv(D + "runs_new.tsv", sep="\t", index=False)
print(R.groupby(["Comparison", "Batch", "Group"]).agg(samples=("Sample", "nunique"), runs=("Run", "size")).to_string())
print(R.groupby("Comparison").agg(samples=("Sample", "nunique"), runs=("Run", "size"), GB=("bytes", lambda x: round(x.sum() / 1e9, 1))).to_string())
print("largest run GB:", round(R.bytes.max() / 1e9, 1))
print("shards:", NS, "GB per shard:", [round(x / 1e9, 1) for x in load])
