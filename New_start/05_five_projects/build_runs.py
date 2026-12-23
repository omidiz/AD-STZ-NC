"""Five-project stage (supervisor's final instructions, 2026-12-01): the runs of the three new projects, for the Kaggle counting
notebooks (same pipeline as the nicotine stage: 03_nicotine/kaggle/quantify.py --runs New_start/05_five_projects/runs_new.tsv).
  PRJNA1177499  nucleus accumbens (NAc): nicotine and saline (4 + 4); the caffeine and arecoline groups are not used
  PRJNA480998   NAc mRNA, all 5 groups (24 runs; the miRNA runs and the IPN and MHb regions are not used)
  PRJNA1231526  hippocampus nicotine v saline (6 + 6) and PFC LPS v saline (4 + 4)
Sources: ENA filereport (sources_ENA_2026-12-01/). Shards: largest first onto the least loaded shard (by FASTQ bytes).
Run from the repository root:  python New_start/05_five_projects/build_runs.py [n_shards]"""
import re, sys
import pandas as pd

D = "New_start/05_five_projects/"
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 16
rows = []
def add(f, comp, sample, group):
    rows.append(dict(Run=f.run_accession, Comparison=comp, Sample=sample, Group=group, library_layout=f.library_layout,
                     read_count=f.read_count, instrument_model=f.instrument_model,
                     bytes=sum(int(x) for x in str(f.fastq_bytes).split(";")),
                     fastq_https=",".join("https://" + u for u in f.fastq_ftp.split(";")), fastq_md5=",".join(f.fastq_md5.split(";"))))
fr = lambda p: pd.read_csv(f"{D}sources_ENA_2026-12-01/{p}.filereport.tsv", sep="\t", dtype=str)
for f in fr("PRJNA1177499").itertuples():
    m = re.search(r"(nicotine|saline), rep (\d)", f.sample_title)
    if m: add(f, "PRJNA1177499_NAc", f"{m.group(1).capitalize()}_{m.group(2)}", m.group(1))
for f in fr("PRJNA480998").itertuples():
    m = re.match(r"NAc_mRNA_([A-Za-z]+?)(\d+)$", f.sample_title)
    if m: add(f, "PRJNA480998_NAc", f.sample_title.replace("NAc_mRNA_", "NAc_"), m.group(1).upper())
for f in fr("PRJNA1231526").itertuples():
    m = re.match(r"WT (HPC|PFC) (Nicotine|Saline|LPS) biol rep\. (\d)", f.sample_title)
    if m: add(f, "PRJNA1231526_HIP" if m.group(1) == "HPC" else "PRJNA1231526_PFC_LPS",
              f"{m.group(1).replace('HPC', 'HIP')}_{m.group(2)}_{m.group(3)}", m.group(2).lower())
R = pd.DataFrame(rows).sort_values("bytes", ascending=False)
load = [0] * NS; sh = []
for b in R.bytes:
    i = load.index(min(load)); sh.append(i); load[i] += b
R["Shard"] = sh
R = R.sort_values(["Comparison", "Group", "Sample"])
R.to_csv(D + "runs_new.tsv", sep="\t", index=False)
print(R.groupby(["Comparison", "Group"]).size().to_string())
print(R.groupby("Comparison").agg(runs=("Run", "size"), GB=("bytes", lambda x: round(x.sum() / 1e9, 1)), layout=("library_layout", "first")).to_string())
print("shards:", NS, "GB per shard:", [round(x / 1e9, 1) for x in load])
