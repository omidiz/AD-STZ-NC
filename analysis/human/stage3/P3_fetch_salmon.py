"""P3 batch 3, gather (Kaggle): the salmon files of one FASTQ record, taken from the slot tars of run_fastq.sh (already in
$P3_SALMON_TARS), plus its series matrix: from GEO for a GSE record, else the one built from BioSamples (meta/). Output:
<outdir>/<sample>.quant.sf.gz (sample = GSM or BioSample) and <id>_series_matrix.txt.gz; SHA-256 of each file in <hash_tsv>.
Usage: python3 -I P3_fetch_salmon.py <id> <unused> <outdir> <hash_tsv>"""
import csv, glob, hashlib, os, shutil, subprocess, sys, tarfile

acc, _, out, htsv = sys.argv[1:5]; acc = acc.split("__")[0]
here = os.path.dirname(os.path.abspath(__file__)); os.makedirs(out, exist_ok=True)
want = {r["sample"] for r in csv.DictReader(open(os.path.join(here, "P3_fastq_samples.tsv")), delimiter="\t") if r["record"] == acc}
tars = sorted(glob.glob(os.path.join(os.environ.get("P3_SALMON_TARS", "/kaggle/temp/salmon_tars"), "salmon_fastq_*.tar")),
              key=lambda t: (os.path.basename(t).startswith("salmon_fastq_k"), t))  # re-quantifications (k 19 index) last: they replace
got = {}
for t in tars:
    with tarfile.open(t) as tf:
        for m in tf.getmembers():
            p = m.name.lstrip("./").split("/")
            if len(p) == 2 and p[1] == "quant.sf.gz" and p[0] in want and m.isfile():
                with tf.extractfile(m) as src, open(os.path.join(out, p[0] + ".quant.sf.gz"), "wb") as dst:
                    shutil.copyfileobj(src, dst)
                got[p[0]] = os.path.basename(t)
print(f"{acc}: {len(tars)} slot tars; salmon files for {len(got)} of {len(want)} samples")
nk = sum(v.startswith("salmon_fastq_k") for v in got.values())
if nk:
    print(f"FLAG SHORT-READ-INDEX: {nk} samples from the re-quantification with a smaller k (tars {sorted({v for v in got.values() if v.startswith('salmon_fastq_k')})})")
miss = sorted(want - set(got))
if miss:
    print(f"FLAG MISSING-SAMPLES: no salmon output for {len(miss)} samples (download or salmon failed; see fastq_stats): {miss[:10]}")
if not got:
    raise SystemExit("NO SALMON FILES")
if acc.startswith("GSE"):
    subprocess.run([sys.executable, "-I", os.path.join(here, "P3_fetch.py"), acc, "", out, htsv], check=True)
else:
    shutil.copy(os.path.join(here, "meta", f"{acc}_series_matrix.txt.gz"), out)
with open(htsv, "a") as hf:
    for s in sorted(got):
        f = os.path.join(out, s + ".quant.sf.gz")
        hf.write(f"{acc}\t{s}.quant.sf.gz\t{os.path.getsize(f)}\t{hashlib.sha256(open(f, 'rb').read()).hexdigest()}\trelease p3-data {got[s]}\n")
