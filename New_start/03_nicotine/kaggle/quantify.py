"""Counting notebook of the nicotine stage (new start, 2026-11-18): the samples of one shard of runs.tsv.

Per sample (= one sequencing run; every nicotine sample of this stage has one run):
  1. download its FASTQ files from ENA (HTTPS; aria2c with 4 connections, else curl), MD5 checked;
  2. fastp: adapter and quality trimming (4 threads), report kept;
  3. salmon quant on the trimmed reads (selective alignment, library type detected: -l A), 4 threads;
  4. STAR on the trimmed reads (4 threads) -> unsorted BAM -> featureCounts (4 threads; strandedness taken from the library type
     salmon detected; read pairs counted for paired runs);
  5. gene-level tables written to New_start/03_nicotine/results/samples/<run>/ and pushed to the branch New at once:
       featurecounts.tsv.gz   gene_id, count
       salmon_gene.tsv.gz     gene_id, NumReads (sum over transcripts), TPM (sum), EffectiveLength (abundance-weighted mean)
       qc.json                reads in / after fastp, salmon mapping rate and library type, STAR uniquely mapped %, featureCounts
                              assigned %, tool versions, times
  FASTQ and BAM files are deleted after each sample. A sample whose qc.json is already in the repository is skipped, so a rerun of
  the same shard goes on where the last one stopped (Kaggle stops a run after 12 h).
Run (from run.sh):   python New_start/03_nicotine/kaggle/quantify.py --shard 3 --hours 11.2"""
import argparse, glob, gzip, hashlib, json, os, re, shutil, subprocess, sys, time
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../.."))
RES = os.path.join(REPO, "New_start/03_nicotine/results/samples")
WORK = "/kaggle/temp/nicq"
T = os.environ.get("THREADS", "4")
BRANCH = os.environ.get("BRANCH", "New")
START = time.time()

def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)

def sh(cmd, **kw):
    """Run a command (list), raise with the end of its error output if it fails."""
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        raise RuntimeError(f"{cmd[0]} exit {r.returncode}: {(r.stderr or r.stdout)[-600:]}")
    return r

def find_index(marker):
    """Directory under /kaggle/input that holds the given index file (the Output of an index notebook added as Input)."""
    hits = glob.glob(f"/kaggle/input/**/{marker}", recursive=True)
    return os.path.dirname(hits[0]) if hits else None

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def fetch(url, dest, want):
    for attempt in range(4):
        if shutil.which("aria2c"):
            cmd = ["aria2c", "-q", "-x", T, "-s", T, "--file-allocation=none", "--max-tries=5", "--retry-wait=10",
                   "-d", os.path.dirname(dest), "-o", os.path.basename(dest), url]
        else:
            cmd = ["curl", "-sSL", "--retry", "5", "-o", dest, url]
        if subprocess.run(cmd).returncode == 0 and os.path.exists(dest) and (not want or md5(dest) == want):
            return
        log(f"   download attempt {attempt + 1} failed or MD5 mismatch: {url}")
        if os.path.exists(dest): os.remove(dest)
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"download failed: {url}")

STRAND = {"ISR": 2, "SR": 2, "ISF": 1, "SF": 1}   # salmon library type -> featureCounts -s (anything else: unstranded, 0)

def one(row, star_idx, salmon_idx, gtf, tx2gene):
    run = row.Run; d = os.path.join(WORK, run); os.makedirs(d, exist_ok=True)
    qc = dict(Run=run, Sample=row.Sample, Comparison=row.Comparison, Layout=row.library_layout, Started=time.strftime("%Y-%m-%d %H:%M"))
    t0 = time.time()
    urls, md5s = row.fastq_https.split(","), str(row.fastq_md5).split(",")
    files = []
    for i, u in enumerate(urls):
        f = os.path.join(d, os.path.basename(u)); fetch(u, f, md5s[i] if i < len(md5s) else ""); files.append(f)
    r1 = [f for f in files if f.endswith("_1.fastq.gz")]; r2 = [f for f in files if f.endswith("_2.fastq.gz")]
    paired = bool(r1 and r2)
    reads = [r1[0], r2[0]] if paired else [sorted(files, key=os.path.getsize)[-1]]   # single-end: the (largest) file
    qc["Download_min"] = round((time.time() - t0) / 60, 1); t1 = time.time()
    # fastp
    trimmed = [os.path.join(d, f"trim_{i + 1}.fastq.gz") for i in range(len(reads))]
    cmd = ["fastp", "-w", T, "-j", os.path.join(d, "fastp.json"), "-h", os.path.join(d, "fastp.html"), "-i", reads[0], "-o", trimmed[0]]
    if paired:
        cmd += ["-I", reads[1], "-O", trimmed[1], "--detect_adapter_for_pe"]
    sh(cmd)
    fj = json.load(open(os.path.join(d, "fastp.json")))
    qc["Reads_in"] = fj["summary"]["before_filtering"]["total_reads"]; qc["Reads_after_fastp"] = fj["summary"]["after_filtering"]["total_reads"]
    qc["Q30_after"] = fj["summary"]["after_filtering"]["q30_rate"]; qc["Duplication"] = fj.get("duplication", {}).get("rate")
    qc["Adapter_trimmed_reads"] = fj.get("adapter_cutting", {}).get("adapter_trimmed_reads")
    for f in files: os.remove(f)
    qc["Fastp_min"] = round((time.time() - t1) / 60, 1); t2 = time.time()
    # salmon
    so = os.path.join(d, "salmon")
    cmd = ["salmon", "quant", "-i", salmon_idx, "-l", "A", "-p", T, "--validateMappings", "-o", so]
    cmd += ["-1", trimmed[0], "-2", trimmed[1]] if paired else ["-r", trimmed[0]]
    sh(cmd)
    mi = json.load(open(os.path.join(so, "aux_info", "meta_info.json")))
    lib = json.load(open(os.path.join(so, "lib_format_counts.json")))
    qc["Salmon_mapping_rate"] = round(mi["percent_mapped"], 2); qc["Library_type"] = lib.get("expected_format", "")
    q = pd.read_csv(os.path.join(so, "quant.sf"), sep="\t")
    q["gene_id"] = q.Name.map(tx2gene).fillna(q.Name).str.split(".").str[0]
    q["w"] = q.EffectiveLength * q.TPM
    g = q.groupby("gene_id").agg(NumReads=("NumReads", "sum"), TPM=("TPM", "sum"), w=("w", "sum"), L=("EffectiveLength", "mean"))
    g["EffectiveLength"] = (g.w / g.TPM).where(g.TPM > 0, g.L)
    qc["Salmon_min"] = round((time.time() - t2) / 60, 1); t3 = time.time()
    # STAR + featureCounts
    st = os.path.join(d, "star") + "/"
    cmd = ["STAR", "--runThreadN", T, "--genomeDir", star_idx, "--readFilesIn", *trimmed, "--readFilesCommand", "zcat",
           "--outSAMtype", "BAM", "Unsorted", "--outSAMunmapped", "None", "--outFileNamePrefix", st, "--outTmpDir", os.path.join(d, "star_tmp")]
    sh(cmd)
    lf = open(st + "Log.final.out").read()
    m = re.search(r"Uniquely mapped reads %\s*\|\s*([\d.]+)%", lf); qc["STAR_unique_pct"] = float(m.group(1)) if m else None
    m = re.search(r"% of reads mapped to multiple loci\s*\|\s*([\d.]+)%", lf); qc["STAR_multi_pct"] = float(m.group(1)) if m else None
    for f in trimmed: os.remove(f)
    s = STRAND.get(qc["Library_type"], 0); qc["featureCounts_strand"] = s
    fc = os.path.join(d, "fc.txt")
    cmd = ["featureCounts", "-T", T, "-s", str(s), "-a", gtf, "-o", fc]
    cmd += ["-p", "--countReadPairs", st + "Aligned.out.bam"] if paired else [st + "Aligned.out.bam"]
    sh(cmd)
    c = pd.read_csv(fc, sep="\t", comment="#").iloc[:, [0, -1]]; c.columns = ["gene_id", "count"]
    summ = pd.read_csv(fc + ".summary", sep="\t", index_col=0).iloc[:, 0]
    qc["featureCounts_assigned_pct"] = round(100 * summ.get("Assigned", 0) / max(summ.sum(), 1), 2)
    qc["featureCounts_assigned"] = int(summ.get("Assigned", 0))
    qc["STAR_featureCounts_min"] = round((time.time() - t3) / 60, 1)
    # write and push
    out = os.path.join(RES, run); os.makedirs(out, exist_ok=True)
    c.to_csv(os.path.join(out, "featurecounts.tsv.gz"), sep="\t", index=False)
    g[["NumReads", "TPM", "EffectiveLength"]].round(4).reset_index().to_csv(os.path.join(out, "salmon_gene.tsv.gz"), sep="\t", index=False)
    shutil.copy(os.path.join(d, "fastp.json"), os.path.join(out, "fastp.json"))
    qc["Total_min"] = round((time.time() - t0) / 60, 1); qc["Finished"] = time.strftime("%Y-%m-%d %H:%M")
    qc["Versions"] = {t: subprocess.run([t, "--version"], capture_output=True, text=True).stdout.strip()[:40] for t in ("STAR", "salmon")}
    json.dump(qc, open(os.path.join(out, "qc.json"), "w"), indent=1)
    shutil.rmtree(d, ignore_errors=True)
    rel = os.path.relpath(out, REPO)
    r = subprocess.run(["bash", "-c", f'cd "{REPO}" && push "Nicotine stage (Kaggle): {run} counted (salmon, STAR + featureCounts)" "{rel}"'])
    log(f"   {run} done in {qc['Total_min']} min (salmon {qc['Salmon_mapping_rate']} %, STAR unique {qc['STAR_unique_pct']} %, "
        f"assigned {qc['featureCounts_assigned_pct']} %, {qc['Library_type']}); push exit {r.returncode}")
    return qc["Total_min"]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, required=True); ap.add_argument("--hours", type=float, default=11.2)
    ap.add_argument("--runs", default=os.path.join(HERE, "runs.tsv"), help="runs table (default: the nicotine stage; five-project stage: New_start/05_five_projects/runs_new.tsv)")
    ap.add_argument("--round", type=int, default=1, help="2: the samples left after round 1, spread again over the 19 notebooks (runs.tsv, Shard_round2)")
    a = ap.parse_args()
    star_idx = find_index("SAindex"); salmon_idx = find_index("versionInfo.json")
    gtf = glob.glob("/kaggle/input/**/genes.gtf", recursive=True)
    tx = glob.glob("/kaggle/input/**/tx2gene.tsv.gz", recursive=True)
    if not tx and os.path.exists(os.path.join(REPO, "New_start/03_nicotine/results/tx2gene.tsv.gz")):
        tx = [os.path.join(REPO, "New_start/03_nicotine/results/tx2gene.tsv.gz")]   # the copy pushed by the salmon index notebook
    if not gtf:   # the GTF is not in the repository (880 MB): it must come with the STAR index
        log("genes.gtf not found under /kaggle/input: add the STAR index (with its genes.gtf) as Input")
    log("STAR index:", star_idx, "| salmon index:", salmon_idx, "| GTF:", gtf[:1], "| tx2gene:", tx[:1])
    if not (star_idx and salmon_idx and gtf and tx):
        log("an index is missing: add the two index outputs or datasets as Input (Add Input)"); return 1
    tx2gene = pd.read_csv(tx[0], sep="\t", header=None, names=["tx", "gene"]).set_index("tx").gene
    runs = pd.read_csv(a.runs if os.path.isabs(a.runs) else os.path.join(REPO, a.runs), sep="\t", dtype=str)
    col = "Shard_round2" if a.round == 2 and "Shard_round2" in runs.columns else "Shard"
    mine = runs[runs[col].fillna("").astype(str) == str(a.shard)]
    subprocess.run(["git", "-C", REPO, "pull", "-q", "--rebase", "origin", BRANCH])
    todo = [r for r in mine.itertuples() if not os.path.exists(os.path.join(RES, r.Run, "qc.json"))]
    log(f"shard {a.shard}: {len(mine)} samples, {len(todo)} to do; budget {a.hours} h; {os.cpu_count()} CPUs")
    times, rates, failed = [], [], []
    for r in todo:
        spent = (time.time() - START) / 3600
        gb = int(r.bytes) / 1e9
        # time this sample needs: median minutes per GB of this run's samples (25 min/GB before the first) x its size, + 15 %
        # (sample sizes differ up to 5-fold in one shard, so a median time per sample would stop too early after a large one)
        need = 1.15 * (sorted(rates)[len(rates) // 2] if rates else 25) * gb / 60
        if spent + need > a.hours:
            log(f"time budget reached ({spent:.1f} h used): {r.Run} and later samples left for the next run"); break
        log(f"{r.Run} ({r.Sample}, {r.Comparison}, {gb:.1f} GB)")
        try:
            times.append(one(r, star_idx, salmon_idx, gtf[0], tx2gene)); rates.append(times[-1] / max(gb, 0.1))
        except Exception as e:
            failed.append(r.Run); log(f"   FAILED {r.Run}: {e}"); shutil.rmtree(os.path.join(WORK, r.Run), ignore_errors=True)
    left = [r.Run for r in mine.itertuples() if not os.path.exists(os.path.join(RES, r.Run, "qc.json"))]
    log(f"finished: {len(mine) - len(left)} of {len(mine)} samples of shard {a.shard} done; left: {left}; failed in this run: {failed}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
