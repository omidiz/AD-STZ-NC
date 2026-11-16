"""F2 - FASTQ -> salmon -> gene counts per cell (protocol 8.1), for the cells of F1_fastq_runs.tsv. Made for Kaggle commit runs.
Reference: Ensembl 112 cDNA + ncRNA (mouse GRCm39, rat mRatBN7.2), salmon index k = 31 without decoys; transcript -> gene from the
FASTA headers.

Unit of work = one sample (animal or pool). Its FASTQ files (all runs) are downloaded from ENA (HTTPS, aria2c or curl, MD5 checked),
quantified with 'salmon quant -l A' (library type detected), and deleted. The sample's gene-level summary (per gene: summed TPM,
abundance-weighted effective length, summed reads) is written to analysis/rodent/fastq/samples/<record>/<sample>.tsv.gz and pushed to
GitHub at once, so nothing is lost when a run stops at the 12-h limit and the next run goes on where this one stopped.
Parallel notebooks: --shard i/n takes the samples whose stable hash falls in share i (all notebooks running together use the same n);
each notebook writes only its own samples and its own QC table, so pushes never conflict.

Cells are assembled separately (--assemble; also run by the main pipeline): for every cell whose samples are all there, gene counts as
tximport 'lengthScaledTPM' (gene TPM x mean gene length over the cell's samples, scaled to the sample's mapped read count), rounded;
written to fastq/cells/<cell>/counts.tsv.gz with samples.tsv and cell.tsv. Mapping rate: a cell with a median below 20 % is not used
(status ERROR; e.g. a small-RNA library listed as RNA-seq); below 50 % it is flagged LOWMAP.

Run (Kaggle, via run_fastq_kaggle.sh):  python analysis/rodent/F2_fastq_quant.py --priority 1,2,3 --shard 0/5 --hours 10.5
Assemble (any machine, no salmon):      python analysis/rodent/F2_fastq_quant.py --assemble --priority 1,2,3 [--no-push]
Local test:  --work DIR --ref DIR --outdir DIR --runs FILE --no-push"""
import argparse, gzip, hashlib, io, json, os, queue, random, re, shutil, subprocess, sys, threading, time
from datetime import date
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
SALMON = os.environ.get("SALMON", "salmon")  # run_fastq_kaggle.sh sets the binary that passed 'salmon --version'
STOP = threading.Event()
ROOT = os.path.abspath(HERE + "../..") + "/"
ENS = {"Mus musculus": ("mus_musculus", "Mus_musculus.GRCm39", "mouse"),
       "Rattus norvegicus": ("rattus_norvegicus", "Rattus_norvegicus.mRatBN7.2", "rat")}
p = argparse.ArgumentParser()
p.add_argument("--priority", default="1,2,3", help="priorities to work on (F1: 1 nicotine x AD tissue, 2 nicotine, 3 AD)")
p.add_argument("--shard", default="", help="i/n: the samples whose stable hash falls in share i of n (parallel notebooks)")
p.add_argument("--assemble", action="store_true", help="only build the cells whose samples are all quantified")
p.add_argument("--hours", type=float, default=10.5, help="no new sample is started after this many hours")
p.add_argument("--helper", default="", help="i/n: a helper notebook beside a running round of n notebooks (SHARD=0/n ... n-1/n); see HELPER below")
p.add_argument("--forward-ref", default="5f208f1c50c74a08220feafeddbec584ad2d1283", help="helper: commit whose F1_fastq_runs.tsv the running round read when it started")
p.add_argument("--since", default="2026-11-15T11:00:00Z", help="helper: start of the running round (its commits are read after this time)")
p.add_argument("--threads", type=int, default=os.cpu_count() or 4)
p.add_argument("--work", default="/kaggle/temp/fastq_work"); p.add_argument("--ref", default="/kaggle/temp/ref")
p.add_argument("--no-push", action="store_true")
p.add_argument("--runs", default=HERE + "F1_fastq_runs.tsv"); p.add_argument("--outdir", default=HERE, help="where fastq/ goes")
a = p.parse_args()
T0 = time.time()
OUT = os.path.join(a.outdir, "")
FQ, SM = OUT + "fastq/cells/", OUT + "fastq/samples/"
TAG = "p" + a.priority.replace(",", "") + (("_s" + a.shard.replace("/", "of")) if a.shard else "") + (("_h" + a.helper.replace("/", "of")) if a.helper else "")
QC = OUT + f"fastq/F2_fastq_qc_{TAG}.tsv"
DL = os.path.join(a.work, "dl")


def log(*x):
    print(time.strftime("%H:%M:%S"), *x, flush=True)


def run(cmd, **kw):
    return subprocess.run(cmd, shell=isinstance(cmd, str), check=True, **kw)


def safe(s):
    return re.sub(r"[^\w.-]", "_", s)


def sample_file(record, sample):
    return os.path.join(SM, safe(record), safe(sample) + ".tsv.gz")


# ---------- reference ----------
_t2g, _locks = {}, {s: threading.Lock() for s in ("mouse", "rat")}


def ensure_ref(species):
    sp, base, short = ENS[species]
    with _locks[short]:  # one build per species; other threads wait for it
        return _ensure_ref(sp, base, short)


def _ensure_ref(sp, base, short):
    d = os.path.join(a.ref, short); idx = os.path.join(d, "salmon_idx"); os.makedirs(d, exist_ok=True)
    fa, t2g = os.path.join(d, "tx.fa.gz"), os.path.join(d, "tx2gene.tsv")
    if not os.path.exists(fa):
        parts = []
        for kind, name in [("cdna", f"{base}.cdna.all.fa.gz"), ("ncrna", f"{base}.ncrna.fa.gz")]:
            f = os.path.join(d, name)
            if not (os.path.exists(f) and os.path.getsize(f) > 0):
                run(["curl", "-sS", "-L", "-f", "--retry", "5", "-o", f, f"https://ftp.ensembl.org/pub/release-112/fasta/{sp}/{kind}/{name}"])
            parts.append(f)
        with open(fa + ".part", "wb") as o:
            for f in parts:
                with open(f, "rb") as h:
                    shutil.copyfileobj(h, o)
        os.replace(fa + ".part", fa)
    if not os.path.exists(t2g):
        rows = []
        with gzip.open(fa, "rt") as h:
            for ln in h:
                if ln.startswith(">"):
                    tx = ln[1:].split()[0]
                    g = re.search(r"\bgene:(\S+)", ln); s = re.search(r"\bgene_symbol:(\S+)", ln)
                    rows.append((tx, g.group(1).split(".")[0] if g else tx, s.group(1) if s else ""))
        pd.DataFrame(rows, columns=["tx", "gene", "symbol"]).to_csv(t2g, sep="\t", index=False)
    if not os.path.exists(os.path.join(idx, "versionInfo.json")):
        log("building salmon index", short)
        run([SALMON, "index", "-t", fa, "-i", idx, "-k", "31", "-p", str(a.threads)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        log("index ready", short)
    if short not in _t2g:
        m = pd.read_csv(t2g, sep="\t", dtype=str)
        _t2g[short] = dict(zip(m.tx, m.gene))
    return idx, _t2g[short]


# ---------- download ----------
def fetch(url, dest, md5):
    aria = shutil.which("aria2c")
    for i in range(4):
        try:
            if aria:
                run([aria, "-q", "-x", "8", "-s", "8", "-c", "--file-allocation=none", "--max-tries=10", "--retry-wait=10",
                     "-d", os.path.dirname(dest), "-o", os.path.basename(dest), url])
            else:
                run(["curl", "-sS", "-L", "-f", "--retry", "8", "-C", "-", "-o", dest, url])
            if md5:
                got = subprocess.run(["md5sum", dest], capture_output=True, text=True).stdout.split()[0]
                if got != md5:
                    raise RuntimeError(f"MD5 mismatch {os.path.basename(dest)}")
            return
        except Exception as e:  # noqa: BLE001
            log("download retry", os.path.basename(dest), e)
            if os.path.exists(dest) and i >= 1:
                os.remove(dest)
            time.sleep(20 * (i + 1))
    raise RuntimeError(f"download failed: {url}")


def download(runs):
    """All FASTQ files of one sample -> (paired, [R1...], [R2...]) or (False, [files], [])."""
    r1, r2, single = [], [], []
    try:
        for r in runs.itertuples():
            urls, md5s = r.URLs.split(","), (r.MD5.split(",") if r.MD5 else [])
            if not r.URLs:  # no ENA FASTQ: SRA toolkit
                out = os.path.join(DL, r.Run); os.makedirs(out, exist_ok=True)
                run(["fasterq-dump", "--split-files", "-e", "4", "-O", out, r.Run], stdout=subprocess.DEVNULL)
                fs = sorted(os.path.join(out, f) for f in os.listdir(out))
            else:
                fs = []
                for i, u in enumerate(urls):
                    f = os.path.join(DL, os.path.basename(u)); single.append(f)  # tracked for clean-up until sorted below
                    fetch(u, f, md5s[i] if i < len(md5s) else ""); fs.append(f); single.remove(f)
            if r.Layout == "PAIRED" and len(fs) == 2:
                r1.append(fs[0]); r2.append(fs[1])
            else:
                single += fs
        return (True, r1, r2) if r1 and not single else (False, single + r1 + r2, [])
    except Exception:
        for f in r1 + r2 + single:  # a failed sample leaves nothing on disk
            if os.path.exists(f):
                os.remove(f)
        raise


# ---------- quantification ----------
def quant(key, species, files, dest):
    """salmon on one sample -> gene-level summary file (gene, TPM, EffLen, NumReads) and the QC row."""
    idx, t2g = ensure_ref(species)
    paired, x1, x2 = files
    out = os.path.join(a.work, "q", safe(key))
    cmd = [SALMON, "quant", "-i", idx, "-l", "A", "-p", str(a.threads), "--validateMappings", "-o", out]
    cmd += (["-1", *x1, "-2", *x2] if paired else ["-r", *x1])
    t = time.time()
    try:
        run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        shutil.rmtree(out, ignore_errors=True)
        raise RuntimeError(f"salmon exit {e.returncode}: {(e.stderr or b'').decode(errors='replace')[-300:]}") from None
    meta = json.load(open(os.path.join(out, "aux_info", "meta_info.json")))
    q = pd.read_csv(os.path.join(out, "quant.sf"), sep="\t")
    q["gene"] = q.Name.map(t2g); q = q.dropna(subset=["gene"])
    g = q.groupby("gene")
    tpm = g.TPM.sum()
    G = pd.DataFrame({"TPM": tpm, "EffLen": ((q.TPM * q.EffectiveLength).groupby(q.gene).sum() / tpm).where(tpm > 0), "NumReads": g.NumReads.sum()})
    G = G[(G.TPM > 0) | (G.NumReads > 0)]
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    G.to_csv(dest, sep="\t", float_format="%.6g", compression="gzip")
    shutil.rmtree(out, ignore_errors=True)
    return {"Reads_processed": meta.get("num_processed"), "Percent_mapped": round(meta.get("percent_mapped", 0), 2),
            "Library_type": ",".join(meta.get("library_types", [])), "Seconds": int(time.time() - t), "Status": "done"}


def gene_counts(files):
    """tximport countsFromAbundance = 'lengthScaledTPM' from the gene-level summaries of one cell (columns = samples)."""
    A, L, C = {}, {}, {}
    for s, f in files.items():
        g = pd.read_csv(f, sep="\t", index_col=0)
        A[s], L[s], C[s] = g.TPM, g.EffLen, g.NumReads
    A, L, C = pd.DataFrame(A).fillna(0), pd.DataFrame(L), pd.DataFrame(C).fillna(0)
    new = A.mul(L.mean(axis=1), axis=0).fillna(0)  # a gene without abundance in a sample takes its mean length in the other samples
    out = (new * (C.sum() / new.sum().replace(0, np.nan))).fillna(0).round().astype(int)
    return out[(out > 0).any(axis=1)][list(files)]


# ---------- bookkeeping ----------
def merge_tsv(path, rows, keys):
    new = pd.DataFrame(rows)
    if os.path.exists(path):
        old = pd.read_csv(path, sep="\t", dtype=str).fillna("")
        new = pd.concat([old, new.astype(str)], ignore_index=True).drop_duplicates(keys, keep="last")
    new.to_csv(path, sep="\t", index=False)


GIT = threading.Lock()  # helper mode: the downloader thread reads the remote branch while the main thread pushes


def push(msg):
    if a.no_push:
        return
    with GIT:
        _push(msg)


def _push(msg):
    # every notebook writes only its own files (its samples and its own QC table), so parallel notebooks never conflict
    subprocess.run(f"cd {ROOT} && git add analysis/rodent/fastq && git commit -qm '{msg}'", shell=True, stdout=subprocess.DEVNULL)
    for i in range(8):  # another notebook may push at the same moment: fetch its commits and try again after a random wait
        r = subprocess.run(f"cd {ROOT} && git pull -q --rebase origin protocol-nd-ad-v1 && git push -q origin protocol-nd-ad-v1", shell=True)
        if r.returncode == 0:
            return
        subprocess.run(f"cd {ROOT} && git rebase --abort", shell=True, stderr=subprocess.DEVNULL)
        time.sleep(random.uniform(5, 20) * (i + 1))
    log("push failed (kept locally; the next push sends it):", msg)


def all_qc():
    fs = [f for f in [OUT + "F2_fastq_qc.tsv"] + [os.path.join(OUT, "fastq", f) for f in sorted(os.listdir(OUT + "fastq")) if f.startswith("F2_fastq_qc")]
          if os.path.exists(f)]
    Q = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in fs]).fillna("") if fs else pd.DataFrame(columns=["Record", "Sample", "Status", "Percent_mapped"])
    return Q[Q.Status == "done"].drop_duplicates(["Record", "Sample"], keep="last")


def assemble(R):
    """Cells whose samples are all quantified and that have no counts.tsv.gz yet."""
    G = pd.read_csv(ROOT + "search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str, usecols=["GSM", "char"]).fillna("").drop_duplicates("GSM")
    char = dict(zip(G.GSM, G.char))
    Q = all_qc(); pm_of = dict(zip(Q.Record + "::" + Q.Sample, Q.Percent_mapped))
    made = []
    for c, s in R.drop_duplicates(["Cell_id", "key"]).groupby("Cell_id", sort=False):
        if os.path.exists(os.path.join(FQ, c, "counts.tsv.gz")):
            continue
        files = {r.Sample: sample_file(r.Record, r.Sample) for r in s.itertuples()}
        if not all(os.path.exists(f) for f in files.values()):
            continue
        M = gene_counts(files)
        os.makedirs(os.path.join(FQ, c), exist_ok=True)
        M.index.name = "gene"; M.to_csv(os.path.join(FQ, c, "counts.tsv.gz"), sep="\t", compression="gzip")
        sh = pd.DataFrame({"Sample": s.Sample.values, "Group": s.Group.values, "GSM": s.GSM.values, "GEO_char": s.GSM.map(char).fillna("").values,
                           "Runs": [";".join(R[R.key == k].Run.unique()) for k in s.key], "Percent_mapped": [pm_of.get(k, "") for k in s.key]})
        sh.to_csv(os.path.join(FQ, c, "samples.tsv"), sep="\t", index=False)
        pm = pd.to_numeric(sh.Percent_mapped, errors="coerce")
        med = float(pm.median()) if pm.notna().any() else np.nan
        status = "ERROR mapping rate (median %.1f %%): not an mRNA library?" % med if med < 20 else "ready"
        pd.DataFrame([{"Cell_id": c, "Record": s.Record.iloc[0], "Species": s.Species.iloc[0], "Tissue": s.Tissue.iloc[0], "Class": s.Class.iloc[0],
                       "n_control": int((s.Group == "control").sum()), "n_case": int((s.Group == "case").sum()), "Genes": len(M),
                       "Mapped_median": round(med, 1), "Mapped_min": round(float(pm.min()), 1) if pm.notna().any() else "",
                       "Flag": "LOWMAP" if 20 <= med < 50 else "", "Source": "FASTQ (ENA), salmon 1.10 + Ensembl 112, lengthScaledTPM",
                       "Status": status, "Date": str(date.today())}]).to_csv(os.path.join(FQ, c, "cell.tsv"), sep="\t", index=False)
        made.append(c); log("cell assembled:", c, f"{M.shape[1]} samples x {M.shape[0]} genes, mapped {med:.1f} %, {status.split(' ')[0]}")
    return made


# ---- HELPER mode (added 2026-11-15): more notebooks beside a round that is already running ----
# A running round of n notebooks (SHARD=i/n) works through its own fixed list from the front and cannot see new notebooks. Helper i
# takes, from the back, the samples of the same share i that notebook i will not reach before its time budget ends:
#   - the first PROTECT samples still to do of share i (in notebook i's own order) are never taken while notebook i runs. PROTECT is
#     twice the number of samples notebook i can still start at its observed rate, plus 6 (the sample in salmon, the one waiting, margin);
#   - when notebook i has pushed its 'FASTQ stage run' commit (or 12 h after its first sample, when Kaggle has stopped it), the
#     protection ends and the helper finishes the share;
#   - samples of cells added to F1 after the running round started (not in --forward-ref) are free: notebook i never had them; they
#     are split among the helpers by the same hash and done first.
# Before every sample the helper reads the remote branch, so nothing is taken twice. Two notebooks writing the same sample would
# make the push of one of them fail for the rest of its run: this is what the protection prevents.
FWD_HOURS = 10.5  # time budget of the running round (run_fastq_kaggle.sh default)


def remote_state():
    with GIT:
        subprocess.run(f"cd {ROOT} && git fetch -q origin protocol-nd-ad-v1", shell=True, stderr=subprocess.DEVNULL)
        ls = subprocess.run(f"cd {ROOT} && git ls-tree -r --name-only origin/protocol-nd-ad-v1 analysis/rodent/fastq/samples",
                            shell=True, capture_output=True, text=True).stdout.split()
        lg = subprocess.run(f"cd {ROOT} && git log origin/protocol-nd-ad-v1 --since='{a.since}' --format='%ct|%s'",
                            shell=True, capture_output=True, text=True).stdout.splitlines()
    done = {x.split("analysis/rodent/fastq/samples/", 1)[1] for x in ls if "fastq/samples/" in x}
    return done, [(int(t), m) for t, m in (l.split("|", 1) for l in lg if "|" in l)]


def protect_n(commits, tag, now):
    """How many samples at the front of share i the running notebook may still start (0 when it has finished)."""
    if any(m.startswith(f"FASTQ stage run ({tag},") for _, m in commits):
        return 0
    mine = [t for t, m in commits if m.startswith("FASTQ sample") and f"({tag}," in m]
    if not mine:
        return 10 ** 6  # no sample of that notebook seen yet: protect the whole share
    first = min(mine)
    if now > first + 12.0 * 3600:  # Kaggle stops a run 12 h after its start, which was well before its first sample
        return 0
    t0 = first - 900  # its time budget started before the first sample (late estimate: more protection)
    rate = len(mine) / max(1800.0, now - t0) * 3600  # samples per hour so far
    return int(np.ceil(2 * rate * max(0.0, t0 + FWD_HOURS * 3600 - now) / 3600)) + 6


class Helper:
    def __init__(self, R):
        self.i, self.n = (int(x) for x in a.helper.split("/"))
        self.tag = "p" + a.priority.replace(",", "") + f"_s{self.i}of{self.n}"
        F = self.forward_list()
        F = F[F.Priority.isin(a.priority.split(","))]
        fkeys = set(F.Record + "::" + F.Sample)
        share = lambda k: int(hashlib.md5(k.encode()).hexdigest(), 16) % self.n == self.i
        order = lambda d: d.assign(P=d.Priority.astype(int), B=pd.to_numeric(d.Bytes, errors="coerce").fillna(0)).sort_values(["P", "Record", "B"])
        U = R.drop_duplicates("key")
        self.late = list(order(U[~U.key.isin(fkeys) & U.key.map(share)]).key)
        self.fwd = list(order(U[U.key.isin(fkeys) & U.key.map(share)]).key)
        self.path = {k: f"{safe(r)}/{safe(s_)}.tsv.gz" for k, r, s_ in zip(U.key, U.Record, U.Sample)}
        self.taken = set()
        log(f"helper {a.helper} beside {self.tag}: {len(self.late)} samples of new cells, {len(self.fwd)} samples in share {self.i}")

    @staticmethod
    def forward_list():
        """F1_fastq_runs.tsv as the running round read it. A shallow clone may not hold that commit: it is fetched by its full id;
        if that fails too, the current list is used (every sample then counts as the running round's: more protection, never less)."""
        show = lambda: subprocess.run(["git", "-C", ROOT, "show", f"{a.forward_ref}:analysis/rodent/F1_fastq_runs.tsv"], capture_output=True, text=True)
        r = show()
        if r.returncode != 0:
            subprocess.run(["git", "-C", ROOT, "fetch", "-q", "--depth=1", "origin", a.forward_ref], capture_output=True)
            r = show()
        if r.returncode != 0:
            log(f"helper: {a.forward_ref} not available; the current run list is taken as the running round's")
            return pd.read_csv(a.runs, sep="\t", dtype=str).fillna("")
        return pd.read_csv(io.StringIO(r.stdout), sep="\t", dtype=str).fillna("")

    def next(self):
        """(key, None) to quantify, (None, 'wait') when only protected samples are left, (None, None) when all is done."""
        done, commits = remote_state()
        todo = lambda keys: [k for k in keys if k not in self.taken and self.path[k] not in done and not os.path.exists(os.path.join(SM, self.path[k]))]
        late = todo(self.late)
        if late:
            return late[0], None
        fwd = todo(self.fwd)
        if not fwd:
            return None, None
        prot = protect_n(commits, self.tag, time.time())
        free = fwd[prot:]
        if free:
            log(f"share {self.i}: {len(fwd)} to do, first {min(prot, len(fwd))} protected; taking from the back")
            return free[-1], None
        return None, "wait"


def main():
    for d in (FQ, SM):
        os.makedirs(d, exist_ok=True)
    R = pd.read_csv(a.runs, sep="\t", dtype=str).fillna("")
    R = R[R.Priority.isin(a.priority.split(","))].copy()
    R["key"] = R.Record + "::" + R.Sample
    cells_done = {c for c in R.Cell_id.unique() if os.path.exists(os.path.join(FQ, c, "counts.tsv.gz"))}
    if a.assemble:
        made = assemble(R)
        log(f"assembled {len(made)} cells; done {len(cells_done) + len(made)} of {R.Cell_id.nunique()}")
        if made:
            push(f"FASTQ cells assembled ({len(made)}): {', '.join(made)[:150]}")
        return 0
    for d in (DL,):
        os.makedirs(d, exist_ok=True)
    v = subprocess.run([SALMON, "--version"], capture_output=True, text=True)
    if v.returncode != 0:
        log(f"salmon does not run ({SALMON}, exit {v.returncode}): nothing is downloaded"); return 2
    log((v.stdout or v.stderr).strip())
    todo = R[~R.Cell_id.isin(cells_done)].drop_duplicates("key")  # samples of the cells that are not assembled yet
    todo = todo[np.array([not os.path.exists(sample_file(r.Record, r.Sample)) for r in todo.itertuples()], dtype=bool)]
    n_all = len(todo)
    if a.shard:  # stable split by sample: independent of progress, so notebooks started at different times never overlap
        i, n = (int(x) for x in a.shard.split("/"))
        todo = todo[np.array([int(hashlib.md5(k.encode()).hexdigest(), 16) % n == i for k in todo.key], dtype=bool)]
    todo = todo.assign(P=todo.Priority.astype(int), B=pd.to_numeric(todo.Bytes, errors="coerce").fillna(0)).sort_values(["P", "Record", "B"])
    keys = list(todo.key)
    H = Helper(R[~R.Cell_id.isin(cells_done)]) if a.helper else None  # as the running round: assembled cells are not redone
    if H:  # the helper chooses each sample when it starts it (see HELPER above)
        keys = [k for k in H.late + H.fwd if not os.path.exists(os.path.join(SM, H.path[k]))]  # for the log and the references only
    log(f"{n_all} samples still to quantify in {R.Cell_id.nunique() - len(cells_done)} unfinished cells; this notebook ({TAG}): {len(keys)}")
    if not keys:
        return 0
    sp_of = dict(zip(R.key, R.Species))
    for sp in dict.fromkeys(sp_of[k] for k in keys):  # references first (index build overlaps the first downloads)
        threading.Thread(target=ensure_ref, args=(sp,), daemon=True).start()
    Q = queue.Queue(maxsize=1)

    def next_key():
        if not H:
            yield from keys; return
        while not STOP.is_set() and time.time() - T0 <= a.hours * 3600:
            k, wait = H.next()
            if k:
                H.taken.add(k); yield k
            elif wait:
                log("only samples that the running notebook may still start are left: waiting 10 min"); time.sleep(600)
            else:
                return

    def downloader():
        for k in next_key():
            while not STOP.is_set() and sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(DL) for f in fs) > 40e9:
                time.sleep(30)  # disk guard: at most ~40 GB of FASTQ on disk
            if STOP.is_set():
                break
            if time.time() - T0 > a.hours * 3600:
                log("time budget reached: no new downloads"); break
            try:
                Q.put((k, download(R[R.key == k].drop_duplicates("Run")), None))
            except Exception as e:  # noqa: BLE001
                Q.put((k, None, str(e)))
        Q.put(None)

    threading.Thread(target=downloader, daemon=True).start()
    fails = ok = 0
    while True:
        item = Q.get()
        if item is None:
            break
        k, files, err = item
        x = R[R.key == k].iloc[0]
        res = None
        if err is None:
            try:
                res = quant(k, sp_of[k], files, sample_file(x.Record, x.Sample)); ok += 1
            except Exception as e:  # noqa: BLE001
                err = str(e)
            finally:
                for f in files[1] + files[2]:  # FASTQ never stays on disk, whatever salmon did
                    if os.path.exists(f):
                        os.remove(f)
        fails = fails + 1 if err else 0
        res = res or {"Status": "ERROR " + err[:200]}
        log(f"{k:40s} {res.get('Status')} mapped {res.get('Percent_mapped', '')}% {res.get('Seconds', '')} s  "
            f"[{ok}/{len(keys)} samples, {(time.time() - T0) / 3600:.1f} h]")
        merge_tsv(QC, [{"Record": x.Record, "Sample": x.Sample, "Species": x.Species, "Runs": ";".join(R[R.key == k].Run.unique()),
                        "Layout": x.Layout, **res, "Date": str(date.today())}], ["Record", "Sample"])
        push(f"FASTQ sample {k} ({TAG}, Kaggle)")
        if fails >= 3:
            log("3 samples failed in a row: stopping (see the errors in the QC table)"); STOP.set(); break
    log(f"finished: {ok} of {len(keys)} samples of this notebook quantified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
