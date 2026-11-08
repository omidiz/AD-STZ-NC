"""F2 - FASTQ -> salmon -> gene counts per cell (protocol 8.1), for the cells of F1_fastq_runs.tsv. Made for a Kaggle commit run.
Reference: Ensembl 112 cDNA + ncRNA (mouse GRCm39, rat mRatBN7.2), salmon index k = 31 without decoys; transcript -> gene from the
FASTA headers. Per sample: the FASTQ files of all its runs are downloaded from ENA (HTTPS, aria2c or curl, MD5 checked), quantified
with 'salmon quant -l A' (library type detected), and deleted; quant.sf is kept (gzip) in the notebook output.
Per cell, once all its samples are quantified: gene counts as tximport 'lengthScaledTPM' (gene TPM x mean gene length over the
cell's samples, scaled to the sample's mapped read count), rounded; written to analysis/rodent/fastq/cells/<cell>/counts.tsv.gz with
samples.tsv (group, GSM, GEO characteristics, runs, mapping rate) and cell.tsv (one-row summary), and pushed to GitHub at once,
so a run stopped by the 12-h limit keeps every finished cell. Cells already in fastq/cells/ are skipped (resume across runs).
Downloads run one sample ahead of salmon (network and CPU overlap). No new sample is started after --hours.
Run (Kaggle, via run_fastq_kaggle.sh):  python analysis/rodent/F2_fastq_quant.py --priority 1 --hours 10
Local test:  --work DIR --quant DIR --ref DIR --no-push --cells CELL_ID"""
import argparse, gzip, json, os, queue, random, re, shutil, subprocess, sys, threading, time
from datetime import date
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
SALMON = os.environ.get("SALMON", "salmon")  # run_fastq_kaggle.sh sets the binary that passed 'salmon --version'
STOP = threading.Event()
ROOT = os.path.abspath(HERE + "../..") + "/"
ENS = {"Mus musculus": ("mus_musculus", "Mus_musculus.GRCm39", "mouse"),
       "Rattus norvegicus": ("rattus_norvegicus", "Rattus_norvegicus.mRatBN7.2", "rat")}
p = argparse.ArgumentParser()
p.add_argument("--priority", default="1", help="priorities to quantify, e.g. 1 or 2,3 (F1: 1 nicotine x AD tissue, 2 nicotine, 3 AD)")
p.add_argument("--shard", default="", help="i/n: share i of n of the selected cells, split by FASTQ size (parallel notebooks)")
p.add_argument("--cells", default="", help="comma-separated cell IDs (default: all pending cells of the priority)")
p.add_argument("--hours", type=float, default=10.0, help="no new sample is started after this many hours")
p.add_argument("--threads", type=int, default=os.cpu_count() or 4)
p.add_argument("--work", default="/kaggle/temp/fastq_work"); p.add_argument("--quant", default="/kaggle/working/fastq_quant")
p.add_argument("--ref", default="/kaggle/temp/ref"); p.add_argument("--no-push", action="store_true")
p.add_argument("--runs", default=HERE + "F1_fastq_runs.tsv"); p.add_argument("--outdir", default=HERE, help="where fastq/cells/ and the TSVs go")
a = p.parse_args()
T0 = time.time()
OUT = os.path.join(a.outdir, "")
FQ = OUT + "fastq/cells/"
QC = OUT + "fastq/F2_fastq_qc_p" + a.priority.replace(",", "") + (("_s" + a.shard.replace("/", "of")) if a.shard else "") + ".tsv"
DL = os.path.join(a.work, "dl")
for d in (DL, a.quant, a.ref, FQ):
    os.makedirs(d, exist_ok=True)


def log(*x):
    print(time.strftime("%H:%M:%S"), *x, flush=True)


def run(cmd, **kw):
    return subprocess.run(cmd, shell=isinstance(cmd, str), check=True, **kw)


def safe(s):
    return re.sub(r"[^\w.-]", "_", s)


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


def download(key, runs):
    """All FASTQ files of one sample -> (paired, [R1...], [R2...]) or (False, [files], [])."""
    r1, r2, single = [], [], []
    try:
        return _download(runs, r1, r2, single)
    except Exception:
        for f in r1 + r2 + single:  # a failed sample leaves nothing on disk
            if os.path.exists(f):
                os.remove(f)
        raise


def _download(runs, r1, r2, single):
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


# ---------- quantification ----------
def quant(key, species, files):
    idx, _ = ensure_ref(species)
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
    dest = os.path.join(a.quant, safe(key) + ".sf.gz")
    with open(os.path.join(out, "quant.sf"), "rb") as h, gzip.open(dest, "wb") as o:
        shutil.copyfileobj(h, o)
    shutil.rmtree(out, ignore_errors=True)
    for f in x1 + x2:
        if os.path.exists(f):
            os.remove(f)
    return {"Reads_processed": meta.get("num_processed"), "Percent_mapped": round(meta.get("percent_mapped", 0), 2),
            "Library_type": ",".join(meta.get("library_types", [])), "Seconds": int(time.time() - t), "Status": "done"}


def gene_counts(samples, t2g):
    """tximport countsFromAbundance = 'lengthScaledTPM' on the samples of one cell (columns = samples)."""
    cnt, abd, ln, mean_len = {}, {}, {}, None
    for s, f in samples.items():
        q = pd.read_csv(f, sep="\t")
        q["gene"] = q.Name.map(t2g); q = q.dropna(subset=["gene"])
        g = q.groupby("gene")
        a_ = g.TPM.sum(); cnt[s] = g.NumReads.sum(); abd[s] = a_
        ln[s] = ((q.TPM * q.EffectiveLength).groupby(q.gene).sum() / a_).where(a_ > 0)
        if mean_len is None:
            mean_len = g.EffectiveLength.mean()
    C, A, L = pd.DataFrame(cnt), pd.DataFrame(abd), pd.DataFrame(ln)
    rm = L.mean(axis=1)
    L = L.apply(lambda c: c.fillna(rm))  # a sample where the gene has no abundance: the gene's mean length in the other samples
    L = L.apply(lambda c: c.fillna(mean_len.reindex(L.index)))  # no abundance in any sample: mean effective length of its transcripts
    new = A.mul(L.mean(axis=1), axis=0)
    out = (new * (C.sum() / new.sum())).round().astype(int)
    return out[(out > 0).any(axis=1)]


# ---------- bookkeeping ----------
def merge_tsv(path, rows, keys):
    new = pd.DataFrame(rows)
    if os.path.exists(path):
        old = pd.read_csv(path, sep="\t", dtype=str).fillna("")
        new = pd.concat([old, new.astype(str)], ignore_index=True).drop_duplicates(keys, keep="last")
    new.to_csv(path, sep="\t", index=False)


def push(msg):
    if a.no_push:
        return
    # every notebook writes only its own files (its cells' folders and its own QC table), so parallel notebooks never conflict
    subprocess.run(f"cd {ROOT} && git add analysis/rodent/fastq {os.path.relpath(QC, ROOT)} && git commit -qm '{msg}'", shell=True)
    for i in range(8):  # another notebook may push at the same moment: fetch its commits and try again after a random wait
        r = subprocess.run(f"cd {ROOT} && git pull -q --rebase origin protocol-nd-ad-v1 && git push -q origin protocol-nd-ad-v1", shell=True)
        if r.returncode == 0:
            log("pushed:", msg); return
        subprocess.run(f"cd {ROOT} && git rebase --abort", shell=True, stderr=subprocess.DEVNULL)
        time.sleep(random.uniform(5, 20) * (i + 1))
    log("push failed (kept locally; the next push sends it):", msg)


def main():
    v = subprocess.run([SALMON, "--version"], capture_output=True, text=True)
    if v.returncode != 0:
        log(f"salmon does not run ({SALMON}, exit {v.returncode}): nothing is downloaded"); return 2
    log((v.stdout or v.stderr).strip())
    R = pd.read_csv(a.runs, sep="\t", dtype=str).fillna("")
    R["key"] = R.Record + "::" + R.Sample
    want = [c for c in a.cells.split(",") if c]
    cells = R[R.Priority.isin(a.priority.split(",")) if not want else R.Cell_id.isin(want)]
    if a.shard:  # fixed split for parallel notebooks: (record, tissue) units, largest first, into the lightest share (by FASTQ bytes);
        # a unit keeps samples shared by several cells (common controls) in one notebook; the split depends only on F1, not on progress
        i, n = (int(x) for x in a.shard.split("/"))
        u = cells.drop_duplicates(["Record", "Tissue", "Run"]).assign(B=lambda x: pd.to_numeric(x.Bytes, errors="coerce").fillna(0)) \
            .groupby(["Record", "Tissue"]).B.sum().reset_index().sort_values(["B", "Record", "Tissue"], ascending=[False, True, True])
        load, mine = [0.0] * n, set()
        for r in u.itertuples():
            j = min(range(n), key=lambda x: (load[x], x)); load[j] += r.B
            if j == i:
                mine.add((r.Record, r.Tissue))
        cells = cells[[(x, y) in mine for x, y in zip(cells.Record, cells.Tissue)]]
        log(f"shard {a.shard}: {', '.join(f'{x}:{y}' for x, y in sorted(mine))} ({load[i] / 1e9:.0f} GB)")
    gb = cells.drop_duplicates(["Cell_id", "Run"]).assign(B=lambda x: pd.to_numeric(x.Bytes, errors="coerce").fillna(0)) \
        .groupby("Cell_id").agg(P=("Priority", "first"), B=("B", "sum"))
    order = list(gb.sort_values(["P", "B"]).index)  # by priority, then smallest download first (more cells finished per run)
    pending = [c for c in order if not os.path.exists(os.path.join(FQ, c, "counts.tsv.gz"))]
    log(f"{len(order)} cells selected, {len(order) - len(pending)} already done, {len(pending)} to quantify")
    if not pending:
        return
    keys = list(dict.fromkeys(R[R.Cell_id.isin(pending)].sort_values("Cell_id", key=lambda s: s.map({c: i for i, c in enumerate(pending)})).key))
    sp_of = dict(zip(R.key, R.Species))
    G = pd.read_csv(ROOT + "search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str, usecols=["GSM", "char"]).fillna("").drop_duplicates("GSM")
    char = dict(zip(G.GSM, G.char))
    done = {k: os.path.join(a.quant, safe(k) + ".sf.gz") for k in keys if os.path.exists(os.path.join(a.quant, safe(k) + ".sf.gz"))}
    qc = {}
    for sp in dict.fromkeys(sp_of[k] for k in keys):  # references first (index build overlaps the first downloads)
        threading.Thread(target=ensure_ref, args=(sp,), daemon=True).start()
    Q = queue.Queue(maxsize=1)

    def downloader():
        for k in keys:
            if k in done:
                continue
            while not STOP.is_set() and sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(DL) for f in fs) > 40e9:
                time.sleep(30)  # disk guard: at most ~40 GB of FASTQ on disk
            if STOP.is_set():
                break
            if time.time() - T0 > a.hours * 3600:
                log("time budget reached: no new downloads"); break
            try:
                Q.put((k, download(k, R[R.key == k].drop_duplicates("Run")), None))
            except Exception as e:  # noqa: BLE001
                Q.put((k, None, str(e)))
        Q.put(None)

    threading.Thread(target=downloader, daemon=True).start()
    fails = 0
    while True:
        item = Q.get()
        if item is None:
            break
        k, files, err = item
        if err is None:
            try:
                qc[k] = quant(k, sp_of[k], files); done[k] = os.path.join(a.quant, safe(k) + ".sf.gz")
            except Exception as e:  # noqa: BLE001
                err = str(e)
            finally:
                for f in files[1] + files[2]:  # FASTQ never stays on disk, whatever salmon did
                    if os.path.exists(f):
                        os.remove(f)
        fails = fails + 1 if err else 0
        if err:
            qc[k] = {"Status": "ERROR " + err[:200]}
        log(f"{k:40s} {qc[k].get('Status')} mapped {qc[k].get('Percent_mapped', '')}% "
            f"{qc[k].get('Seconds', '')} s  [{len(done)}/{len(keys)} samples, {(time.time() - T0) / 3600:.1f} h]")
        x = R[R.key == k].iloc[0]
        merge_tsv(QC, [{"Record": x.Record, "Sample": x.Sample, "Species": x.Species, "Runs": ";".join(R[R.key == k].Run.unique()),
                                             "Layout": x.Layout, **qc[k], "Date": str(date.today())}], ["Record", "Sample"])
        if fails >= 3:
            log("3 samples failed in a row: stopping (see the errors in the QC table)"); STOP.set(); break
        for c in list(pending):  # cells whose samples are all quantified -> gene counts, pushed at once
            s = R[R.Cell_id == c].drop_duplicates("key")
            if not s.key.isin(list(done)).all():
                continue
            _, t2g = ensure_ref(s.Species.iloc[0])
            M = gene_counts({r.Sample: done[r.key] for r in s.itertuples()}, t2g)
            os.makedirs(os.path.join(FQ, c), exist_ok=True)
            M.index.name = "gene"; M.to_csv(os.path.join(FQ, c, "counts.tsv.gz"), sep="\t", compression="gzip")
            Q_ = pd.read_csv(QC, sep="\t", dtype=str).fillna("")
            Q_ = Q_[Q_.Record == s.Record.iloc[0]].set_index("Sample")
            sh = pd.DataFrame({"Sample": s.Sample, "Group": s.Group, "GSM": s.GSM, "GEO_char": s.GSM.map(char).fillna(""),
                               "Runs": [";".join(R[R.key == k_].Run.unique()) for k_ in s.key],
                               "Percent_mapped": s.Sample.map(Q_.Percent_mapped).values})
            sh.to_csv(os.path.join(FQ, c, "samples.tsv"), sep="\t", index=False)
            pm = pd.to_numeric(sh.Percent_mapped, errors="coerce")
            pd.DataFrame([{"Cell_id": c, "Record": s.Record.iloc[0], "Species": s.Species.iloc[0], "Tissue": s.Tissue.iloc[0],
                                                       "Class": s.Class.iloc[0], "n_control": int((s.Group == "control").sum()),
                                                       "n_case": int((s.Group == "case").sum()), "Genes": len(M),
                                                       "Mapped_median": round(pm.median(), 1), "Mapped_min": round(pm.min(), 1),
                                                       "Source": "FASTQ (ENA), salmon 1.10 + Ensembl 112, lengthScaledTPM",
                                                       "Status": "ready", "Date": str(date.today())}]).to_csv(
                os.path.join(FQ, c, "cell.tsv"), sep="\t", index=False)
            pending.remove(c)
            log("cell ready:", c, f"{M.shape[1]} samples x {M.shape[0]} genes")
            push(f"FASTQ cell {c} (salmon gene counts, Kaggle)")
    log(f"finished: {len(order) - len(pending)} of {len(order)} cells done; still pending: {', '.join(pending) or 'none'}")
    push("FASTQ stage QC (Kaggle)")


if __name__ == "__main__":
    sys.exit(main())
