"""C4a - RNA-seq count tables per analysis cell, with basic quality checks (protocol 8: limma-voom on raw counts).
For every cell that C3b marked OK and whose data are GEO count tables (plans 'GEO counts' and 'manual' in C2a), the
sample columns listed in C3_samples.tsv are read, put into one gene x sample matrix and checked:
  raw-count check  - share of integer values (normalised / FPKM tables are flagged, not used)
  library size     - total counts per sample
  sex check        - Xist v Y-chromosome genes (Ddx3y, Kdm5d, Uty, Eif2s3y), compared with the sex given in GEO
  outlier flag     - median correlation of a sample with the others in its cell (log2 CPM, 2,000 most expressed genes),
                     flagged when below the cell median - 4 MAD; nothing is removed automatically
Arrays (CEL / series matrix) are handled in C4b.

Run on the server, in the ndad environment, from the repository root:
    python analysis/rodent/C4a_assemble_counts.py                 # all cells, all CPU cores
    python analysis/rodent/C4a_assemble_counts.py --resume        # keep cells already done (after an interruption)
    python analysis/rodent/C4a_assemble_counts.py --record GSE107183   # one record (test)
In the background (the notebook cell returns at once; follow the log):
    nohup python analysis/rodent/C4a_assemble_counts.py --resume > ~/c4a.log 2>&1 &
Outputs: ~/ndad_data/cells/<Record>__c<k>/counts.tsv.gz and samples.tsv (data stay on the server);
         analysis/rodent/C4a_cells.tsv (one row per cell) and C4a_samples_qc.tsv (one row per sample) - commit these two."""
import argparse, gzip, io, json, os, re, sys, tarfile, warnings
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from types import SimpleNamespace
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
RAW = os.path.expanduser("~/ndad_data/raw")
OUT = os.path.expanduser("~/ndad_data/cells")
sys.path.insert(0, HERE)
from c3_rules import RULES  # noqa: E402

SEXGENES = {"Xist": ["XIST", "ENSMUSG00000086503"],
            "Y": ["DDX3Y", "KDM5D", "UTY", "EIF2S3Y", "ENSMUSG00000069045", "ENSMUSG00000056673", "ENSMUSG00000068457", "ENSMUSG00000069049"]}
_cache = {}
S = G = None
RESUME = False
REDO = set()


def find(acc, rec, fname):
    for g in [acc] + [r.get("CG") for r in RULES.get(rec, []) if r.get("CG")]:
        p = os.path.join(RAW, g, fname)
        if os.path.exists(p):
            return p
    return None


def best_header_index(rows):
    filled = [sum(c not in (None, "") and not str(c).startswith("=") for c in r) for r in rows]
    return int(np.argmax(filled)) if filled else 0


def table_start(lines):
    """Index of the header (or first data) line and the separator: comment lines and any preamble are skipped by taking the
    first line whose field count matches the usual field count of the lines below it."""
    lines = [l.rstrip("\r\n") for l in lines[:80]]
    def sep_of(l):
        return "\t" if "\t" in l else "," if "," in l else r"\s+"
    def nf(l):
        return len(re.split(sep_of(l), l.strip())) if l.strip() and not l.lstrip('"').startswith(("#", "!")) else 0
    counts = [nf(l) for l in lines]
    body = [c for c in counts if c >= 2]
    if not body:
        return 0, "\t"
    mode = max(set(body), key=body.count)
    for i, c in enumerate(counts):
        if c in (mode, mode - 1) and c >= 2 and (i + 1 >= len(counts) or counts[i + 1] == mode):
            return i, sep_of(lines[i])
    return 0, sep_of(lines[0])


def read_table(p, want=()):
    """Whole table of a text / xlsx / old xls file. For Excel, the header row is the row (of the first 15) that holds the
    wanted sample columns (pandas reads formula cells as numbers, so a 'library size' row can look like a header)."""
    key = (p, tuple(sorted(want)))
    if key in _cache:
        return _cache[key]
    if re.search(r"\.xlsx$|\.xls(\.gz)?$", p):
        if p.endswith(".xlsx"):
            src, kw = p, {}
            try:
                head = pd.read_excel(src, header=None, nrows=15)
            except Exception:  # some files only open with the calamine reader (pip install python-calamine)
                kw = {"engine": "calamine"}; head = pd.read_excel(src, header=None, nrows=15, **kw)
        else:
            op = gzip.open if p.endswith(".gz") else open
            with op(p, "rb") as h:
                src = io.BytesIO(h.read())
            kw = {"engine": "xlrd"}; head = pd.read_excel(src, header=None, nrows=15, **kw); src.seek(0)
        rows = head.astype(object).where(head.notna(), None).values.tolist()
        hits = [sum(str(c).strip() in want for c in r) for r in rows]
        hrow = int(np.argmax(hits)) if want and max(hits) > 0 else best_header_index(rows)
        df = pd.read_excel(src, header=hrow, **kw)
    else:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", errors="replace") as h:
            lines = h.readlines()
        skip, sep = table_start(lines)
        split = (lambda l: re.split(sep, l.rstrip("\r\n"))) if sep != r"\s+" else (lambda l: l.split())
        if skip > 0 and not lines[skip - 1].lstrip('"').startswith(("#", "!")):
            # a header line with spurious empty names (e.g. 'gene_id<TAB><TAB><TAB>A10...') has another field count than the data,
            # so table_start passes over it: take it back when its non-empty names fit the first data line
            prev, cur = split(lines[skip - 1]), split(lines[skip])
            names = [x for x in prev[1:] if x.strip().strip('"')]
            num = lambda x: re.fullmatch(r"-?[\d.]+([eE][-+]?\d+)?", x.strip().strip('"')) is not None
            if names and len(names) == len(cur) - 1 and not all(num(x) for x in names) and all(num(x) for x in cur[1:] if x.strip()):
                skip -= 1
        hdr = re.split(sep, lines[skip].rstrip("\r\n")) if sep != r"\s+" else lines[skip].split()
        nxt = re.split(sep, lines[skip + 1].rstrip("\r\n")) if sep != r"\s+" else lines[skip + 1].split()
        if len(hdr) > len(nxt) and any(h.strip().strip('"') == "" for h in hdr[1:]):
            hdr = [hdr[0]] + [h for h in hdr[1:] if h.strip().strip('"') != ""]  # spurious empty names in the header line
            df = pd.read_csv(io.StringIO("".join(lines[skip + 1:])), sep=sep, header=None, names=[h.strip().strip('"') for h in hdr],
                             low_memory=False)
        else:
            df = pd.read_csv(io.StringIO("".join(lines[skip:])), sep=sep, low_memory=False)
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    _cache[key] = df
    return df


GENEID = re.compile(r"^(ENS[A-Z]*[GT]\d+|[A-Za-z][\w\-.:|()/]*)$")


def id_score(v):
    """How much a column looks like gene IDs: share of unique values x share of values with a letter in ID form."""
    v = pd.Series(v).astype(str).str.strip()
    if not len(v):
        return 0.0
    return v.nunique() / len(v) * v.str.match(GENEID).mean() * (v.str.contains(r"[A-Za-z]").mean())


def gene_index(df, sample_cols):
    """Gene IDs: the index or the non-sample column that looks most like gene IDs (unique, text, ID form).
    A table without such a column raises an error, so a count column is never taken for the gene IDs."""
    cands = [("__index__", df.index)] if not isinstance(df.index, pd.RangeIndex) else []
    cands += [(c, df[c]) for c in df.columns if c not in sample_cols and not pd.api.types.is_float_dtype(df[c])]
    named = lambda c: bool(re.search(r"gene|^id$|ensembl|symbol|feature|tracking|name|unnamed|^$", str(c), re.I))
    def score(c, v):
        sc = id_score(v) + 0.05 * named(c)
        if sc < 0.5 and named(c) and c != "__index__" and pd.Series(v).astype(str).str.fullmatch(r"\d+").mean() > 0.99 \
                and pd.Series(v).nunique() == len(v):
            sc = 0.6  # numeric Entrez gene IDs in a column named like a gene-ID column
        return sc
    scored = sorted(((score(c, v), c, v) for c, v in cands), key=lambda x: -x[0])
    if not scored or scored[0][0] < 0.5:
        raise ValueError("no gene-ID column found in the table")
    return pd.Index(scored[0][2]).astype(str)


def gene_key(ids):
    """One gene per row: exon IDs (GENE:001) and transcript strings holding a gene ID (ENSMUST..|ENSMUSG..|...) map to the gene."""
    ids = pd.Series(ids, dtype=str)
    ens = ids.str.extract(r"(ENS[A-Z]*G\d+)", expand=False)
    exon = ids.str.extract(r"^(.+?)[:]\d+$", expand=False)
    key = ens.where(ens.notna() & ids.str.contains(r"\||ENS[A-Z]*T\d+|:\d+$"), exon.where(exon.notna(), ids))
    return key.str.replace(r"\.\d+$", "", regex=True).values


_tars = {}


def from_tar(p, member):
    """One per-sample file inside a GEO RAW.tar: gene -> count. The archive is indexed once (no re-scan per sample)."""
    if p not in _tars:
        t = tarfile.open(p)
        _tars[p] = (t, {m.name: m for m in t.getmembers()})
    t, idx = _tars[p]
    data = t.extractfile(idx[member]).read()
    if member.endswith(".gz"):
        data = gzip.decompress(data)
    first = data[:40000].decode("utf-8", "replace").splitlines()
    skip, sep = table_start(first)
    last = re.split(sep, first[skip].strip())[-1].strip('"') if first else ""
    has_header = not re.match(r"^-?[\d.]+(e[+-]?\d+)?$", last, re.I)
    df = pd.read_csv(io.BytesIO(data), sep=sep, header=0 if has_header else None, skiprows=skip, low_memory=False)  # fast C parser
    df = df[~df.iloc[:, 0].astype(str).str.match(r"^(#|__|N_|!)")]
    for c in df.columns[1:]:  # columns read as text because of a stray value: numeric if >= 95 % of values are numbers
        if not pd.api.types.is_numeric_dtype(df[c]):
            x = pd.to_numeric(df[c], errors="coerce")
            if x.notna().mean() >= 0.95:
                df[c] = x
    hdr = [str(c) for c in df.columns] if has_header else None
    numeric = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    if hdr and any(h in ("expected_count", "NumReads", "est_counts") for h in hdr):
        col = next(h for h in ("expected_count", "NumReads", "est_counts") if h in hdr)
    elif df.shape[1] == 4 and len(numeric) == 3:  # STAR ReadsPerGene: unstranded unless clearly stranded
        s = df[numeric].sum()
        col = numeric[1] if s.iloc[1] > 4 * s.iloc[2] else numeric[2] if s.iloc[2] > 4 * s.iloc[1] else numeric[0]
    else:  # a column named like counts, else the integer-valued numeric column with the largest total (not FPKM / TPM / length)
        named = [c for c in numeric if re.search(r"count|reads", str(c), re.I) and not re.search(r"fpkm|tpm|rpkm|norm", str(c), re.I)]
        ints = [c for c in numeric if (df[c].dropna() == df[c].dropna().round()).mean() > 0.99
                and not re.search(r"length|start|end|^len$|width", str(c), re.I)]
        col = named[0] if named else max(ints, key=lambda c: df[c].sum()) if ints else numeric[-1]
    return pd.Series(pd.to_numeric(df[col], errors="coerce").values, index=df.iloc[:, 0].astype(str).values)


def norm_id(g):
    return re.sub(r"\.\d+$", "", str(g)).upper()


def sex_call(counts):
    lib = counts.sum()
    ids = pd.Series(counts.index.map(norm_id), index=counts.index)
    def cpm(names):
        rows = counts.loc[ids[ids.isin(names)].index]
        return rows.sum() / lib * 1e6 if len(rows) else None
    x, y = cpm(SEXGENES["Xist"]), cpm(SEXGENES["Y"])
    if x is None or y is None:
        return pd.Series("n/a", index=counts.columns)
    return pd.Series(np.where((y > 5) & (x < 0.5 * y + 5), "M", np.where((x > 10) & (y < 2), "F", "?")), index=counts.columns)


def geo_sex(char):
    m = re.search(r"\b(sex|gender)\s*:\s*(\w+)", char, re.I)
    if not m:
        return ""
    v = m.group(2).lower()
    return "M" if v.startswith("m") else "F" if v.startswith("f") else ""


def do_cell(c):
    """One analysis cell -> (report row, per-sample QC rows). Uses the tables loaded in main (S, G)."""
    qc = []
    acc = c.Record.split(":")[0]
    cid = f"{c.Record.replace(':', '_')}__c{c.Cell}"
    s = S[(S.Record == c.Record) & (S.Cell == c.Cell) & (S.Data_column != "")].drop_duplicates("Data_column")
    rule = {r["cell"]: r for r in RULES.get(c.Record, [])}.get(int(c.Cell), {})
    row = {"Cell_id": cid, "Record": c.Record, "Cell": c.Cell, "Role": c.Role, "Tissue": c.Tissue, "Expected": c.Expected}
    try:
        cols = {}
        for dc in s.itertuples():
            f, col = dc.Data_column.split("::", 1)
            p = find(acc, c.Record, f)
            if f.endswith(".tar"):
                cols[dc.Data_column] = from_tar(p, col)
            else:
                df = read_table(p, set(s.Data_column.str.split("::", n=1).str[1]))
                if rule.get("transposed"):
                    df = df.set_index(df.columns[0]).T
                    cols[dc.Data_column] = pd.to_numeric(df[col], errors="coerce")
                else:
                    if col not in df.columns:
                        raise KeyError(f"column {col!r} not in {f}")
                    gi = gene_index(df, set(s.Data_column.str.split("::", n=1).str[1]))
                    x = df[col]
                    x = x.iloc[:, 0] if isinstance(x, pd.DataFrame) else x  # repeated names: first block = counts
                    cols[dc.Data_column] = pd.Series(pd.to_numeric(x, errors="coerce").values, index=gi.values)
        nfiles = len({k.split("::")[0] if not k.split("::")[0].endswith(".tar") else "tar" for k in cols})
        cols = {k: v.groupby(gene_key(v.index)).sum(min_count=1) for k, v in cols.items()}  # exons / transcripts -> genes
        M = pd.DataFrame(cols)
        M = M.dropna(how="any") if nfiles > 1 else M.dropna(how="all").fillna(0)  # several files: genes present in all of them
        M = M[~M.index.str.match(r"^(__|N_)")]
        nfeat = sum(len(v) for v in cols.values()) // max(len(cols), 1)
        if rule.get("lanes") and (s.GSM != "").all():  # lanes of one animal summed (author files: one column per animal already)
            unit = s.set_index("Data_column").Title.str.replace(rule["lanes"], "", regex=True)
            M = M.T.groupby(unit.reindex(M.columns).values).sum().T
            grp = s.assign(U=s.Title.str.replace(rule["lanes"], "", regex=True)).drop_duplicates("U").set_index("U").Group
        else:
            grp = s.set_index("Data_column").Group
        grp = grp.reindex(M.columns)
        integer = float((M.values == np.round(M.values)).mean())
        lib = M.sum()
        tpm_like = bool(np.allclose(lib[lib > 0], 1e6, rtol=0.02))  # every sample sums to one million: TPM, not counts
        raw = (integer > 0.99 or (lib.median() > 2e6 and not tpm_like and float((M.values < 0).mean()) == 0)) \
            and M.values.max() > 50  # integers, or expected counts (RSEM / salmon, rounded later); log or FPKM values fail
        ok = lib > 0
        logcpm = np.log2(M.loc[:, ok] / lib[ok] * 1e6 + 1)
        top = logcpm.loc[logcpm.mean(axis=1).sort_values().index[-2000:]]
        cor = top.corr().where(~np.eye(top.shape[1], dtype=bool)).median()
        mad = (cor - cor.median()).abs().median()
        outl = cor < cor.median() - 4 * max(mad, 0.005)
        sx = sex_call(M.loc[:, ok]) if raw else pd.Series("n/a", index=M.columns)
        gsm = s.set_index("Data_column").GSM.reindex(M.columns).fillna("")
        os.makedirs(os.path.join(OUT, cid), exist_ok=True)
        M.round().astype("int64").to_csv(os.path.join(OUT, cid, "counts.tsv.gz"), sep="\t", compression="gzip") if raw else \
            M.to_csv(os.path.join(OUT, cid, "values_not_counts.tsv.gz"), sep="\t", compression="gzip")
        smp = pd.DataFrame({"Sample": M.columns, "Group": grp.values, "GSM": gsm.values,
                            "GEO_char": [G.char.get(g, "") for g in gsm.values]})
        smp.to_csv(os.path.join(OUT, cid, "samples.tsv"), sep="\t", index=False)
        for i, col in enumerate(M.columns):
            gs = geo_sex(smp.GEO_char.iloc[i])
            qc.append({"Cell_id": cid, "Sample": col.split("::")[-1], "GSM": gsm.iloc[i], "Group": grp.iloc[i], "Library": int(lib.iloc[i]),
                       "Median_cor": round(float(cor.get(col, np.nan)), 3), "Outlier_flag": bool(outl.get(col, False)),
                       "Sex_GEO": gs, "Sex_data": sx.get(col, ""), "Sex_mismatch": bool(gs and sx.get(col, "") in ("M", "F") and gs != sx.get(col))})
        n = f"{(grp == 'control').sum()}v{(grp == 'case').sum()}"
        row.update({"Genes": M.shape[0], "Example_IDs": ";".join(map(str, M.index[:3])), "Files": nfiles, "N_data": n, "Integer_share": round(integer, 3), "Raw_counts": raw, "TPM_like": tpm_like,
                    "Lib_min": int(lib.min()), "Lib_median": int(lib.median()), "Outliers": int(outl.sum()),
                    "Sex_mismatch": sum(q["Sex_mismatch"] for q in qc if q["Cell_id"] == cid),
                    "Status": "ready" if raw and n == c.Expected or (raw and rule.get("expect_cols") == n) or (raw and rule.get("expect") == n)
                    else "not raw counts" if not raw else f"n differs ({n})"})
    except Exception as e:
        row.update({"Status": f"ERROR {e.__class__.__name__}: {str(e)[:150]}"})
    with open(os.path.join(OUT, cid, "report.json") if os.path.isdir(os.path.join(OUT, cid)) else os.devnull, "w") as h:
        json.dump({"row": row, "qc": qc}, h, default=str)
    return row, qc


def do_record(cs):
    """All cells of one record in one worker, so its files are read once."""
    out = []
    for c in cs:
        cid = f"{c.Record.replace(':', '_')}__c{c.Cell}"
        rep = os.path.join(OUT, cid, "report.json")
        if RESUME and os.path.exists(rep) and c.Record not in REDO:
            with open(rep) as h:
                d = json.load(h)
            out.append((d["row"], d["qc"]))
        else:
            out.append(do_cell(c))
    _cache.clear(); _tars.clear()
    return out


def main():
    global S, G, RESUME
    ap = argparse.ArgumentParser()
    ap.add_argument("--record", default="")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="parallel workers (default: all CPU cores)")
    ap.add_argument("--resume", action="store_true", help="keep cells already done (report.json present)")
    ap.add_argument("--skip", default="", help="comma list of records to leave out of this run")
    ap.add_argument("--redo", default="", help="comma list of records to recompute even with --resume")
    a = ap.parse_args(); RESUME = a.resume
    REDO.update(x for x in a.redo.split(",") if x)
    K = pd.read_csv(HERE + "C3_check.tsv", sep="\t", dtype=str).fillna("")
    S = pd.read_csv(HERE + "C3_samples.tsv", sep="\t", dtype=str).fillna("")
    P = pd.read_csv(HERE + "C2a_file_plan.tsv", sep="\t", dtype=str).fillna("").set_index("Record")
    G = pd.read_csv(ROOT + "search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("").drop_duplicates("GSM").set_index("GSM")
    K = K[(K.Status == "OK") & K.Record.map(P.Plan).isin(["GEO counts", "manual"])]
    if a.record:
        K = K[K.Record == a.record]
    if a.skip:
        K = K[~K.Record.isin(a.skip.split(","))]
    groups = [[SimpleNamespace(**r) for r in g.to_dict("records")] for _, g in K.groupby("Record", sort=False)]
    groups.sort(key=lambda g: -float(P.Size_MB.get(g[0].Record, 0) or 0))  # biggest records first, so no worker is left with one at the end
    print(f"{len(K)} cells in {len(groups)} records; {a.jobs} workers", flush=True)
    cells, qc, done = [], [], 0
    with ProcessPoolExecutor(a.jobs, mp_context=multiprocessing.get_context("fork")) as ex:  # fork: workers share the loaded tables
        for fut in as_completed([ex.submit(do_record, g) for g in groups]):
            for row, q in fut.result():
                cells.append(row); qc += q; done += 1
                print(f"[{done}/{len(K)}] {row['Cell_id']:28s} {row.get('Status')}", flush=True)
    C = pd.DataFrame(cells)
    C.to_csv(HERE + "C4a_cells.tsv", sep="\t", index=False)
    pd.DataFrame(qc).to_csv(HERE + "C4a_samples_qc.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C4a_cells.tsv and C4a_samples_qc.tsv\n")
    print(C.Status.str.replace(r"\(.*|:.*", "", regex=True).value_counts().to_string())
    if len(qc):
        Q = pd.DataFrame(qc)
        print(f"\nSamples: {len(Q)}; outlier flags: {Q.Outlier_flag.sum()}; sex mismatches (GEO v data): {Q.Sex_mismatch.sum()}")


if __name__ == "__main__":
    sys.exit(main())
