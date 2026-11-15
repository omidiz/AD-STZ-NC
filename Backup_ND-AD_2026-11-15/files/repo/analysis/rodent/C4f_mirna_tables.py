"""C4f - miRNA layer B (protocol 9.12): analysis cells of the miRNA stream that have a processed table in GEO, built in the layout of
C4a / C4c (~/ndad_data/cells/<cell>/counts.tsv.gz or values.tsv.gz + samples.tsv), so that C5 analyses them like any other cell.
Cells and groups follow the inventory (Screen3_Cells, role 'miRNA stream'). One reader per record:

  GSE117069  c10-c18  MHb / IPN / NAc; nicotine v TA, acute withdrawal (NAWD) v TA, late withdrawal (NLWD) v TAL; RPM table (xlsx)   values
  GSE280738  c1       dorsal striatum, nicotine withdrawal v saline; DESeq2-normalised table (xlsx)                                  values
  GSE107962  c1       brain, cigarette smoke v sham (2 v 2 pools); miRCURY array raw intensities, mouse probes, median of spots      values
  GSE132177  c2       APP/PS1 v WT, 6 and 9 mo; read counts                                                                         counts
  GSE194137  c1       APP/PS1 v WT, 1/3/6/9 mo; read counts (annotated miRNAs only; novel predictions left out)                     counts
  GSE110743  c1, c2   hippocampus; APPswe/PS1 and Thy-Tau22 v their WT, young and old; normalised log2 table                        values
  GSE52023   c1       hippocampus, 5xFAD (Tg6799) v littermate, 4 and 8 mo; table columns 1-8 follow the GEO sample order           values
  GSE55589   c1       cortex, APP/PS1 v WT (2 v 2); read counts                                                                     counts
  GSE333358  c1       prefrontal cortex, PS19 v WT; DESeq2-normalised table, miRNA rows                                             values
  GSE89983   c1-c4    hippocampus, cortex, cerebellum, brain stem; TPR50 tau v WT, 3 and 6 mo, three F1 backgrounds; log2 tables    values
  GSE122663  c1       microglia, PS19 v WT, both sexes; read counts                                                                 counts
  GSE213122  c1       hippocampus, tau-fragment Tg v WT; Ago-bound small RNA, normalised reads summed per miRNA                     values
  GSE106945  c1  GSE106946 c1   hippocampus, rTg4510 v control, 2 and 6 mo; normalised reads per sample (xlsx), isomiR rows summed  values
  GSE271276  c1, c2   cortex and hippocampus, APP/PSEN1 v WT; NanoString miRNA panel (RCC files), mouse probes, named by accession   values
  GSE138382  c1       hippocampus, APP/PS1 v WT; miRCURY array (GenePix files): 532 nm median minus background, median of spots     values
  GSE129053  c1       rat hippocampus, Abeta injection v sham; the same array type                                                  values

'values' tables are put on log2 and quantile-normalised by C5 when they are on a linear scale (limma-trend); count tables go through
voom. Covariates named in the Note column (age, strain) are read by C5 from the sample characteristics written here; sex is always
tried. miRNA names are kept as the authors give them (only the mouse / rat name of multi-species array labels is taken, and isomiR
or precursor suffixes are removed); they are harmonised in C12.
Not built here (no processed table): PMID:30504847 (counts only in a PDF), GSE277483, GSE176725 / GSE177619 (ENCODE libraries without
controls in the series), PRJNA712946, PRJNA770060, PRJEB39314, E-MTAB-2738. The four miRNA cells that C4a / C4b already build
(GSE104514 c3 c4, GSE166393 c2, GSE149243 c2) stay there.
Files are read from analysis/rodent/extra_sources/mirna_tables/<record>/ (copied unchanged from GEO on 2026-11-13, so that a run does
not depend on the download); a missing file is downloaded from GEO.
Run, from the repository root:   python analysis/rodent/C4f_mirna_tables.py
Output: analysis/rodent/C4f_mirna_cells.tsv (commit it)."""
import glob, gzip, io, os, re, subprocess, sys, tarfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
SRC = HERE + "extra_sources/mirna_tables/"
RAW = os.path.expanduser("~/ndad_data/raw")
OUT = os.path.expanduser("~/ndad_data/cells")
MIR = r"(?:mmu|rno)-(?:miR|let|mir)-?[\w.-]*"


def path(rec, name):
    """File of a record: the copy in the repository, else the download folder, else GEO."""
    for d in (SRC + rec, f"{RAW}/{rec}"):
        if os.path.exists(f"{d}/{name}"):
            return f"{d}/{name}"
    kind = "matrix" if "series_matrix" in name else "suppl"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{rec[:-3]}nnn/{rec}/{kind}/{name}"
    os.makedirs(f"{RAW}/{rec}", exist_ok=True)
    subprocess.run(["curl", "-sS", "-L", "--fail", "--retry", "5", "--retry-all-errors", "-m", "600", "-o", f"{RAW}/{rec}/{name}", url], check=True)
    return f"{RAW}/{rec}/{name}"


def matrix(rec, name=None):
    """GEO series matrix -> one row per sample: GSM, title, source, description, characteristics ('key: value || ...')."""
    f = {}
    for l in gzip.open(path(rec, name or f"{rec}_series_matrix.txt.gz"), "rt", errors="replace"):
        if l.startswith("!Sample_"):
            k, *v = l.rstrip("\n").split("\t")
            f.setdefault(k[8:], []).append([x.strip('"') for x in v])
    n = len(f["geo_accession"][0])
    join = lambda k: [" || ".join(x[i] for x in f.get(k, []) if x[i]) for i in range(n)]
    return pd.DataFrame({"GSM": f["geo_accession"][0], "title": f["title"][0], "source": join("source_name_ch1"), "desc": join("description"),
                         "char": join("characteristics_ch1")})


def collapse(M, how="sum"):
    """Rows with the same name -> one row."""
    M = M[M.index.notna()]
    return (M.groupby(level=0).sum() if how == "sum" else M.groupby(level=0).median()) if not M.index.is_unique else M


def cell(cid, M, groups, chars, kind, note=""):
    """Write one cell; groups: 'control' / 'case' per column of M."""
    M = M.apply(pd.to_numeric, errors="coerce").dropna(how="any")
    M = M[(M > 0).sum(axis=1) >= 2]
    d = os.path.join(OUT, cid); os.makedirs(d, exist_ok=True)
    for old in ("counts.tsv.gz", "values.tsv.gz"):
        if os.path.exists(os.path.join(d, old)):
            os.remove(os.path.join(d, old))
    name = "counts.tsv.gz" if kind == "counts" else "values.tsv.gz"
    M.index.name = "miRNA"
    (M.round().astype("int64") if kind == "counts" else M.round(4)).to_csv(os.path.join(d, name), sep="\t", compression="gzip")
    pd.DataFrame({"Sample": M.columns, "Group": groups, "GSM": "", "GEO_char": chars}).to_csv(os.path.join(d, "samples.tsv"), sep="\t", index=False)
    n = f"{sum(g == 'control' for g in groups)}v{sum(g == 'case' for g in groups)}"
    print(f"{cid}: {M.shape[0]} miRNAs, {n} ({kind})", flush=True)
    return {"Cell_id": cid, "Genes": M.shape[0], "Example_IDs": ";".join(M.index[:3].astype(str)), "N_data": n, "Kind": kind,
            "Lib_median": int(M.sum().median()), "Note": note, "Status": "ready" if kind == "counts" else "ready-values"}


def pick(M, ctl, case):
    """Columns matching the control and the case regex, with their groups."""
    c = [x for x in M.columns if re.search(ctl, str(x))]; k = [x for x in M.columns if re.search(case, str(x))]
    return M[c + k], ["control"] * len(c) + ["case"] * len(k)


def gse117069():
    out = []
    X = pd.read_excel(path("GSE117069", "GSE117069_miRNA_RPM_75_samples.xlsx"), sheet_name=None)
    for k, (case, ctl, t) in enumerate([(c, ctl, t) for c, ctl in (("Nic", "TA"), ("NAWD", "TA"), ("NLWD", "TAL")) for t in ("MHb", "IPN", "NAc")], 10):
        S = X[t].rename(columns=lambda c: str(c).strip()).set_index("miRNA")
        S = S[[c for c in S.columns if re.fullmatch(rf"{t}_[A-Za-z]+\d+", c)]]
        M, g = pick(S, rf"^{t}_{ctl}\d", rf"^{t}_{case}\d")
        out.append(cell(f"GSE117069__c{k}", collapse(M), g, [f"tissue: {t}"] * len(g), "values"))
    return out


def gse280738():
    X = pd.read_excel(path("GSE280738", "GSE280738_processed_data_DESeq2_.xlsx")).set_index("name")
    M, g = pick(X, r"\.Con$", r"\.NW$")
    return [cell("GSE280738__c1", collapse(M), g, [""] * len(g), "values")]


def gse107962():
    X = pd.read_csv(path("GSE107962", "GSE107962_non-normalized.txt.gz"), sep="\t")
    m = matrix("GSE107962"); m = m[m.char.str.contains("organs: Brain")]
    m["col"] = m.desc.str.extract(r"(DISSALMouse3Kv2\.0_\d+)")[0]
    X.index = X.Row_ID.astype(str).str.extract(rf"({MIR.replace('(?:mmu|rno)', 'mmu')})")[0]
    M = collapse(X[m.col.tolist()], "median")
    g = np.where(m.char.str.contains("treatment: Sham"), "control", "case")
    return [cell("GSE107962__c1", M, list(g), m.char.tolist(), "values")]


def gse132177():
    X = pd.read_csv(path("GSE132177", "GSE132177_miRNA_Readcount_TPM.txt.gz"), sep="\t", index_col=0)
    X = X[[c for c in X.columns if c.endswith(".readcount")]].rename(columns=lambda c: c.replace(".readcount", ""))
    M, g = pick(X, r"^WT\d", r"^AD\d")
    return [cell("GSE132177__c2", collapse(M), g, ["age: " + c.split("_")[1] for c in M.columns], "counts", "age covariate")]


def gse194137():
    X = pd.read_csv(path("GSE194137", "GSE194137_all_counts.txt.gz"), sep="\t", index_col=0, encoding="utf-16")
    X = X[X.index.astype(str).str.match(MIR)]
    M, g = pick(X, r"^W\d\d$", r"^A\d\d$")
    return [cell("GSE194137__c1", collapse(M), g, [f"age: {c[1]} months" for c in M.columns], "counts", "age covariate")]


def gse110743():
    X = pd.read_csv(path("GSE110743", "GSE110743_nm.miRNA.mmu.txt.gz"), sep="\t", index_col=0)
    out = []
    for k, line in ((1, "APP"), (2, "TAU")):
        M, g = pick(X, rf"^{line}_WT_", rf"^{line}_TG_")
        out.append(cell(f"GSE110743__c{k}", M, g, ["age: " + ("young" if "_Y_" in c else "old") for c in M.columns], "values", "age covariate"))
    return out


def gse52023():
    X = pd.read_csv(path("GSE52023", "GSE52023_miRNA_matrix_data.txt.gz"), sep="\t", index_col=0)
    m = matrix("GSE52023")
    assert X.shape[1] == len(m) == 8
    X.columns = m.GSM; X.index = X.index.str.replace(r"^mmt-", "mmu-", regex=True)  # 'mmt-' in the authors' table
    g = np.where(m.char.str.contains("genotype: littermate"), "control", "case")
    o = np.argsort(g != "control", kind="stable")
    return [cell("GSE52023__c1", collapse(X.iloc[:, o]), list(g[o]), m.char.iloc[o].tolist(), "values", "age covariate")]


def gse55589():
    X = pd.read_csv(path("GSE55589", "GSE55589_ALL_MiRNA_expression.txt.gz"), sep="\t")
    X.index = "mmu-" + X.miRNA_ID.astype(str)
    M, g = pick(X[[c for c in X.columns if c.endswith("_Reads")]], r"WT_Reads", r"APP_Reads")
    return [cell("GSE55589__c1", M.groupby(level=0).max(), g, [""] * len(g), "counts")]  # one mature miRNA from several precursors: same reads


def gse333358():
    X = pd.read_csv(path("GSE333358", "GSE333358_ncRNA_brain.csv.gz"), index_col=0).set_index("gene")
    X = X[X.index.astype(str).str.match(MIR)]
    m = matrix("GSE333358"); m["lib"] = m.desc.str.extract(r"Library name: (\w+)")[0]
    m = m[m.lib.isin(X.columns)].sort_values("char", key=lambda s: ~s.str.contains("genotype: WT"), kind="stable")
    g = np.where(m.char.str.contains("genotype: WT"), "control", "case")
    return [cell("GSE333358__c1", collapse(X[m.lib.tolist()]), list(g), m.char.tolist(), "values")]


def gse89983():
    A = [pd.read_csv(path("GSE89983", f"GSE89983_normalized_Counts_smallRNA_{a}months_allRegions.txt.gz"), sep="\t", index_col=0) for a in (3, 6)]
    X = pd.concat(A, axis=1, join="inner").rename(columns=lambda c: c.replace("_Norm_Count", ""))
    X.index = X.index.str.replace(r"_[^_]+$", "", regex=True)  # 'mature_precursor'
    X = X.groupby(level=0).max()
    meta = pd.read_csv(path("GSE89983", "GSE89983_metaData_SampleSheet_TPR50_smallRNAseq.txt.gz"), sep="\t", dtype=str)
    meta = meta[meta.Sample_ID.isin(X.columns)]
    out = []
    for k, region in ((1, "hippocampus"), (2, "cortex"), (3, "cerebellum"), (4, "stem")):
        s = meta[meta.Region == region].sort_values("Wt.Tg", key=lambda v: v != "Wt", kind="stable")
        g = np.where(s["Wt.Tg"] == "Wt", "control", "case")
        chars = ("age: " + s.Age + " || strain: " + s.Strain).tolist()
        out.append(cell(f"GSE89983__c{k}", X[s.Sample_ID.tolist()], list(g), chars, "values", "age covariate; strain covariate (F1 backgrounds)"))
    return out


def gse122663():
    X = pd.read_csv(path("GSE122663", "GSE122663_miRNA_all_counts.csv.gz"), index_col=0)
    M, g = pick(X, r"^(Female|Male)_(WT_)?\d", r"_PS_\d")
    return [cell("GSE122663__c1", collapse(M), g, ["Sex: " + c.split("_")[0] for c in M.columns], "counts")]


def gse213122():
    X = pd.read_csv(path("GSE213122", "GSE213122_A_normCounts.DISE-031.txt.gz"), sep="\t")
    X = X[X.miRNA.astype(str).str.match(MIR)]
    M, g = pick(X.groupby("miRNA")[[c for c in X.columns if ".rep" in c]].sum(), r"^Ctrl\.WT", r"^TgTau")
    return [cell("GSE213122__c1", M, g, [""] * len(g), "values")]


def gse10694x(rec, f):
    R = pd.read_excel(path(rec, f), header=None)
    names = R.iloc[1, 7:].astype(str).tolist()
    X = R.iloc[3:, 7:].set_axis(names, axis=1)
    X.index = R.iloc[3:, 1].astype(str).str.replace(r"_([RL][+-]\d+|\d+ss).*$", "", regex=True)  # isomiR and sequence-variant labels
    X = X[X.index.str.match(MIR)].apply(pd.to_numeric, errors="coerce").groupby(level=0).sum()
    m = matrix(rec); key = lambda s: re.sub(r"[^A-Za-z0-9]", "", s)
    grp = {key(t.split(" (")[0]): ("control" if "(control)" in t else "case") for t in m.title}
    g = [grp[key(c)] for c in X.columns]
    o = np.argsort(np.array(g) != "control", kind="stable")
    return [cell(f"{rec}__c1", X.iloc[:, o], [g[i] for i in o], [""] * len(g), "values")]


def gse271276():
    m = matrix("GSE271276"); cols = {}
    N = pd.read_csv(HERE + "mirna/mature_names_mirbase.tsv.gz", sep="\t")  # the panel gives miRBase accessions: release-22.1 name for each
    ACC2NAME = dict(zip(N.accession[::-1], N.name[::-1]))
    with tarfile.open(path("GSE271276", "GSE271276_RAW.tar")) as t:
        for mem in t.getmembers():
            rows = [l.split(",") for l in gzip.decompress(t.extractfile(mem).read()).decode().splitlines() if l.startswith("Endogenous")]
            cols[mem.name.split("_")[0]] = pd.Series({ACC2NAME.get(r[2], r[1].split("|")[0]): float(r[3]) for r in rows if r[1].startswith("mmu-")})
    X = pd.DataFrame(cols)
    out = []
    for k, t in ((1, "Cortex"), (2, "Hippocampus")):
        s = m[m.title.str.contains(t)].sort_values("title", key=lambda v: ~v.str.startswith("WT"), kind="stable")
        g = np.where(s.title.str.startswith("WT"), "control", "case")
        out.append(cell(f"GSE271276__c{k}", X[s.GSM.tolist()], list(g), s.char.tolist(), "values"))
    return out


def gpr(rec, prefix, ctl):
    m = matrix(rec); cols = {}
    with tarfile.open(path(rec, f"{rec}_RAW.tar")) as t:
        for mem in t.getmembers():
            txt = gzip.decompress(t.extractfile(mem).read()).decode("latin1").splitlines()
            h = next(i for i, l in enumerate(txt) if l.startswith('"Block"'))
            D = pd.read_csv(io.StringIO("\n".join(txt[h:])), sep="\t")
            D = D[D.Name.astype(str).str.match(prefix + r"-(miR|let)")]
            cols[mem.name.split("_")[0]] = (D["F532 Median"] - D["B532 Median"]).clip(lower=1).groupby(D.Name).median()
    X = pd.DataFrame(cols)
    s = m.sort_values("title", key=lambda v: ~v.str.contains(ctl), kind="stable")
    g = np.where(s.title.str.contains(ctl), "control", "case")
    return [cell(f"{rec}__c1", X[s.GSM.tolist()], list(g), s.char.tolist(), "values")]


def main():
    rows = []
    for name, fn in (("GSE117069", gse117069), ("GSE280738", gse280738), ("GSE107962", gse107962), ("GSE132177", gse132177), ("GSE194137", gse194137),
                     ("GSE110743", gse110743), ("GSE52023", gse52023), ("GSE55589", gse55589), ("GSE333358", gse333358), ("GSE89983", gse89983),
                     ("GSE122663", gse122663), ("GSE213122", gse213122),
                     ("GSE106945", lambda: gse10694x("GSE106945", "GSE106945_T-test-control_vs_treatment-2_months.xlsx")),
                     ("GSE106946", lambda: gse10694x("GSE106946", "GSE106946_T-test-control_vs_treatment-6_months.xlsx")),
                     ("GSE271276", gse271276), ("GSE138382", lambda: gpr("GSE138382", "mmu", "WT")), ("GSE129053", lambda: gpr("GSE129053", "rno", "Sham"))):
        try:
            rows += fn()
        except Exception as e:  # noqa: BLE001  one record must not stop the others
            print(f"{name}: FAILED {e.__class__.__name__}: {e}", flush=True)
            rows.append({"Cell_id": name, "Status": f"ERROR {e.__class__.__name__}: {str(e)[:150]}"})
    R = pd.DataFrame(rows)
    R.to_csv(HERE + "C4f_mirna_cells.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C4f_mirna_cells.tsv ({int(R.Status.str.startswith('ready').sum())} cells ready of {len(R)})")


if __name__ == "__main__":
    sys.exit(main())
