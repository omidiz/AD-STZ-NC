"""F1 - run list of the FASTQ cells (protocol 8.1: reads re-quantified with salmon against Ensembl 112, gene counts as in tximport).
For every cell to quantify: its samples (animals or non-overlapping pools), their group, and their sequencing runs in ENA
(HTTPS FASTQ links, sizes, MD5). A sample sequenced in several runs (lanes) is quantified once from all its runs.
Sample sheets:
  GEO records  -> the C3 sample sheet (GSM, group; C3_samples.tsv), matched to ENA runs by sample / experiment alias (= GSM);
  other records -> the title rules in TITLE below (sample names of the BioProject).
Cells taken: primary-eligible cells (not the miRNA stream) that C3 marked FASTQ, that C4a found to hold no raw counts, or that have
a TITLE rule. Priority: 1 = nicotine cell in a species x tissue that also has a primary AD-model cell (F1 pair possible),
2 = other nicotine cells, 3 = AD-model cells.
Run (any machine with internet), from the repository root:   python analysis/rodent/F1_fastq_runs.py
Output: analysis/rodent/F1_fastq_runs.tsv (one row per cell x sample x run; commit)."""
import os, re, sys, time
import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
ENA = "https://www.ebi.ac.uk/ena/portal/api/"
FIELDS = "run_accession,sample_alias,experiment_alias,sample_title,experiment_title,library_layout,library_strategy,fastq_ftp,fastq_bytes,fastq_md5,read_count"
T1533848 = [(c, g, rf"\b{p}\d+_{t}\b") for c, t, pre in [(1, "HIP", ""), (2, "PFC", ""), (3, "SN", ""), (4, "CPU", ""), (5, "HIP", "W"),
                                                         (6, "PFC", "W"), (7, "SN", "W"), (8, "CPU", "W"), (9, "NAc", "W"), (10, "VTA", "W")]
            for g, p in [("case", "N" + pre), ("control", "S" + pre)]]
TITLE = {  # record: (ENA accession, [(cell, group, regex on 'sample alias | sample title | experiment title')])
    "PRJNA1533848": ("PRJNA1533848", T1533848),  # N/S = nicotine / saline after CPP; NW/SW = withdrawal groups; CPU = dorsal striatum
    "PRJNA1521358": ("PRJNA1521358", [(1, "case", r"\bN\d+_VTA\b"), (1, "control", r"\bS\d+_VTA\b"),
                                      (2, "case", r"\bN\d+_NAc\b"), (2, "control", r"\bS\d+_NAc\b")]),
    "PRJNA910147": ("PRJNA910147", [(1, "case", r"^N\d+\b"), (1, "control", r"^C\d+\b")]),
    "PRJNA1036358": ("PRJNA1036358", [(1, "case", r"^FAD_Saline_\d+\b"), (1, "control", r"^WT_Saline_\d+\b")]),  # ChABC arm not used
    "GSE47474": ("SRP023266", [(k, g, rf"\bF344_{t}_{d}\b") for k, t in [(1, "HIP"), (2, "PFC"), (3, "STR")]
                               for g, d in [("case", "Nicotine"), ("control", "Saline")]]),  # F344 arm; the HIV-1Tg arm is a secondary record
    # replication data for the rat nicotine x ICV-STZ result (2026-11-12): hippocampus of the HIV-1Tg arm, nicotine v saline
    "GSE47474:HIV1Tg": ("SRP023266", [(1, "case", r"\bHIV-1Tg_HIP_Nicotine\b"), (1, "control", r"\bHIV-1Tg_HIP_Saline\b")]),
}
EXTRA = {"GSE47474_HIV1Tg__c1", "PRJCA074229__c1"}  # secondary cells that are quantified all the same (replication set)
# Records of the Genome Sequence Archive (GSA, China): not in ENA. Runs, samples, file sizes and MD5 come from the record's own
# metadata table, kept in extra_sources/ (CRA050070: downloaded from the GSA page by the researcher on 2026-11-12); files are public
# under https://download.cncb.ac.cn/. record: (run table, download folder, [(cell, group, regex on the sample name)])
GSA = {"PRJCA074229": ("extra_sources/CRA050070/CRA050070_runs.tsv", "https://download.cncb.ac.cn/gsa5/CRA050070/",
                       [(1, "case", r"^Nicotine\d+[FM]$"), (1, "control", r"^Model\d+[FM]$")]),  # D-galactose +/- nicotine; saline arm not used
       # the two primary nicotine cells of GSA (workbooks downloaded by the researcher on 2026-11-14; tables by extra_sources/gsa_runs.py)
       "CRA007157": ("extra_sources/CRA007157/CRA007157_runs.tsv", "https://download.cncb.ac.cn/gsa/CRA007157/",
                     [(1, "case", r"^NIC\d+-NAC$"), (1, "control", r"^SAL\d+-NAC$")]),  # nicotine v saline self-administration; harmane arms (HAR, NH) not used
       "PRJCA024389": ("extra_sources/CRA015565/CRA015565_runs.tsv", "https://download.cncb.ac.cn/gsa2/CRA015565/",
                       [(1, "case", r"^N\d+_PVN$"), (1, "control", r"^S\d+_PVN$")])}


def gsa_rows(C):
    """Run-list rows of the GSA records (same columns as the ENA rows)."""
    rows = []
    for rec, (tab, base, rules) in GSA.items():
        T = pd.read_csv(HERE + tab, sep="\t", dtype=str).fillna("")
        g = C[C.Record_ID == rec]
        for k, grp, pat in rules:
            c = g[g.k == k]
            if not len(c):
                continue
            c = c.iloc[0]
            for r in T[T.Sample.str.contains(pat, regex=True)].itertuples():
                rows.append({"Priority": int(c.Priority), "Record": rec, "Cell": str(k), "Cell_id": c.Cell_id, "Species": c.Species,
                             "Tissue": c.Tissue_code, "Class": c.Class, "Group": grp, "Sample": r.Sample, "GSM": "", "Run": r.Run,
                             "Layout": r.Layout, "Strategy": r.Strategy, "Reads": "", "Bytes": int(r.Bytes1) + int(r.Bytes2),
                             "URLs": f"{base}{r.Run}/{r.File1},{base}{r.Run}/{r.File2}", "MD5": f"{r.MD5_1},{r.MD5_2}"})
    return rows


def get(url, params=None, tries=5):
    for i in range(tries):
        try:
            r = requests.get(url, params=params, timeout=120)
            if r.status_code == 200:
                return r.text
        except requests.RequestException:
            pass
        time.sleep(3 * (i + 1))
    raise RuntimeError(f"ENA request failed: {url} {params}")


def ena_runs(acc):
    txt = get(ENA + "filereport", {"accession": acc, "result": "read_run", "fields": FIELDS})
    rows = [l.split("\t") for l in txt.strip().split("\n")]
    E = pd.DataFrame(rows[1:], columns=rows[0]).fillna("") if len(rows) > 1 else pd.DataFrame(columns=FIELDS.split(","))
    E["experiment_alias"] = E.experiment_alias.str.replace(r"_r\d+$", "", regex=True)  # 'GSM9758705_r1' (GSE333191): the GSM
    return E


def ena_study_of_gse(gse):
    txt = get(ENA + "search", {"result": "study", "query": f'geo_accession="{gse}"', "fields": "study_accession"})
    ids = [l.split("\t")[0] for l in txt.strip().split("\n")[1:] if l.strip()]
    return ids[0] if ids else ""


def files_of(r):
    """HTTPS links and MD5s of one run; paired runs keep the _1 and _2 files (an extra unpaired file is dropped)."""
    urls, md5 = r.fastq_ftp.split(";"), r.fastq_md5.split(";")
    keep = [i for i, u in enumerate(urls) if u]
    if r.library_layout == "PAIRED":
        pe = [i for i in keep if re.search(r"_[12]\.f(ast)?q\.gz$", urls[i])]
        keep = pe if len(pe) == 2 else keep
    return ",".join("https://" + urls[i] for i in keep), ",".join(md5[i] if i < len(md5) else "" for i in keep), \
        sum(int(b) for i, b in enumerate(r.fastq_bytes.split(";")) if i in keep and b.isdigit())


def main():
    C = pd.read_excel(ROOT + "inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    C["k"] = C.groupby("Record_ID").cumcount() + 1
    C["Cell_id"] = C.Record_ID.str.replace(":", "_") + "__c" + C.k.astype(str)
    C["Arm"] = np.where(C.Class.str.match(r"Nic|Smoke"), "NIC", "AD")
    C = C[C.Screen3_decision.str.startswith("Include") & (C.Cell_role.str.startswith("Primary") | C.Cell_id.isin(EXTRA))]
    ad_tis = set(zip(C[C.Arm == "AD"].Species, C[C.Arm == "AD"].Tissue_code))
    K = pd.read_csv(HERE + "C3_check.tsv", sep="\t", dtype=str).fillna("")
    K["Cell_id"] = K.Record.str.replace(":", "_") + "__c" + K.Cell
    A = pd.read_csv(HERE + "C4a_cells.tsv", sep="\t", dtype=str).fillna("")
    S3 = pd.read_csv(HERE + "C3_samples.tsv", sep="\t", dtype=str).fillna("")
    S3["Cell_id"] = S3.Record.str.replace(":", "_") + "__c" + S3.Cell
    want = set(K[K.Status == "FASTQ"].Cell_id) | set(A[A.Status == "not raw counts"].Cell_id) | \
        {f"{r.replace(':', '_')}__c{k}" for r, (_, rules) in TITLE.items() for k, _, _ in rules} | \
        {f"{r.replace(':', '_')}__c{k}" for r, (_, _, rules) in GSA.items() for k, _, _ in rules}
    C = C[C.Cell_id.isin(want)].copy()
    C["Priority"] = np.where(C.Arm == "NIC", np.where([(s, t) in ad_tis for s, t in zip(C.Species, C.Tissue_code)], 1, 2), 3)
    rows, warn = [], []
    rows += gsa_rows(C)
    if "--gsa-only" in sys.argv:  # add or refresh the GSA rows without asking ENA again for the other records
        F = pd.read_csv(HERE + "F1_fastq_runs.tsv", sep="\t", dtype=str).fillna("")
        G = pd.DataFrame(rows).astype(str)
        F = pd.concat([F[~F.Record.isin(GSA)], G[F.columns]], ignore_index=True)
        F["_p"] = F.Priority.astype(int)
        F.sort_values(["_p", "Record", "Cell", "Group", "Sample", "Run"], kind="stable").drop(columns="_p").to_csv(HERE + "F1_fastq_runs.tsv", sep="\t", index=False)
        print(G.groupby(["Cell_id", "Priority", "Group"]).Sample.nunique().to_string())
        print(f"Written: {HERE}F1_fastq_runs.tsv ({len(F)} rows; GSA rows refreshed)")
        return
    for rec, g in C.groupby("Record_ID", sort=False):
        if rec in GSA:
            continue
        acc = rec.split(":")[0]
        if rec in TITLE:
            E = ena_runs(TITLE[rec][0])
            E["label"] = E.sample_alias + " | " + E.sample_title + " | " + E.experiment_title
            sheet = []
            for k, grp, pat in TITLE[rec][1]:
                m = E[E.label.str.contains(pat, regex=True)]
                for r in m.itertuples():
                    sheet.append({"Cell": str(k), "Group": grp, "Sample": r.sample_alias or r.run_accession, "GSM": "", "run": r.run_accession})
            sheet = pd.DataFrame(sheet)
        else:
            s = S3[(S3.Record == rec) & S3.Cell_id.isin(g.Cell_id) & S3.Group.isin(["control", "case"])]
            if not len(s):
                warn.append(f"{rec}: no C3 sample sheet"); continue
            study = ena_study_of_gse(acc) if acc.startswith("GSE") else acc
            E = ena_runs(study) if study else pd.DataFrame(columns=FIELDS.split(","))
            miss = sorted(set(s.GSM) - set(E.sample_alias) - set(E.experiment_alias) - {""})
            for gsm in miss:  # GSMs held in another study (SuperSeries, controls in another series)
                txt = get(ENA + "search", {"result": "read_run", "query": f'sample_alias="{gsm}" OR experiment_alias="{gsm}"', "fields": FIELDS})
                ln = [l.split("\t") for l in txt.strip().split("\n")]
                if len(ln) > 1:
                    E = pd.concat([E, pd.DataFrame(ln[1:], columns=ln[0])], ignore_index=True).fillna("")
            sheet = []
            for r in s.itertuples():
                if not r.GSM:
                    warn.append(f"{r.Cell_id}: sample without GSM in the C3 sheet ({r.Title[:40]})"); continue
                m = E[(E.sample_alias == r.GSM) | (E.experiment_alias == r.GSM)]
                if not len(m):
                    warn.append(f"{r.Cell_id} {r.GSM}: no ENA run")
                for x in m.itertuples():
                    sheet.append({"Cell": r.Cell, "Group": r.Group, "Sample": r.GSM, "GSM": r.GSM, "run": x.run_accession})
            sheet = pd.DataFrame(sheet)
        if not len(sheet):
            warn.append(f"{rec}: no runs matched"); continue
        E = E.drop_duplicates("run_accession").set_index("run_accession")
        for r in sheet.drop_duplicates(["Cell", "Group", "Sample", "run"]).itertuples():
            c = g[g.k.astype(str) == r.Cell]
            if not len(c):
                continue
            c = c.iloc[0]; e = E.loc[r.run]
            urls, md5, nb = files_of(e)
            rows.append({"Priority": int(c.Priority), "Record": rec, "Cell": r.Cell, "Cell_id": c.Cell_id, "Species": c.Species,
                         "Tissue": c.Tissue_code, "Class": c.Class, "Group": r.Group, "Sample": r.Sample, "GSM": r.GSM, "Run": r.run,
                         "Layout": e.library_layout, "Strategy": e.library_strategy, "Reads": e.read_count, "Bytes": nb, "URLs": urls, "MD5": md5})
        print(f"{rec:16s} {len(sheet):4d} cell-sample-run rows", flush=True)
    R = pd.DataFrame(rows)
    R = R.assign(_c=R.Cell.astype(int)).sort_values(["Priority", "Record", "_c", "Group", "Sample"]).drop(columns="_c")
    R.to_csv(HERE + "F1_fastq_runs.tsv", sep="\t", index=False)
    n = R.drop_duplicates(["Cell_id", "Sample"]).groupby(["Cell_id", "Group"]).size().unstack(fill_value=0)
    inv = C.set_index("Cell_id")[["n_control", "n_case"]]
    for cid, x in n.iterrows():
        exp = inv.loc[cid]
        if str(x.get("control", 0)) != exp.n_control or str(x.get("case", 0)) != exp.n_case:
            warn.append(f"{cid}: found {x.get('control', 0)}v{x.get('case', 0)}, inventory {exp.n_control}v{exp.n_case}")
    u = R.drop_duplicates("Run")
    print(f"\nWritten: {HERE}F1_fastq_runs.tsv  cells {R.Cell_id.nunique()}  samples {R.drop_duplicates(['Record', 'Sample']).shape[0]}  "
          f"runs {len(u)}  {u.Bytes.sum() / 1e9:.0f} GB")
    print(R.drop_duplicates("Run").groupby("Priority").agg(cells=("Cell_id", "nunique"), runs=("Run", "size"), GB=("Bytes", lambda b: round(b.sum() / 1e9))))
    for w in warn:
        print("  WARN", w)


if __name__ == "__main__":
    sys.exit(main())
