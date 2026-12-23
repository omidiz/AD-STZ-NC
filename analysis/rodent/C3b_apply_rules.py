"""C3b - final sample sheet: applies the hand-written rules (c3_rules.py) to the records C3a marked 'review',
keeps the C3a groups of 'auto-ok' records, and links every sample to its data column.

Run on the server, in the ndad environment, from the repository root:
    python analysis/rodent/C3b_apply_rules.py              # full run (needs the downloaded files for the header rows)
    python analysis/rodent/C3b_apply_rules.py --meta-only  # groups and counts only (no data files needed)
Outputs (commit both):
    analysis/rodent/C3_samples.tsv  one row per sample x cell in the analysis (control / case), with its data column
    analysis/rodent/C3_check.tsv    one row per cell: expected n (inventory) v n found (metadata) v n found (data columns)

Rule fields (c3_rules.py): C / K = regex for control / case samples, W = regex every sample must match first,
CG = other GEO series that holds the controls, lanes = regex removed from titles so that lanes of one animal count once,
exclude = list of GSMs left out, expect = 'NvN' accepted after such exclusions,
expect_cols = 'NvN' when the data file holds fewer samples than GEO (accepted, noted),
fastq = True when GEO has no per-sample raw counts (counts will come from FASTQ), extra = True when the cell is built by C4c from
a processed table (no reads in ENA), transposed = True for sample x gene tables,
special = True for records that need their own handling (two-colour arrays, ENCODE controls in other series, missing column key),
colkey = regex whose group 1, cut from the sample title, is the data-column name,
meta = False when the GEO samples are not the analysis units (groups come from the data columns only),
assign = 'transgene' when data columns cannot be linked to samples (genotype read from transgene expression in C4), F = regex for the data file, CC / KC = regex for control / case
data columns (used when the GEO sample cannot be matched to a column by GSM, title or description).
Regexes are case-insensitive and are searched in 'title || source || characteristics'."""
import argparse, os, re, sys, warnings
import pandas as pd

warnings.filterwarnings("ignore", "This pattern")

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
ROOT = HERE + "../../"
sys.path.insert(0, HERE)
from c3_rules import RULES  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--meta-only", action="store_true"); a = ap.parse_args()
    if not a.meta_only:
        from C3a_sample_sheet import headers, match_column
    S = pd.read_csv(ROOT + "search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
    S["F"] = S.title + " || " + S.source + " || " + S.char
    SM = S.drop_duplicates("GSM").set_index("GSM")  # a GSM can be listed under a SuperSeries and its SubSeries
    C = pd.read_excel(ROOT + "inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    RS = pd.read_csv(HERE + "C3a_records.tsv", sep="\t", dtype=str).fillna("")
    A = pd.read_csv(HERE + "C3a_samples.tsv", sep="\t", dtype=str).fillna("")
    # records without any usable GEO file never went through C3a: they enter here when a rule fixes their groups (fastq / extra)
    more = [rec for rec, rs in RULES.items() if rec not in set(RS.Record) and any(x.get("fastq") or x.get("extra") for x in rs)]
    RS = pd.concat([RS, pd.DataFrame({"Record": more, "Status": "review"})], ignore_index=True).fillna("")
    rows, chk = [], []
    for r in RS.itertuples():
        acc = r.Record.split(":")[0]
        cells = C[C.Record_ID == r.Record].reset_index(drop=True)
        H = {} if a.meta_only else headers(acc)
        for r_ in RULES.get(r.Record, []):  # controls held in another GEO series (CG): read that series' files too
            if r_.get("CG") and not a.meta_only:
                H.update(headers(r_["CG"]))
        rules = {x["cell"]: x for x in RULES.get(r.Record, [])}
        for i, c in cells.iterrows():
            k = i + 1; rule = rules.get(k)
            if rule and rule.get("transposed") and not a.meta_only:  # samples are rows: column names = first field of every line
                import gzip
                for f in list(H):
                    if re.search(r"\.(txt|tsv|csv)(\.gz)?$", f):
                        op = gzip.open if f.endswith(".gz") else open
                        src = next((g for g in [acc] + [x.get("CG") for x in RULES.get(r.Record, []) if x.get("CG")]
                                    if os.path.exists(os.path.join(os.path.expanduser("~/ndad_data/raw"), g, f))), acc)
                        with op(os.path.join(os.path.expanduser("~/ndad_data/raw"), src, f), "rt", errors="replace") as h:
                            H[f] = [ln.split("\t" if "\t" in ln else ",")[0].strip().strip('"') for ln in h][1:]
            if rule and rule.get("special"):  # needs its own handling (see note); not counted here
                chk.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Expected": f"{c.n_control}v{c.n_case}",
                            "Meta": "", "Columns": "", "Status": "SPECIAL", "Note": rule.get("note", "")})
                continue
            if rule and rule.get("drop"):
                chk.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Expected": f"{c.n_control}v{c.n_case}",
                            "Meta": "", "Columns": "", "Status": "DROPPED", "Note": rule.get("note", "")})
                continue
            if rule:
                src = "rule"
                pool = S[S.GSE.isin([acc] + ([rule["CG"]] if rule.get("CG") else []))]
                if rule.get("exclude"):  # single samples left out (e.g. contradictory GEO metadata)
                    pool = pool[~pool.GSM.isin(rule["exclude"])]
                if rule.get("W"):
                    pool = pool[pool.F.str.contains(rule["W"], case=False, regex=True)]
                g = pd.concat([pool[pool.F.str.contains(rule["C"], case=False, regex=True)].assign(Group="control"),
                               pool[pool.F.str.contains(rule["K"], case=False, regex=True)].assign(Group="case")])
                dup = g.GSM.duplicated(keep=False)
                g = g[~dup]  # a sample matching both regexes is left out (reported below)
                sel = g[["GSM", "title", "Group"]].rename(columns={"title": "Title"})
            elif r.Status == "auto-ok":
                src = "auto"; dup = pd.Series([], dtype=bool)
                sel = A[(A.Record == r.Record) & (A.Cell == str(k)) & A.Group.isin(["control", "case"])][["GSM", "Title", "Group"]]
            else:
                chk.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Expected": f"{c.n_control}v{c.n_case}",
                            "Meta": "", "Columns": "", "Status": "NO RULE", "Note": ""})
                continue
            if rule and rule.get("lanes"):  # several sequencing lanes of one animal count as one unit
                u = sel.assign(U=sel.Title.str.replace(rule["lanes"], "", regex=True))
                meta = f"{u[u.Group == 'control'].U.nunique()}v{u[u.Group == 'case'].U.nunique()}"
            else:
                meta = f"{(sel.Group == 'control').sum()}v{(sel.Group == 'case').sum()}"
            cols, g2c = {}, {}  # data column -> group; GSM -> data column
            if not a.meta_only:
                Hf = {f: v for f, v in H.items() if not rule or not rule.get("F") or re.search(rule["F"], f, re.I)}
                if rule and (rule.get("CC") or rule.get("KC")):
                    for f, v in Hf.items():
                        for col in v:
                            grp = "control" if rule.get("CC") and re.search(rule["CC"], col, re.I) else \
                                  "case" if rule.get("KC") and re.search(rule["KC"], col, re.I) else None
                            if grp:
                                cols[f"{f}::{col}"] = grp
                elif rule and rule.get("colkey"):  # data column = a key cut out of the sample title
                    for s_ in sel.itertuples():
                        m_ = re.search(rule["colkey"], s_.Title)
                        key = m_.group(1) if m_ else ""
                        hit = [f"{f}::{col}" for f, v in Hf.items() for col in v if key and  # key = whole column, or a whole token in it
                               (re.sub(r"[^a-z0-9]", "", col.lower()) == re.sub(r"[^a-z0-9]", "", key.lower()) or
                                re.search(rf"(^|[^0-9A-Za-z]){re.escape(key)}([^0-9A-Za-z]|$)", col, re.I))]
                        if len(hit) == 1:
                            cols[hit[0]] = s_.Group; g2c[s_.GSM] = hit[0]
                else:
                    for s in sel.itertuples():
                        if s.GSM in SM.index:
                            row = SM.loc[s.GSM].copy(); row["GSM"] = s.GSM
                            m = match_column(row, Hf)[0]
                            if m:
                                cols[m] = s.Group; g2c[s.GSM] = m
            ncol = f"{sum(v == 'control' for v in cols.values())}v{sum(v == 'case' for v in cols.values())}"
            exp = f"{c.n_control}v{c.n_case}"
            if rule and rule.get("meta") is False:  # groups only in the data columns (e.g. GEO samples are pools)
                meta = "(columns)"
            ok_meta = meta == exp or meta == "(columns)" or (rule and meta == rule.get("expect"))  # expect: accepted n after exclusions
            ok_col = a.meta_only or ncol == exp or (rule and ncol in (rule.get("expect_cols"), rule.get("expect")))  # expect_cols: the data file holds fewer samples
            later = rule and (rule.get("fastq") or rule.get("assign") or rule.get("extra"))  # groups fixed now; data come later (FASTQ / C4 / C4c)
            note = rule.get("note", "") if rule else ""
            if rule and dup.any():
                note += f" {int(dup.sum())} samples matched both regexes (left out)."
            chk.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Expected": exp, "Meta": meta,
                        "Columns": "" if a.meta_only else ncol,
                        "Status": ("FASTQ" if rule.get("fastq") else "C4c" if rule.get("extra") else "C4-ASSIGN") if later and ok_meta
                        else "OK" if ok_meta and ok_col else "MISMATCH",
                        "Note": note.strip()})
            for s in sel.itertuples():
                dc = g2c.get(s.GSM, "")
                rows.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Group": s.Group,
                             "GSM": s.GSM, "Title": s.Title, "Data_column": dc, "Source": src})
            if rule and (rule.get("CC") or rule.get("KC")):
                for k_, v_ in cols.items():
                    rows.append({"Record": r.Record, "Cell": k, "Role": c.Cell_role, "Tissue": c.Tissue_code, "Group": v_,
                                 "GSM": "", "Title": "", "Data_column": k_, "Source": "rule-columns"})
    K = pd.DataFrame(chk); K.to_csv(HERE + "C3_check.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(HERE + "C3_samples.tsv", sep="\t", index=False)
    print(f"Written: {HERE}C3_samples.tsv and C3_check.tsv\n")
    print(K.Status.value_counts().to_string())
    bad = K[~K.Status.isin(["OK", "DROPPED", "SPECIAL", "FASTQ", "C4-ASSIGN", "C4c"])]
    if len(bad):
        print("\nTo fix:\n" + bad[["Record", "Cell", "Expected", "Meta", "Columns", "Status"]].head(60).to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
