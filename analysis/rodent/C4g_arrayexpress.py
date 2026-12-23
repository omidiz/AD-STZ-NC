"""C4g - the primary AD-model array cells of ArrayExpress (added 2026-11-15), in the C4a layout:
~/ndad_data/cells/<cell>/values.tsv.gz (log2 values, one row per gene) + samples.tsv. They are not in GEO, so C2b / C3 / C4b never saw
them. Sample sheets (SDRF) and the two small processed tables are kept in analysis/rodent/extra_sources/arrayexpress/ (downloaded from
the BioStudies / ArrayExpress FTP on 2026-11-15; MANIFEST.tsv there).

  --sheet   builds extra_sources/arrayexpress/AE_samples.tsv from the SDRFs (rules below; groups as in the inventory, Screen3_Cells)
            and checks every cell against the inventory n. Run once by hand; the sheet is committed.
  (default) builds the two cells that need no array normalisation, from the copies in the repository:
    E-MTAB-5078 (hTau Dk/Dk v non-transgenic, hippocampus, Illumina): only submitter-processed values exist in a form that can be read
                without the Illumina manifest (the raw files are IDAT): Processed.txt, gene-level, log2, quantile-normalised. Its
                columns WT1-3 / hTau1-3 follow the SDRF samples Non-transgenic1-3 / hTau-Dk/Dk1-3: checked on the data, the sex
                read from Xist and the Y-linked genes matches the SDRF sex of every sample under this order (2026-11-15).
    E-MTAB-2067 (APPSw,Ind v WT, hippocampus, naive arms): two-colour direct design, one APP and one WT mouse on each of 4 arrays;
                only the loess-normalised M and A values are deposited (MAGE-TAB data matrix, .xls; the columns used are kept as
                E-MTAB-2067_naive_MA.tsv.gz). The two channels are rebuilt as log2 intensities (A + M/2, A - M/2) and the array is
                used as block (batch covariate in C5): with complete data this is the paired test of the M values.
                Orientation of M: the SDRF labels APP with Cy3 and WT with Cy5, which with the usual M = log2(Cy5/Cy3) would make
                M = WT over APP; the App probe (the APPSw,Ind transgene is human APP695) has M > 0 on all four arrays, i.e. App is
                higher in the M numerator. M is therefore taken as APP over WT, as the column names 'J944 vs J938' also suggest.
                The App probe decides this in the code (sign of its mean M), not the expected AD genes. This is a decision made after
                seeing the data (2026-11-15). Only genes measured on all four arrays are analysed (about 4,000 after one row per gene;
                array N1 has the fewest spots).
  The three records with raw array files (E-MTAB-1937 Agilent, E-MTAB-2121 Affymetrix, E-MTAB-6772 Illumina) are built by
  C4g_arrayexpress.R, which adds its rows to the same table.

Run (Kaggle / server), from the repository root:   python analysis/rodent/C4g_arrayexpress.py   (then Rscript .../C4g_arrayexpress.R)
Output: analysis/rodent/C4g_cells.tsv (commit it); read by C5 like C4b_cells.tsv (Status 'ready-values'; Note = covariate note)."""
import os, re, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
AE = HERE + "extra_sources/arrayexpress/"
OUT = os.path.expanduser("~/ndad_data/cells")
TABLE = HERE + "C4g_cells.tsv"

# cell -> (record, kind, platform, note); the note names the covariates for C5 (age, batch), as the C3 notes do for GEO cells
CELLS = {
    "E-MTAB-1937__c1": ("E-MTAB-1937", "agilent", "A-MEXP-2171 (Agilent single-colour)",
                        "hippocampus; control diet; one mouse per genotype at 1, 4, 6 and 9 mo (age covariate, as block)"),
    "E-MTAB-1937__c2": ("E-MTAB-1937", "agilent", "A-MEXP-2171 (Agilent single-colour)",
                        "cortex; control diet; one mouse per genotype at 1, 4, 6 and 9 mo (age covariate, as block)"),
    "E-MTAB-2121__c1": ("E-MTAB-2121", "affy", "A-GEOD-11533 = GPL11533 (Affymetrix Mouse Gene 1.1 ST)",
                        "cerebral cortex; APP/PS1 v WT littermates at 3, 6 and 12 mo (age covariate)"),
    "E-MTAB-6772__c1": ("E-MTAB-6772", "illumina", "A-MEXP-932 (Illumina; GenomeStudio probe tables)",
                        "hippocampus; vehicle arms (pantethine arms not used); male, 7 mo"),
    "E-MTAB-5078__c1": ("E-MTAB-5078", "processed", "A-MEXP-933 (Illumina; submitter-processed table)",
                        "hippocampus; 6 mo; 2F + 1M per group (sex from the SDRF, matching the data)"),
    "E-MTAB-2067__c1": ("E-MTAB-2067", "twocolour", "A-GEOD-10984 (two-colour; loess-normalised M and A)",
                        "hippocampus; naive arms (trained arms not used); male, 6 mo; two-colour direct design: array as block (batch covariate)"),
}


def sdrf(acc):
    S = pd.read_csv(AE + f"{acc}.sdrf.txt", sep="\t", dtype=str, encoding="latin-1").fillna("")
    S.columns = [re.sub(r"\s+", "", c) for c in S.columns]  # 'Factor Value [diet]' and 'FactorValue[diet]' alike
    return S.apply(lambda c: c.str.strip())


def sheet():
    rows = []
    def add(cell, grp, sample, file, char):
        rec, kind, _, note = CELLS[cell]
        rows.append({"Record": rec, "Cell_id": cell, "Kind": kind, "Group": grp, "Sample": sample, "File": file, "Char": char, "Note": note})
    S = sdrf("E-MTAB-1937")
    S = S[S["Characteristics[diet]"] == "control diet"]
    for cell, part in (("E-MTAB-1937__c1", "hippocampus"), ("E-MTAB-1937__c2", "cortex")):
        for _, r in S[S["Characteristics[organismpart]"] == part].iterrows():
            grp = {"wild type": "control", "5xFAD transgenic mutant": "case"}[r["Characteristics[genotype]"]]
            add(cell, grp, r["SourceName"], r["ArrayDataFile"], f"age: {r['Characteristics[age]']} month || diet: control diet || strain: {r['Characteristics[strain]']}")
    S = sdrf("E-MTAB-2121")
    for _, r in S.iterrows():
        grp = {"wild type": "control", "app-ps1": "case"}[r["Characteristics[genotype]"]]
        add("E-MTAB-2121__c1", grp, r["SourceName"], r["ArrayDataFile"], f"age: {r['Characteristics[age]']} month || individual: {r['Characteristics[individual]']}")
    S = sdrf("E-MTAB-6772")
    S = S[S["FactorValue[compound]"] == "none"]
    for _, r in S.iterrows():
        grp = {"vehicule-treated wild type mouse": "control", "vehicule-treated transgenic mouse": "case"}[r["Description"]]
        add("E-MTAB-6772__c1", grp, r["SourceName"], r["ArrayDataFile"], f"sex: {r['Characteristics[sex]']} || treatment: vehicle")
    S = sdrf("E-MTAB-5078")
    col = {"Non-transgenic": "WT", "hTau-Dk/Dk": "hTau"}  # Processed.txt column = WT1-3 / hTau1-3 in SDRF order
    for _, r in S.iterrows():
        m = re.match(r"^(Non-transgenic|hTau-Dk/Dk)(\d)$", r["SourceName"])
        grp = "control" if m.group(1) == "Non-transgenic" else "case"
        add("E-MTAB-5078__c1", grp, col[m.group(1)] + m.group(2), "E-MTAB-5078_Processed.txt.gz",
            f"sex: {r['Characteristics[sex]']} || source name: {r['SourceName']}")
    S = sdrf("E-MTAB-2067")
    S = S[S["Characteristics[behavior]"] == "naive"]
    for i, (_, r) in enumerate(S.iterrows()):  # samples 1+2 -> array N1, 3+4 -> N2, ...; APP Cy3, WT Cy5 on every array
        arr = f"N{i // 2 + 1}"
        grp = "case" if r["Characteristics[genotype]"] == "APPSw,Ind" else "control"
        add("E-MTAB-2067__c1", grp, f"{arr}_{'APP' if grp == 'case' else 'WT'}", "E-MTAB-2067_naive_MA.tsv.gz",
            f"batch: array {arr} || sex: male || label: {r['Label']} || source name: {r['SourceName']}")
    A = pd.DataFrame(rows)
    # inventory n
    C = pd.read_excel(HERE + "../../inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    C["k"] = C.groupby("Record_ID").cumcount() + 1
    C["Cell_id"] = C.Record_ID.str.replace(":", "_") + "__c" + C.k.astype(str)
    exp = {r.Cell_id: f"{int(float(r.n_control))}v{int(float(r.n_case))}" for r in C[C.Cell_id.isin(CELLS)].itertuples()}
    A["Expected"] = A.Cell_id.map(exp)
    bad = []
    for cid, g in A.groupby("Cell_id"):
        n = f"{(g.Group == 'control').sum()}v{(g.Group == 'case').sum()}"
        print(f"{cid:18s} {n:6s} inventory {exp.get(cid)}")
        if n != exp.get(cid):
            bad.append(cid)
    if bad:
        sys.exit(f"n differs from the inventory: {bad}")
    A.to_csv(AE + "AE_samples.tsv", sep="\t", index=False)
    print("Written:", AE + "AE_samples.tsv", len(A), "rows")


def write_cell(cid, E, s, source):
    rec, kind, platform, note = CELLS[cid]
    d = os.path.join(OUT, cid); os.makedirs(d, exist_ok=True)
    E = E[s.Sample.tolist()]
    E.index.name = "gene"
    E.to_csv(os.path.join(d, "values.tsv.gz"), sep="\t", compression="gzip")
    pd.DataFrame({"Sample": s.Sample, "Group": s.Group, "GSM": "", "GEO_char": s.Char}).to_csv(os.path.join(d, "samples.tsv"), sep="\t", index=False)
    n = f"{(s.Group == 'control').sum()}v{(s.Group == 'case').sum()}"
    exp = s.Expected.iloc[0]
    return {"Cell_id": cid, "Genes": E.shape[0], "Example_IDs": ";".join(E.index[:3].astype(str)), "N_data": n, "Expected": exp,
            "Source": source, "Platform": platform, "Range": f"{E.min().min():.1f}-{E.max().max():.1f}",
            "Status": "ready-values" if n == exp else f"n differs ({n})", "Note": note}


def collapse(E, key):
    """Rows -> genes: rows without a gene name out; for a gene with several rows the row with the highest mean (MaxMean, as C4b)."""
    E = E.assign(_g=key.values, _m=E.mean(axis=1)).dropna(subset=["_g"])
    E = E[E._g.astype(str).str.strip().ne("")]
    E = E.sort_values("_m", ascending=False).drop_duplicates("_g").set_index("_g").drop(columns="_m")
    return E


def e_mtab_5078(A):
    s = A[A.Cell_id == "E-MTAB-5078__c1"]
    X = pd.read_csv(AE + "E-MTAB-5078_Processed.txt.gz", sep="\t", index_col=0)
    X = X[~X.index.duplicated()]
    return [write_cell("E-MTAB-5078__c1", X, s, "Processed.txt (submitter-processed, log2, quantile)")]


def e_mtab_2067(A):
    s = A[A.Cell_id == "E-MTAB-2067__c1"]
    X = pd.read_csv(AE + "E-MTAB-2067_naive_MA.tsv.gz", sep="\t", dtype={"ids": str})
    arrays = sorted({re.match(r"^M_(N\d)\b", c).group(1) for c in X.columns if c.startswith("M_N")})
    Mc = {a: next(c for c in X.columns if c.startswith(f"M_{a} ")) for a in arrays}
    Ac = {a: next(c for c in X.columns if c.startswith(f"A_{a} ")) for a in arrays}
    app = X.loc[X.gene_symbol == "App", list(Mc.values())].stack()
    if not len(app) or app.mean() == 0:
        raise RuntimeError("no App probe values: the orientation of M cannot be checked")
    sgn = 1.0 if app.mean() > 0 else -1.0  # +1: M = log2(APP / WT)
    E = pd.DataFrame({f"{a}_APP": X[Ac[a]] + sgn * X[Mc[a]] / 2 for a in arrays} | {f"{a}_WT": X[Ac[a]] - sgn * X[Mc[a]] / 2 for a in arrays})
    ok = E.notna().all(axis=1)
    key = X.gene_symbol.where(X.gene_symbol.notna() & X.gene_symbol.astype(str).str.strip().ne(""), X.Name)
    E = collapse(E[ok], key[ok])
    src = (f"channels from loess M and A; M taken as APP over WT from the App probe (mean M {app.mean():+.2f} over {len(app)} values); "
           f"genes on all {len(arrays)} arrays")
    return [write_cell("E-MTAB-2067__c1", E, s, src)]


def main():
    if "--sheet" in sys.argv:
        return sheet()
    A = pd.read_csv(AE + "AE_samples.tsv", sep="\t", dtype=str).fillna("")
    rows = []
    for f in (e_mtab_5078, e_mtab_2067):
        try:
            rows += f(A)
        except Exception as e:
            cid = {"e_mtab_5078": "E-MTAB-5078__c1", "e_mtab_2067": "E-MTAB-2067__c1"}[f.__name__]
            rows.append({"Cell_id": cid, "Status": f"ERROR {e.__class__.__name__}: {str(e)[:150]}", "Note": CELLS[cid][3]})
    R = pd.DataFrame(rows).astype(str)
    if os.path.exists(TABLE):  # keep the rows of the R part (C4g_arrayexpress.R)
        O = pd.read_csv(TABLE, sep="\t", dtype=str)
        R = pd.concat([O[~O.Cell_id.isin(R.Cell_id)], R])
    R.to_csv(TABLE, sep="\t", index=False)
    print(R[["Cell_id", "Genes", "N_data", "Expected", "Status"]].to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
