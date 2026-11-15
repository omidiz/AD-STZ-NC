"""F4 - label check of the AD-model FASTQ cells (added 2026-11-15, before the remaining cells were quantified), run in the main
pipeline after the FASTQ cells are copied to ~/ndad_data/cells and before C5. Nothing is removed except as stated below.

1. For every AD-model FASTQ cell: case minus control difference of mean log2 CPM of
   - the transgene read-out of its class: tau -> Mapt (the human MAPT transgene is read in part as mouse Mapt); amyloid and combined ->
     the largest of App (human APP read as mouse App), Thy1 (Thy1 promoter vectors: 5xFAD, APP23, TASTPM, 3xTg, THY-Tau22) and
     Prnp (MoPrP vectors: APPswe/PS1dE9, PS19); knock-ins without overexpression show little here;
   - glial activation (mean of Gfap, C4b, Cd68, Trem2, Clec7a, Cst7);
   - sex (Xist, Ddx3y), for the record.
   Flags (kept, as all flags of C6): TRANSGENE_DOWN when the transgene read-out is below -0.5; GLIA_DOWN when glial activation is below
   -0.3. A label swap shows as both.
2. GSE186140 (rTg4510, total brain): GEO's sample titles (Tg4510_ / nTg_) and its 'genotype' field disagree for 17 of 35 samples;
   the rules (c3_rules.py) take the genotype field. Rule fixed on 2026-11-15, before any sample of this record was quantified:
   the Mapt difference is computed under both labellings; the labelling with the larger difference is used if that difference is at
   least 0.5 and the other one at most 0.25; otherwise the cell is not used (Status 'excluded: genotype labels conflict').
   The groups used are written to the cell's samples.tsv in ~/ndad_data/cells (the repository copy keeps the F1 groups).
Run (main pipeline, after F3 and the copy of the FASTQ cells):   python analysis/rodent/F4_label_check.py
Output: analysis/rodent/F4_label_check.tsv (commit it); C4d_fastq_cells.tsv updated (Flag, and Status for item 2)."""
import os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
CELLS = os.path.expanduser("~/ndad_data/cells")
GLIA = ["Gfap", "C4b", "Cd68", "Trem2", "Clec7a", "Cst7"]
GENES = ["App", "Thy1", "Prnp", "Mapt", "Psen1"] + GLIA + ["Xist", "Ddx3y"]


def main():
    M = pd.read_csv(HERE + "ref/gene_map_mouse.tsv.gz", sep="\t", dtype=str).fillna("")
    M = M[M.key_type.str.contains("ensembl", case=False) & M.symbol.isin(GENES)].drop_duplicates("key")
    sym = dict(zip(M.key.str.upper(), M.symbol))
    D = pd.read_csv(HERE + "C4d_fastq_cells.tsv", sep="\t", dtype=str).fillna("")
    G = pd.read_csv(HERE + "../../search/screen2/geo_samples.tsv.gz", sep="\t", dtype=str, usecols=["GSM", "title"]).fillna("").drop_duplicates("GSM")
    title = dict(zip(G.GSM, G.title))
    C = pd.read_excel(HERE + "../../inventory/ND-AD_Inventory_v1.xlsx", "Screen3_Cells", dtype=str).fillna("")
    C["k"] = C.groupby("Record_ID").cumcount() + 1
    C["Cell_id"] = C.Record_ID.str.replace(":", "_") + "__c" + C.k.astype(str)
    cls_of, sp_of = dict(zip(C.Cell_id, C.Class)), dict(zip(C.Cell_id, C.Species))
    rows = []
    for i, r in D.iterrows():
        cls = cls_of.get(r.Cell_id, "")
        if r.Status != "ready" or sp_of.get(r.Cell_id, "") != "Mus musculus" or cls in ("", "Smoke") or cls.startswith("Nic"):
            continue
        d = os.path.join(CELLS, r.Cell_id)
        if not os.path.exists(os.path.join(d, "counts.tsv.gz")):
            continue
        X = pd.read_csv(os.path.join(d, "counts.tsv.gz"), sep="\t", index_col=0)
        S = pd.read_csv(os.path.join(d, "samples.tsv"), sep="\t", dtype=str).fillna("")
        X = X[S.Sample]
        cpm = np.log2(X / X.sum() * 1e6 + 1)
        ids = pd.Series(cpm.index.astype(str).str.upper().str.replace(r"\.\d+$", "", regex=True), index=cpm.index)
        V = cpm[ids.isin(sym)].groupby(ids[ids.isin(sym)].map(sym)).sum().reindex(GENES)  # symbol x sample (NaN if absent)

        def diff(groups):
            g = np.asarray(groups)
            return V.loc[:, g == "case"].mean(axis=1) - V.loc[:, g == "control"].mean(axis=1)

        dd = diff(S.Group)
        tg = dd["Mapt"] if cls == "Tau" else np.nanmax([dd["App"], dd["Thy1"], dd["Prnp"]] + ([dd["Mapt"]] if cls == "Combined" else []))
        glia = float(np.nanmean(dd[GLIA]))
        flags = (["TRANSGENE_DOWN"] if tg < -0.5 else []) + (["GLIA_DOWN"] if glia < -0.3 else [])
        row = {"Cell_id": r.Cell_id, "Class": cls, "n": f"{(S.Group == 'control').sum()}v{(S.Group == 'case').sum()}",
               "Transgene_diff": round(float(tg), 2), "Glia_diff": round(glia, 2), **{g: round(float(dd[g]), 2) for g in GENES},
               "Flags": ";".join(flags), "Note": ""}
        if r.Cell_id == "GSE186140__c1":
            t = S.Sample.map(lambda s: "case" if title.get(s, "").startswith("Tg4510") else "control" if title.get(s, "").startswith("nTg") else "")
            a, b = float(diff(S.Group)["Mapt"]), float(diff(t)["Mapt"]) if (t != "").all() else float("nan")
            if a >= 0.5 and not b > 0.25:
                row["Note"] = f"genotype field kept (Mapt difference {a:+.2f}; titles {b:+.2f})"
            elif b >= 0.5 and not a > 0.25:
                S["Group"] = t.values
                S.to_csv(os.path.join(d, "samples.tsv"), sep="\t", index=False)
                row["Note"] = f"titles used (Mapt difference {b:+.2f}; genotype field {a:+.2f}): samples.tsv rewritten"
                row["n"] = f"{(S.Group == 'control').sum()}v{(S.Group == 'case').sum()}"
            else:
                D.loc[i, "Status"] = "excluded: genotype labels conflict (F4)"
                row["Note"] = f"unresolved (Mapt difference: genotype field {a:+.2f}, titles {b:+.2f}): cell not used"
        if flags:
            D.loc[i, "Flag"] = ";".join([x for x in [D.loc[i, "Flag"]] + flags if x])
        rows.append(row)
    R = pd.DataFrame(rows)
    R.to_csv(HERE + "F4_label_check.tsv", sep="\t", index=False)
    D.to_csv(HERE + "C4d_fastq_cells.tsv", sep="\t", index=False)
    print(f"Written: {HERE}F4_label_check.tsv ({len(R)} AD-model FASTQ cells; flagged {int((R.Flags != '').sum()) if len(R) else 0})")
    if len(R):
        print(R[R.Flags.ne("") | R.Note.ne("")][["Cell_id", "Transgene_diff", "Glia_diff", "Flags", "Note"]].to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
