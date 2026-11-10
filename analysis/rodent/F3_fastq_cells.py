"""F3 - list of the FASTQ cells (analysis/rodent/fastq/cells/<cell>/counts.tsv.gz) for C5: C4d_fastq_cells.tsv.
The row of a cell comes from its cell.tsv (written by F2); cells made before cell.tsv existed get it from samples.tsv.
Status 'ready' is used by C5. Mapping rate (median over the cell's samples): below 20 % = ERROR (not an mRNA library, e.g.
GSE248068: ncRNA-seq runs); below 50 % = flag LOWMAP (kept; total-RNA / nuclear libraries map less to the transcriptome).
Run (main pipeline, before C5):   python analysis/rodent/F3_fastq_cells.py"""
import glob, os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"


def main():
    rows = []
    for d in sorted(glob.glob(HERE + "fastq/cells/*/")):
        c = os.path.basename(d.rstrip("/"))
        if not os.path.exists(d + "counts.tsv.gz"):
            continue
        s = pd.read_csv(d + "samples.tsv", sep="\t", dtype=str).fillna("")
        r = pd.read_csv(d + "cell.tsv", sep="\t", dtype=str).fillna("").iloc[0].to_dict() if os.path.exists(d + "cell.tsv") else {"Cell_id": c}
        pm = pd.to_numeric(s.get("Percent_mapped", pd.Series(dtype=str)), errors="coerce")
        med = float(pm.median()) if pm.notna().any() else float("nan")
        r.update({"Cell_id": c, "n_control": int((s.Group == "control").sum()), "n_case": int((s.Group == "case").sum()),
                  "Mapped_median": "" if med != med else round(med, 1), "Mapped_min": "" if med != med else round(float(pm.min()), 1),
                  "Flag": "LOWMAP" if 20 <= med < 50 else "",
                  "Status": f"ERROR mapping rate (median {med:.1f} %): not an mRNA library?" if med < 20 else "ready"})
        rows.append(r)
    R = pd.DataFrame(rows)
    first = ["Cell_id", "n_control", "n_case", "Mapped_median", "Mapped_min", "Flag", "Status"]
    R = R[first + [c for c in R.columns if c not in first]] if len(R) else pd.DataFrame(columns=first)
    R.to_csv(HERE + "C4d_fastq_cells.tsv", sep="\t", index=False)
    print(f"Written: {HERE}C4d_fastq_cells.tsv ({(R.Status == 'ready').sum()} FASTQ cells ready, {(R.Status != 'ready').sum()} not used, "
          f"{(R.Flag == 'LOWMAP').sum()} flagged LOWMAP)")


if __name__ == "__main__":
    sys.exit(main())
