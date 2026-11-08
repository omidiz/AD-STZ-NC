"""F3 - list of the FASTQ cells that are ready (analysis/rodent/fastq/cells/<cell>/counts.tsv.gz), for C5: C4d_fastq_cells.tsv.
The cell rows come from each cell's cell.tsv (written by F2); cells made before cell.tsv existed get their counts from samples.tsv.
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
        if os.path.exists(d + "cell.tsv"):
            rows.append(pd.read_csv(d + "cell.tsv", sep="\t", dtype=str).iloc[0].to_dict())
        else:
            s = pd.read_csv(d + "samples.tsv", sep="\t", dtype=str)
            rows.append({"Cell_id": c, "n_control": int((s.Group == "control").sum()), "n_case": int((s.Group == "case").sum()), "Status": "ready"})
    R = pd.DataFrame(rows, columns=None if rows else ["Cell_id", "Status"])
    R.to_csv(HERE + "C4d_fastq_cells.tsv", sep="\t", index=False)
    print(f"Written: {HERE}C4d_fastq_cells.tsv ({len(R)} FASTQ cells ready)")


if __name__ == "__main__":
    sys.exit(main())
