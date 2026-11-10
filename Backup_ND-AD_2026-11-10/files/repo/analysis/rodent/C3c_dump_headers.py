"""C3c - for the cells C3b marked MISMATCH: list each downloaded file with its full column names (and, for xlsx and
unusual text files, the first rows), so the rules in c3_rules.py can be fixed.

Run on the server, in the ndad environment, from the repository root (after C3b):
    python analysis/rodent/C3c_dump_headers.py
Output (commit it): analysis/rodent/C3_headers.txt"""
import gzip, os, re, sys, tarfile
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
RAW = os.path.expanduser("~/ndad_data/raw")
sys.path.insert(0, HERE)
from C3a_sample_sheet import headers  # noqa: E402


def first_rows(p, n=6):
    """First rows of a file, cut to 300 characters each."""
    try:
        return _first_rows(p, n)
    except Exception as e:
        return [f"(unreadable: {e.__class__.__name__}: {str(e)[:100]})"]


def _first_rows(p, n):
    if re.search(r"\.xlsx?$", p):
        import openpyxl
        ws = openpyxl.load_workbook(p).worksheets[0]
        return ["\t".join("" if c is None else str(c) for c in r[:30])[:300] for r in ws.iter_rows(max_row=n, values_only=True)]
    if p.endswith(".tar"):
        with tarfile.open(p) as t:
            return t.getnames()[:30]
    op = gzip.open if p.endswith(".gz") else open
    try:
        with op(p, "rt", errors="replace") as h:
            return [h.readline()[:300].rstrip("\n") for _ in range(n)]
    except Exception as e:
        return [f"(unreadable: {e.__class__.__name__})"]


def main():
    K = pd.read_csv(HERE + "C3_check.tsv", sep="\t", dtype=str).fillna("")
    recs = sorted({r.split(":")[0] for r in K[K.Status == "MISMATCH"].Record})
    with open(HERE + "C3_headers.txt", "w") as out:
        for acc in recs:
            out.write(f"\n##### {acc}\n")
            d = os.path.join(RAW, acc)
            if not os.path.isdir(d):
                out.write("(no download folder)\n"); continue
            try:
                H = headers(acc)
            except Exception as e:
                out.write(f"(headers failed: {e})\n"); continue
            for f, cols in H.items():
                size = os.path.getsize(os.path.join(d, f)) / 1e6
                out.write(f"--- {f} ({size:.1f} MB) {len(cols)} columns\n    " + " | ".join(map(str, cols))[:3000] + "\n")
                if re.search(r"\.xlsx?$|\.tar$", f) or len(cols) < 4:
                    for ln in first_rows(os.path.join(d, f)):
                        out.write("    > " + ln + "\n")
    print(f"Written: {HERE}C3_headers.txt ({len(recs)} records)")


if __name__ == "__main__":
    sys.exit(main())
