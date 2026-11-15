"""Run table of a GSA record (Genome Sequence Archive, China) from the metadata workbook that the record's GSA page offers
(sheets Sample, Experiment, Run), in the layout read by F1_fastq_runs.py: one row per run with sample name, file names, sizes, MD5.
The workbooks were downloaded from the GSA pages by the researcher (CRA007157 and CRA015565 on 2026-11-14) and are kept unchanged
next to the tables.   Run:  python analysis/rodent/extra_sources/gsa_runs.py CRA007157 CRA015565"""
import os, re, sys, warnings
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"


def main():
    warnings.simplefilter("ignore")
    for cra in sys.argv[1:]:
        X = pd.read_excel(f"{HERE}{cra}/{cra}_metadata.xlsx", sheet_name=None, dtype=str)
        X = {k: v.rename(columns=lambda c: re.sub(r"\s+", " ", str(c)).strip()).fillna("") for k, v in X.items()}
        S, E, R = X["Sample"], X["Experiment"], X["Run"]
        E = E.merge(S[["Accession", "Sample name", "Sex"]].rename(columns={"Accession": "BioSample accession"}), on="BioSample accession")
        R = R.merge(E[["Accession", "BioSample accession", "Sample name", "Sex", "Layout", "Strategy"]].rename(columns={"Accession": "Experiment accession"}),
                    on="Experiment accession")
        name = lambda s: s.str.extract(r"^(\S+)")[0]
        size = lambda s: s.str.extract(r"\((\d+) bytes\)")[0]
        T = pd.DataFrame({"Run": R.Accession, "Experiment": R["Experiment accession"], "BioSample": R["BioSample accession"], "Sample": R["Sample name"],
                          "Sex": R.Sex, "Treatment": "", "Layout": R.Layout, "Strategy": R.Strategy,
                          "File1": name(R["Read filename 1"]), "Bytes1": size(R["Read filename 1"]), "MD5_1": R["Read file1 MD5"],
                          "File2": name(R["Read filename 2"]), "Bytes2": size(R["Read filename 2"]), "MD5_2": R["Read file2 MD5"]})
        T.to_csv(f"{HERE}{cra}/{cra}_runs.tsv", sep="\t", index=False)
        folder = re.sub(r"^ftp://download\.big\.ac\.cn/", "https://download.cncb.ac.cn/", R["DownLoad Read file1"].iloc[0]).rsplit("/", 2)[0] + "/"
        print(f"{cra}: {len(T)} runs, {T.Sample.nunique()} samples, {(T.Bytes1.astype(int) + T.Bytes2.astype(int)).sum() / 1e9:.0f} GB; folder {folder}")


if __name__ == "__main__":
    sys.exit(main())
