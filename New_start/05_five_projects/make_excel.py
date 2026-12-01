"""Five-project stage, step 3 of the final notebook: the one Excel file of the instructions.
Sheets: Guide (comparisons, numbers of DEG, samples with group, sex from the data and read QC), then for each project in the order of
the instructions <project>_COUNT (raw STAR + featureCounts counts, all genes counted in the project, one column per sample) and
<project>_DEG (one block of columns per comparison, side by side, each sorted by padj; Significant = padj < 0.05 and |log2FC| > 0.5).
Output: results/Five_projects_COUNT_DEG.xlsx
Run from the repository root (after assemble_five.py and run_five.R):  python New_start/05_five_projects/make_excel.py"""
import glob
import os

import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

D = "New_start/05_five_projects/"; W = D + "work/"; R = D + "results/"
ORDER = ["PRJNA873087", "PRJNA1177499", "PRJNA480998", "PRJNA1231526", "PRJNA342656"]
G = pd.read_csv("New_start/03_nicotine/results/genes.tsv.gz", sep="\t").set_index("gene_id").gene_name
SUM = pd.read_csv(R + "deg_summary.tsv", sep="\t")
NOTES = {
    "PRJNA873087": "PFC, 11 months, nicotine in drinking water 3 months. Sex from the data: WT-Nicotine 4 female, WT-Water 4 male (sex equals group).",
    "PRJNA1177499": "Nucleus accumbens. Nicotine v saline; the caffeine and arecoline groups of the project are not used.",
    "PRJNA480998": "Nucleus accumbens mRNA. COUNT: all 24 NAc samples (5 groups). DEG: chronic nicotine v its control (tartaric acid).",
    "PRJNA1231526": "Hippocampus: nicotine v saline. PFC: LPS v saline (not a nicotine comparison). GEO: one dose of nicotine.",
    "PRJNA342656": "APP/PS1 hippocampus, 7 and 18 months. Interaction: ~ age + treatment + age:treatment (12 samples).",
}
bold = Font(bold=True); head = PatternFill("solid", fgColor="DDEBF7"); sig = PatternFill("solid", fgColor="FCE4D6")

def style(ws, header_rows=1, width=14):
    for row in ws.iter_rows(min_row=1, max_row=header_rows):
        for c in row:
            c.font = bold; c.fill = head; c.alignment = Alignment(wrap_text=True, vertical="top")
    for i in range(1, ws.max_column + 1):
        ws.column_dimensions[get_column_letter(i)].width = width
    ws.freeze_panes = ws.cell(row=header_rows + 1, column=3)

with pd.ExcelWriter(R + "Five_projects_COUNT_DEG.xlsx", engine="openpyxl") as xw:
    # Guide
    intro = pd.DataFrame({"Five-project analysis (supervisor's instructions of 2026-12-01)": [
        "Counts: fastp -> STAR 2.7.11b (GRCm39, Ensembl 112) -> featureCounts (raw counts, all replicates, no sample left out).",
        "DEG: DESeq2 (Wald test) on the samples of the two compared groups; genes kept by edgeR filterByExpr; padj = Benjamini-Hochberg.",
        "Significant = padj < 0.05 and |log2FoldChange| > 0.5. log2FoldChange > 0: higher in the first group of the comparison name.",
        "Sheets: for each project <project>_COUNT then <project>_DEG, in the order of the instructions. PCA plots: PCA_five_projects.pdf.",
        "Sex was read from the data (Xist v Y-chromosome genes); it is not reported by the projects."]})
    intro.to_excel(xw, sheet_name="Guide", index=False)
    NT = pd.DataFrame({"No": range(1, 6), "Project": ORDER, "Note": [NOTES[p] for p in ORDER]})
    NT.to_excel(xw, sheet_name="Guide", index=False, startrow=7)
    r_sum = 7 + len(NT) + 2
    SUM.to_excel(xw, sheet_name="Guide", index=False, startrow=r_sum)
    smp = pd.concat([pd.read_csv(W + f"samples_{p}.tsv", sep="\t").assign(Project=p) for p in ORDER])
    keep = ["Project", "Region", "Group", "Sample", "Run", "Sex_from_data", "Reads_in", "Reads_after_fastp", "STAR_unique_pct",
            "featureCounts_assigned_pct", "Salmon_mapping_rate", "Library_type", "Status"]
    r_smp = r_sum + len(SUM) + 2
    smp[[c for c in keep if c in smp.columns]].to_excel(xw, sheet_name="Guide", index=False, startrow=r_smp)
    ws = xw.sheets["Guide"]; ws.column_dimensions["A"].width = 16; ws.column_dimensions["C"].width = 40
    for c in ws[1]: c.font = bold
    for r in (8, r_sum + 1, r_smp + 1):
        for c in ws[r]: c.font = bold; c.fill = head
    for p in ORDER:
        s = pd.read_csv(W + f"samples_{p}.tsv", sep="\t"); s = s[s.Status == "counted"]
        C = pd.read_csv(W + f"counts_{p}.tsv.gz", sep="\t", index_col=0)[s.Run.tolist()]
        C = C[C.sum(axis=1) > 0]
        C.columns = [f"{g} | {smp_} ({run})" for g, smp_, run in zip(s.Group, s.Sample, s.Run)]
        C.insert(0, "gene_name", G.reindex(C.index).values)
        C = C.reset_index()
        C.to_excel(xw, sheet_name=f"{p}_COUNT", index=False)
        ws = xw.sheets[f"{p}_COUNT"]; style(ws); ws.cell(row=1, column=1).comment = None
        # DEG blocks side by side
        col = 0
        for title in SUM[SUM.Project == p].Comparison:
            f = R + "deg/" + p + "__" + pd.Series([title]).str.replace(r"[^A-Za-z0-9]+", "_", regex=True)[0] + ".tsv.gz"
            if not os.path.exists(f):
                continue
            d = pd.read_csv(f, sep="\t")
            pd.DataFrame({title: []}).to_excel(xw, sheet_name=f"{p}_DEG", index=False, startcol=col, startrow=0)
            d.to_excel(xw, sheet_name=f"{p}_DEG", index=False, startcol=col, startrow=1)
            ws = xw.sheets[f"{p}_DEG"]
            ws.cell(row=1, column=col + 1).font = Font(bold=True, size=12)
            for j in range(d.shape[1]):
                c = ws.cell(row=2, column=col + 1 + j); c.font = bold; c.fill = head
                ws.column_dimensions[get_column_letter(col + 1 + j)].width = 13
            sc = d.columns.get_loc("Significant")
            for i, v in enumerate(d.Significant.tolist()):
                if v:
                    for j in (0, 1, sc):
                        ws.cell(row=3 + i, column=col + 1 + j).fill = sig
            col += d.shape[1] + 1
        xw.sheets[f"{p}_DEG"].freeze_panes = "A3"
print("written:", R + "Five_projects_COUNT_DEG.xlsx")
