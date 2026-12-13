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
ORDER = ["PRJNA1177499", "PRJNA480998", "PRJNA342656"]   # 2026-12-13: PRJNA873087 and PRJNA1231526 removed (supervisor)
MICRO = ["GSE181547", "GSE66451", "GSE6388"]               # 2026-12-13: microarray series added (supervisor), in this order
G = pd.read_csv("New_start/03_nicotine/results/genes.tsv.gz", sep="\t").set_index("gene_id").gene_name
SUM = pd.read_csv(R + "deg_summary.tsv", sep="\t")
NOTES = {
    "PRJNA873087": "PFC, 11 months, nicotine in drinking water 3 months. Sex from the data: WT-Nicotine 4 female, WT-Water 4 male (sex equals group).",
    "PRJNA1177499": "Nucleus accumbens. Nicotine v saline (3 v 3): Saline_3 and Nicotine_2 removed (supervisor, 2026-12-13); the caffeine and arecoline groups are not used.",
    "PRJNA480998": "Nucleus accumbens mRNA. COUNT: all 24 NAc samples (5 groups). DEG: chronic nicotine v its control (tartaric acid).",
    "PRJNA342656": "APP/PS1 hippocampus, 7 and 18 months. Interaction: ~ age + treatment + age:treatment (12 samples).",
    "GSE181547": "Microarray (MTA 1.0), NAc, C57BL/6J: chronic nicotine (minipump 14 d) v chronic saline (5 v 6); limma on the deposited normalised values (as GEO2R).",
    "GSE66451": "Microarray (Mouse Gene 2.0 ST), lateral and medial habenula, nicotine self-administration 44 d v control: 1 array per group, so log2 fold changes only (no test).",
    "GSE6388": "Microarray (MG-U74Av2, MAS5 values, log2), neocortex and hippocampus of juvenile mice, nicotine 10 mg/kg i.p. x3, one week later: nicotine v saline (6 v 6 per region; kainate group not used).",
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
        "Sheets: for each project <project>_COUNT then <project>_DEG, then one sheet per microarray series (limma; Significant = adj.P.Val < 0.05 and |log2FC| > 0.5). PCA plots: PCA_five_projects.pdf.",
        "Sex was read from the data (Xist v Y-chromosome genes); it is not reported by the projects."]})
    intro.to_excel(xw, sheet_name="Guide", index=False)
    NT = pd.DataFrame({"No": range(1, len(ORDER + MICRO) + 1), "Project": ORDER + MICRO, "Note": [NOTES[p] for p in ORDER + MICRO]})
    NT.to_excel(xw, sheet_name="Guide", index=False, startrow=7)
    r_sum = 7 + len(NT) + 2
    MS = pd.read_csv(R + "micro_summary.tsv", sep="\t").rename(columns={"Series": "Project", "n_case": "n_numerator", "n_control": "n_denominator", "Probes": "Genes_tested"})
    SUM = pd.concat([SUM, MS], ignore_index=True)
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
    for g in MICRO:   # one sheet per microarray series, comparisons side by side
        col = 0
        for title in SUM[SUM.Project == g].Comparison:
            f = R + "micro/" + g + "__" + pd.Series([title]).str.replace(r"[^A-Za-z0-9]+", "_", regex=True)[0] + ".tsv.gz"
            if not os.path.exists(f):
                continue
            d = pd.read_csv(f, sep="\t")
            pd.DataFrame({title: []}).to_excel(xw, sheet_name=g, index=False, startcol=col, startrow=0)
            d.to_excel(xw, sheet_name=g, index=False, startcol=col, startrow=1)
            ws = xw.sheets[g]; ws.cell(row=1, column=col + 1).font = Font(bold=True, size=12)
            for j in range(d.shape[1]):
                c = ws.cell(row=2, column=col + 1 + j); c.font = bold; c.fill = head
                ws.column_dimensions[get_column_letter(col + 1 + j)].width = 13
            flag = "Significant" if d.Significant.notna().any() else "Changed_2fold_no_test"
            sc = d.columns.get_loc(flag)
            for i, v in enumerate(d[flag].tolist()):
                if v is True or v == "TRUE" or v == 1:
                    for j in (0, 1, sc):
                        ws.cell(row=3 + i, column=col + 1 + j).fill = sig
            col += d.shape[1] + 1
        xw.sheets[g].freeze_panes = "A3"
    ws = xw.sheets["Guide"]   # replicate check
    notes = ["Replicate check and revision of 2026-12-13 (supervisor):",
             "PRJNA873087 removed (sex cannot be separated from nicotine: WT-Nicotine 4 females, WT-Water 4 males).",
             "PRJNA1231526 removed (no separation of the groups in the PCA; in the PFC the LPS-response genes suggest swapped labels of 2 LPS and 2 saline samples).",
             "PRJNA1177499: Saline_3 and Nicotine_2 removed (Nicotine_2 carries olfactory-epithelium genes: Omp, Stoml3, Cyp2g1); PCA and DEG redone on 3 v 3.",
             "PRJNA480998: PC1 of nicotine v control follows library quality (STAR unique %, r = -0.95), which differs between the groups: part of the DEG may be technical.",
             "PRJNA342656: age dominates (PC1 74%); 7M-2 lies between the ages.",
             "PRJNA1177499 (after the revision): the 3 nicotine samples have about 3-fold lower striatal projection-neuron genes (Drd1, Ppp1r1b, Penk, Tac1, Gpr88, Rgs9) and higher cortical Slc17a7 than the saline samples: a dissection difference between the groups; many of the 444 DEG are these genes.",
             "GSE66451: one array per group: no statistical test is possible; Changed_2fold_no_test marks |log2FC| >= 1."]
    start = ws.max_row + 2
    for i, t in enumerate(notes):
        c = ws.cell(row=start + i, column=1, value=t)
        if i == 0: c.font = bold; c.fill = PatternFill("solid", fgColor="FFF2CC")
print("written:", R + "Five_projects_COUNT_DEG.xlsx")
