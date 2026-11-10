import json
import sys

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

SRC, OUT = sys.argv[1], sys.argv[2]
DATE = "2026-10-22"
wb = openpyxl.load_workbook(SRC)
ws = wb["Candidate_Datasets"]
hdr = [c.value for c in ws[1]]
col = {h: i + 1 for i, h in enumerate(hdr)}
HEAD_FILL = PatternFill("solid", fgColor="1F4E6B")
LAYER_FILL = {"A": "D9EAD3", "B": "FFF2CC", "C": "EDEDED", "Exclude": "F4CCCC", "Pending": "CFE2F3"}

def row_of(acc):
    for r in range(2, ws.max_row + 1):
        if ws.cell(r, col["GSE_ID"]).value == acc:
            return r
    raise KeyError(acc)

def setrow(r, **kw):
    for k, v in kw.items():
        ws.cell(r, col[k]).value = v
    ws.cell(r, col["Layer"]).fill = PatternFill("solid", fgColor=LAYER_FILL[ws.cell(r, col["Layer"]).value])

def append(r, h, text):
    old = ws.cell(r, col[h]).value
    ws.cell(r, col[h]).value = text if old in (None, "", "None") else f"{old}\n\n{text}"

changes = []

# ---------------------------------------------------------------- PRJNA1533848: verified
r = row_of("PRJNA1533848")
setrow(r,
       Species="Mus musculus (NCBI SRA)",
       Tissue="Hippocampus (HIP) — plus PFC, SN, CPU, VTA, NAc in the same project",
       Assay="Bulk RNA-seq; Illumina NovaSeq 6000; paired-end",
       Candidate_Contrast="HIP Nicotine (N1–N5) vs HIP Saline (S1–S5) after CPP; separate withdrawal stratum HIP NW1–NW5 vs SW1–SW6 (Layer B)",
       N_Control="5 HIP saline libraries (S1–S5)",
       N_Exposed="5 HIP nicotine libraries (N1–N5)",
       Data_Availability="FASTQ in SRA (106 runs in project; ~4.3 GB per HIP run); no processed count matrix; no linked publication",
       Layer="A",
       Eligibility_Status="Eligible-conditional (exposure protocol details from submitter; QC; D-07)",
       Verification_Status="Verified 2026-10-22 from NCBI BioProject description + SRA runinfo: Mus musculus, RNA-Seq, 106 runs; HIP N1–N5 / S1–S5 and NW1–NW5 / SW1–SW6; animal codes consistent across regions. Dose, route, schedule, age and sex not in metadata (Sex = 'missing').",
       Reason="Core: mouse hippocampus, repeated nicotine during CPP vs saline (D-01: no minimum duration), bulk RNA-seq; withdrawal arm handled separately in B",
       Exposure_class="Repeated (CPP conditioning; schedule to confirm) + separate withdrawal stratum",
       Independent_Animals="5 N vs 5 S (HIP); withdrawal 5 NW vs 6 SW",
       Stat_Tier="1/2 (SAP threshold)",
       Matrix_type="FASTQ only (requires alignment/quantification)",
       Last_Updated=DATE)
append(r, "Audit_Notes",
       "M2b verification (2026-10-22): BioProject PRJNA1533848 (registered 2026-09-23) exists and describes bulk RNA-seq of VTA, NAc, HIPP, PFC, SN and CPU after CPP (Chronic Nicotine [N] vs Saline [S]) and after withdrawal (NW vs SW), n=5 biological replicates per group; extends PRJNA1521358 (VTA/NAc N vs S). "
       "SRA runinfo confirms 106 Mus musculus RNA-Seq runs on NovaSeq 6000 with sample names N#_HIP, S#_HIP, NW#_HIP, SW#_HIP. Earlier 'UNVERIFIED ACCESSION' status is resolved. Remaining: exact nicotine dose/route/days, age, sex, last-dose-to-sampling interval (ask submitter).")
changes.append(("Candidate_Datasets", "PRJNA1533848", "Pending -> A. Accession and sample structure verified via NCBI BioProject + SRA runinfo.", "M2b verification"))

r = row_of("PRJNA1521358")
setrow(r, Verification_Status="Verified 2026-10-22: BioProject exists (VTA/NAc N vs S after CPP); same lab and animal codes as PRJNA1533848", Last_Updated=DATE)
changes.append(("Candidate_Datasets", "PRJNA1521358", "Verification_Status updated (accession exists; Layer C unchanged).", "M2b verification"))

# ---------------------------------------------------------------- new rows from M2b
new_rows = [
    dict(GSE_ID="CRA007157", Exposure="Nicotine intravenous self-administration (groups NH, HAR, NIC; details on GSA)", Species="Rattus norvegicus",
         Tissue="Nucleus accumbens", Assay="RNA-seq; BGISEQ-500", Candidate_Contrast="Nicotine SA groups vs control (to verify)",
         N_Control="To verify", N_Exposed="To verify", Data_Availability="FASTQ on GSA (PRJCA009953)", Publication_DOI="Not identified",
         Notes="Found in M2b GSA search (2026-10-22). Title: 'RNA-SEQ data of rat self administration'. Non-hippocampal; descriptive only.",
         Layer="C", Eligibility_Status="Descriptive only (C)", Verification_Status="GSA project page read via browser 2026-10-22",
         Reason="Non-hippocampal (NAc) nicotine RNA-seq", Exposure_class="Repeated (self-administration)", Molecule="mRNA"),
    dict(GSE_ID="PRJNA1029816", Exposure="Bilateral ICV-STZ (AD model) ± Danggui-Shaoyao-san", Species="Rattus norvegicus",
         Tissue="Gut (16S rDNA); hippocampus only histology/Western", Assay="16S rDNA amplicon sequencing", Candidate_Contrast="None for brain transcriptome",
         N_Control="—", N_Exposed="—", Data_Availability="SRA (16S)", Publication_DOI="Not identified",
         Notes="Found in M2b BioProject search (2026-10-22). ICV-STZ model but no brain expression data.",
         Layer="Exclude", Eligibility_Status="Excluded", Verification_Status="BioProject description read 2026-10-22",
         Reason="ICV-STZ but only gut microbiome sequencing; non-brain", Exposure_class="ICV-STZ", Molecule="Microbiome"),
    dict(GSE_ID="PRJEB61724", Exposure="High-fat diet ± i.p. STZ (systemic), 6 months", Species="Mus musculus",
         Tissue="Cerebral cortex and hippocampus", Assay="Bulk RNA-seq (3 biological replicates per condition)", Candidate_Contrast="SD/HFD × vehicle/STZ i.p.",
         N_Control="3", N_Exposed="3", Data_Availability="ENA", Publication_DOI="Not identified",
         Notes="Found in M2b BioProject search (2026-10-22).",
         Layer="Exclude", Eligibility_Status="Excluded", Verification_Status="BioProject description read 2026-10-22",
         Reason="Condition 1: systemic (i.p.) STZ, not ICV", Exposure_class="Systemic STZ", Molecule="mRNA"),
    dict(GSE_ID="PRJNA731601", Exposure="Intrauterine hyperglycemia (STZ injection of pregnant dams)", Species="Mus musculus (ICR)",
         Tissue="Fetal hippocampus (E18.5)", Assay="RNA-seq (PRJNA731602: RRBS)", Candidate_Contrast="GDM vs control fetuses",
         N_Control="To verify", N_Exposed="To verify", Data_Availability="SRA", Publication_DOI="Not identified",
         Notes="Found in M2b BioProject search (2026-10-22). Linked RRBS project PRJNA731602.",
         Layer="Exclude", Eligibility_Status="Excluded", Verification_Status="BioProject description read 2026-10-22",
         Reason="Condition 1: systemic maternal STZ; developmental", Exposure_class="Developmental/parental", Molecule="mRNA"),
    dict(GSE_ID="PRJNA1306985", Exposure="STZ-induced diabetes + sevoflurane/propofol", Species="Mus musculus",
         Tissue="Hippocampus", Assay="Transcriptomics + metabolomics", Candidate_Contrast="Anesthetic arms in diabetic mice",
         N_Control="To verify", N_Exposed="To verify", Data_Availability="SRA", Publication_DOI="Not identified",
         Notes="Found in M2b BioProject search (2026-10-22).",
         Layer="Exclude", Eligibility_Status="Excluded", Verification_Status="BioProject description read 2026-10-22",
         Reason="Condition 1: diabetic (systemic) STZ model", Exposure_class="Systemic STZ", Molecule="mRNA"),
    dict(GSE_ID="PMID:38377778", Exposure="Maternal nicotine exposure", Species="Mus musculus",
         Tissue="Offspring hippocampus (adolescent)", Assay="Whole-transcriptome / ceRNA sequencing", Candidate_Contrast="Offspring of nicotine vs control dams",
         N_Control="To verify", N_Exposed="To verify", Data_Availability="To verify", Publication_DOI="To verify",
         Notes="Found in M2b PubMed check (2026-10-22).",
         Layer="Exclude", Eligibility_Status="Excluded", Verification_Status="PubMed title/abstract 2026-10-22",
         Reason="Developmental (maternal) exposure", Exposure_class="Developmental/parental", Molecule="mRNA + Small RNA"),
]
for d in new_rows:
    r = ws.max_row + 1
    for k, v in d.items():
        ws.cell(r, col[k]).value = v
    ws.cell(r, col["Preliminary_Status (legacy v10)"]).value = "Added in M2b (v12)"
    ws.cell(r, col["Funding_COI"]).value = "Not assessed"
    ws.cell(r, col["Age_status"]).value = "Not assessed"
    ws.cell(r, col["Genotype"]).value = "Not assessed"
    ws.cell(r, col["Independent_Animals"]).value = "Not assessed"
    ws.cell(r, col["Stat_Tier"]).value = "NA"
    ws.cell(r, col["Matrix_type"]).value = "Not assessed"
    ws.cell(r, col["Last_Updated"]).value = DATE
    for c in range(1, ws.max_column + 1):
        ws.cell(r, c).alignment = Alignment(wrap_text=True, vertical="top")
    ws.cell(r, col["Layer"]).fill = PatternFill("solid", fgColor=LAYER_FILL[d["Layer"]])
    ws.cell(r, col["Layer"]).font = Font(bold=True)
changes.append(("Candidate_Datasets", f"{len(new_rows)} new rows", "Added M2b records: CRA007157 (C), PRJNA1029816, PRJEB61724, PRJNA731601, PRJNA1306985, PMID:38377778 (Exclude).", "M2b search"))
ws.auto_filter.ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"

# ---------------------------------------------------------------- Search_Log
sl = wb.create_sheet("Search_Log", 2)
sl.append(["Search_ID", "Date", "Database", "Query (exact)", "Filters", "Records", "Already in inventory", "New relevant", "Notes"])
logs = json.load(open("search_log.json"))
for x in logs:
    sl.append(x)
for c in sl[1]:
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = HEAD_FILL
for i, w in enumerate([12, 11, 18, 70, 26, 10, 24, 34, 50], start=1):
    sl.column_dimensions[get_column_letter(i)].width = w
for row in sl.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")
changes.append(("Search_Log", "New sheet", f"{len(logs)} M2b searches logged with exact query, date, record counts and outcome.", "Protocol §4; Steps sub-step 12"))

# ---------------------------------------------------------------- Feasibility matrix refresh
wf = wb["Feasibility_Matrix"]
wf["A1"] = "Hippocampal 4-cell matrix by layer — status 2026-10-22 after lean M2b (D-01/D-09 decided; D-07 open; provisional)"
for r in range(3, 8):
    if wf.cell(r, 1).value == "Mouse × Nicotine":
        wf.cell(r, 2).value = "PRJNA1533848 (5 v 5; FASTQ; verified 2026-10-22)\nPMID:37864452 (3 v 3; data from author pending)"
        wf.cell(r, 3).value = "Keady-Turner snRNA (abstract)"
        wf.cell(r, 4).value = "PRJNA1533848 withdrawal (5 NW v 6 SW)\nGSE291083 (acute; 6 v 6)\nGSE6388 (acute, juvenile; 6 v 6)\nGSE86828 (APP/PS1; 3 v 3 × 2 ages)\nPMID:40620832 (withdrawal; 5 v 5)"
        wf.cell(r, 5).value = "k = 1"
        wf.cell(r, 6).value = "FASTQ -> counts; exposure details from submitter"
changes.append(("Feasibility_Matrix", "Mouse × Nicotine", "Public core dataset now available (PRJNA1533848): k = 0 -> 1.", "M2b verification"))

# ---------------------------------------------------------------- change log
wl = wb["Change_Log_v11"]
wl.title = "Change_Log"
wl.append(["— v12 (2026-10-22, lean M2b) —", "", "", ""])
for x in changes:
    wl.append(list(x))
for row in wl.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")

rd = wb["README_v11"]
rd.title = "README"
rd["A1"] = "M2a/M2b Dataset Inventory — version 12 (2026-10-22, after lean M2b)"
wb.save(OUT)
print("saved", OUT)
