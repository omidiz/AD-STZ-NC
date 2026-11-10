import re
import sys
from copy import copy

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

SRC, OUT = sys.argv[1], sys.argv[2]
TODAY = "2026-10-22"

wb = openpyxl.load_workbook(SRC)
ws = wb["Candidate_Datasets"]
hdr = [c.value for c in ws[1]]
col = {h: i + 1 for i, h in enumerate(hdr)}
NROW = ws.max_row

def val(r, h):
    return ws.cell(r, col[h]).value

def setv(r, h, v):
    ws.cell(r, col[h]).value = v

def append_note(r, h, text):
    old = val(r, h)
    setv(r, h, text if old in (None, "", "None") else f"{old}\n\n{text}")

change_log = []

# ---------------------------------------------------------------- 1. Study_ID / fill empty GSE_ID
def primary_pmid(r):
    notes = str(val(r, "Notes") or "")
    m = re.search(r"PMID[:\s]*?(\d{7,8})", notes)
    if m:
        return m.group(1)
    txt = " ".join(str(ws.cell(r, c).value or "") for c in range(1, len(hdr) + 1))
    m = re.search(r"PMID[:\s]*?(\d{7,8})", txt)
    return m.group(1) if m else None

filled = []
for r in range(2, NROW + 1):
    if not val(r, "GSE_ID"):
        p = primary_pmid(r)
        if p:
            setv(r, "GSE_ID", f"PMID:{p}")
            filled.append((r, p))
change_log.append(("Candidate_Datasets", f"{len(filled)} rows", "GSE_ID was empty; filled with primary PMID in the existing 'PMID:xxxxxxxx' convention (taken from the first PMID cited in Notes).", "Stable identifier for every row; needed for PubMed-sheet linkage"))

# ---------------------------------------------------------------- 2. Specific cell corrections
# GSE104031 (row 5): misplaced values
assert val(5, "GSE_ID") == "GSE104031"
setv(5, "Data_Availability", "GEO Series Matrix + quantile-normalized probe intensities + per-sample TXT (13 arrays, GPL11202); ICV-STZ arrays: GSM2787992 (2.5 mg/kg), GSM2787993 (3 mg/kg)")
setv(5, "N_Exposed", "2 arrays (one per dose: 2.5 and 3 mg/kg); doses are not replicates; no replication")
change_log.append(("Candidate_Datasets", "Row 5 (GSE104031)", "Data_Availability was '2' and N_Exposed was '0' (values in wrong fields); corrected from the row's own audit note.", "Field-level data error"))

# GSE137782 (row 4): author-confirmed design
assert val(4, "GSE_ID") == "GSE137782"
setv(4, "N_Control", "2 independent mice (WT-C-1; WT-C-2 = one animal sequenced on two flowcells: GSM4087793 + GSM4087794) — author-confirmed")
setv(4, "Data_Availability", "Processed per-animal gene counts (GSE137782_wt-veh-vs-stz-protein-coding-gene-counts.csv.gz; Veh1 = WT-C-1, Veh2 = WT-C-2 with both lanes merged — author-confirmed) + SRA reads (SRP222784; PRJNA573055). Integer raw-count status to be checked at M3 audit.")
append_note(4, "Audit_Notes",
    "Author correspondence (2026-10-22): PD Dr. Roman Sankowski (Universitätsklinikum Freiburg) replied to three questions: "
    "(1) GSM4087793 and GSM4087794 (WT-C-2_1/_2) are the same sample sequenced deeper on two flowcells -> one animal (technical replicate); "
    "(2) all controls were ICV vehicle-injected -> the GEO annotation 'treatment: untreated' for GSM4087792 (WT-C-1) is a metadata error; control condition 2 (same-study ICV-vehicle control) is satisfied; "
    "(3) count-matrix columns Veh1 and Veh2 correspond to WT-C-1 and WT-C-2 (lanes merged). "
    "Result: design verified; 3 STZ vs 2 Veh independent animals; Layer A, Stat_Tier 2 (provisional). Remaining check at M3: confirm the count file holds integer raw counts (not normalized). See Contact_Log C-02.")
change_log.append(("Candidate_Datasets", "Row 4 (GSE137782)", "N_Control, Data_Availability and Audit_Notes updated with the author's reply of 2026-10-22.", "Design verified by author (Contact_Log C-02)"))

# ---------------------------------------------------------------- 3. Layer classification (protocol v5.2, sections 3.4–3.5)
L = {}  # row -> dict of new fields

def put(rows, **kw):
    for r in rows:
        L.setdefault(r, {}).update(kw)

EXCL, C, B, A, P = "Exclude", "C", "B", "A", "Pending"

# --- core / hippocampal candidates (manual)
put([2], Layer=A, Eligibility="Pending (sample-level data on request)", Exposure_class="ICV-STZ", Age_status="Adolescent (~7 wk at ICV: 6 wk at purchase + 1 wk acclimation) — label only (D-09)", Genotype="WT", Independent_Animals="3 STZ vs 3 Saline (Methods 2.7)", Stat_Tier="2 (provisional)", Matrix_type="Not available (data on request)", Verification="Design verified from full text; data access pending", Reason="Core: hippocampus ICV-STZ bulk RNA-seq with same-study ICV saline; age is a label only (D-09); no public sample-level data yet")
put([3], Layer=A, Eligibility="Eligible-conditional (count-matrix check, QC, D-07)", Exposure_class="ICV-STZ", Age_status="To verify (adult male Long-Evans reported)", Genotype="WT", Independent_Animals="3 STZ+IN-saline vs 3 Sham+IN-saline (DFO arm excluded)", Stat_Tier="2 (provisional)", Matrix_type="Raw counts (GEO) + SRA", Verification="Design verified from GEO + full text; count matrix not yet inspected; 24-vs-9 sample discrepancy documented", Reason="Core: hippocampus, ICV-STZ, same-study sham, bulk RNA-seq")
put([4], Layer=A, Eligibility="Eligible-conditional (raw-count check, QC, D-07)", Exposure_class="ICV-STZ", Age_status="Adult (~6 months)", Genotype="WT (C57BL/6J)", Independent_Animals="3 STZ vs 2 Veh (author-confirmed)", Stat_Tier="2 (provisional)", Matrix_type="Processed per-animal counts (author-confirmed merge) + SRA", Verification="Design verified by author email 2026-10-22 (Contact_Log C-02)", Reason="Core: hippocampus, ICV-STZ vs ICV-vehicle, bulk RNA-seq; small control arm")
put([5], Layer=EXCL, Eligibility="Excluded", Exposure_class="ICV-STZ", Reason="Condition 2 failed: no matched ICV-sham control; one array per dose, no replication")
put([20], Layer=P, Eligibility="Pending (accession, RNA-seq groups, untreated-model contrast)", Exposure_class="ICV-STZ", Age_status="To verify", Genotype="WT", Verification="Literature lead only; corrigendum PMID 42323259 to review", Reason="Hippocampal ICV-STZ RNA-seq reported; eligibility of contrast and data unverified")
put([21], Layer=P, Eligibility="Pending (HOLD: AEA allocation per arm; BioProject access)", Exposure_class="ICV-STZ", Age_status="Adult (3–4 months)", Genotype="WT", Independent_Animals="4 vs 4 libraries reported; animal map pending", Stat_Tier="1/2 (SAP threshold)", Matrix_type="Raw reads reported (PRJNA1149930); not resolved", Verification="Design partly verified; possible unequal AEA co-injection", Reason="A only if AEA/vehicle identical in Sham and Model (condition 1)")
put([22], Layer=A, Eligibility="Eligible-conditional (FASTQ reprocessing, QC, D-01, D-07)", Exposure_class="Repeated (17 d, s.c. twice daily)", Age_status="Adult", Genotype="WT (F344; HIV-1Tg arms excluded)", Independent_Animals="12 Nicotine vs 12 Saline (F344, hippocampus)", Stat_Tier="1 (provisional)", Matrix_type="FASTQ (SRA SRP023266) — GEO has transcript-level FPKM only", Verification="GSM-SRR mapping and 12 animals/arm verified; last-dose-to-sampling interval unknown", Reason="Core: hippocampus, repeated direct nicotine, saline control; needs count reconstruction from FASTQ")
put([23], Layer=A, Eligibility="Pending (sample-level data from author)", Exposure_class="Repeated oral (escalating 50→200 µg/mL; duration to verify)", Age_status="To verify", Genotype="WT (C57BL/6)", Independent_Animals="3 Nic vs 3 Veh reported (silica arms excluded)", Stat_Tier="2 (provisional)", Matrix_type="Not available (author contacted)", Verification="Design from full text; Figshare holds figures only", Reason="Only potential mouse-nicotine core dataset (repeated oral nicotine; D-01 met); usable once data received")
put([24], Layer=A, Eligibility="Pending (data on request; vehicle handling of controls)", Exposure_class="Repeated (0.5 mg/kg/day s.c., 4 wk)", Age_status="Aged (20 months)", Genotype="WT (Sprague-Dawley)", Independent_Animals="6 vs 6 (RNA-seq, Fig. 2)", Stat_Tier="1/2 (SAP threshold)", Matrix_type="Not available (data on request)", Verification="Design verified from full text", Reason="Core under D-09 (age is a label only): hippocampus, repeated nicotine, aged rats; sensitivity analysis 'adult only' applies")
put([25], Layer=B, Eligibility="Pending (data access; last-dose-to-harvest interval)", Exposure_class="Withdrawal (14 d, then 24-h cessation)", Age_status="To verify", Genotype="WT (C57BL/6J)", Independent_Animals="5 vs 5 (RNA-seq, Fig. 1)", Stat_Tier="1/2 (SAP threshold)", Matrix_type="Not available", Verification="Design from full text; overlap with cerebellar study PMID 40735940 to check", Reason="B: hippocampus with one non-core feature (withdrawal class)")
put([26], Layer=B, Eligibility="Eligible-conditional for B (dose units, raw counts)", Exposure_class="Repeated (14 d minipump)", Age_status="Adult (7M) / Aged (18M)", Genotype="APP/PS1 (transgenic; no WT arm)", Independent_Animals="3 vs 3 per age group", Stat_Tier="2 (provisional)", Matrix_type="RPKM (GEO) + SRA", Verification="Design verified from GEO + paper", Reason="B: hippocampus with non-WT genotype (AD model); analyse 7M and 18M separately")
put([44], Layer=A, Eligibility="Pending (array platform, coverage D-07 and sample-level data)", Exposure_class="Repeated-short (3 d i.p.)", Age_status="Adolescent (5–6 wk) — label only", Genotype="WT (Sprague-Dawley)", Independent_Animals="3 per group reported", Stat_Tier="2 (provisional)", Matrix_type="Not available", Verification="Methods partly verified from publisher page", Reason="Core under D-01/D-09 (no minimum duration, no age limit); becomes C if no sample-level data; sensitivity analyses '≥7 d' and 'adult only' apply")
put([57], Layer=B, Eligibility="Eligible-conditional for B (QC)", Exposure_class="Acute (single 0.2 mg/kg i.p.; 24 h)", Age_status="Adult (2–6 months)", Genotype="WT (C57BL/6)", Independent_Animals="6 vs 6", Stat_Tier="1/2 (SAP threshold)", Matrix_type="Raw counts + SRA", Verification="Design verified from paper (PMID 40663491)", Reason="B: hippocampus, acute class")
put([58], Layer=B, Eligibility="Eligible-conditional for B (QC; old platform)", Exposure_class="Acute (3 injections in one day; collected 7 d later)", Age_status="Juvenile (P23 exposure) — label only", Genotype="WT (C57BL/6N)", Independent_Animals="6 vs 6 hippocampal arrays", Stat_Tier="1/2 (SAP threshold)", Matrix_type="CEL files (GPL81, 12,488 probe sets)", Verification="Design verified from GEO + paper", Reason="B: hippocampus, acute and juvenile; D-07 coverage check")
put([193], Layer=P, Eligibility="Pending (accession provenance; exposure protocol; D-01)", Exposure_class="Repeated (CPP conditioning) + separate withdrawal arms", Age_status="To verify", Genotype="To verify", Independent_Animals="5 vs 5 libraries reported; animal IDs unverified", Stat_Tier="1/2 (SAP threshold; unverified)", Matrix_type="FASTQ reported (SRA); unverified", Verification="Accession reported reachable in a later user review; exposure details and sample identities unverified", Reason="Possible mouse-nicotine hippocampal dataset; A if accession, sample identities and repeated CPP exposure are verified (D-01 has no minimum)", Funding_COI="Industry link reported in v5.2 inventory note — verify and record source")
put([194], Layer=P, Eligibility="Pending (accession; vapor vehicle control; allocation)", Exposure_class="Repeated vapor (14 × 12 h) + withdrawal arm", Age_status="Adult", Genotype="To verify", Independent_Animals="N=4 mentioned; allocation unknown", Stat_Tier="NA (allocation unknown)", Matrix_type="snRNA-seq; pseudobulk by animal required", Verification="Conference abstract only", Reason="Condition 1 check: nicotine effect isolatable only if control is vehicle vapor (not air); B if pseudobulk possible, else C")
put([35], Layer=C, Eligibility="Descriptive only (C)", Exposure_class="Repeated (adolescent, minipump)", Age_status="Adolescent", Genotype="WT (Long-Evans)", Stat_Tier="NA (Ns unverified)", Matrix_type="Not available", Verification="Abstract/methods partly reviewed; same family as PMID 16814262", Reason="Hippocampal legacy array but no sample-level data; adolescent; harmonised with row 179")
put([179], Layer=C, Eligibility="Descriptive only (C)", Exposure_class="Repeated (adolescent)", Age_status="Adolescent", Genotype="WT", Stat_Tier="NA (Ns unverified)", Matrix_type="Not available", Verification="Abstract reviewed; same family as PMID 17234382", Reason="Harmonised with row 35: adolescent hippocampal array, no sample-level data")
put([17], Layer=EXCL, Eligibility="Linked record (no new cohort)", Reason="Secondary reanalysis of GSE281803 / PXD048720; counted under source records")

# --- systemic / other STZ and non-relevant STZ records
put([6, 7, 9], Layer=EXCL, Eligibility="Excluded", Exposure_class="Systemic STZ", Reason="Condition 1: STZ not ICV (systemic/diabetic model)")
put([8], Layer=EXCL, Eligibility="Excluded", Exposure_class="None", Reason="No STZ transcriptomic contrast")
put([10], Layer=EXCL, Eligibility="Excluded", Exposure_class="Other STZ route", Reason="Condition 1: intravitreal neonatal STZ; retina")
put([11], Layer=EXCL, Eligibility="Excluded", Exposure_class="None", Reason="Stroke model; no ICV-STZ contrast")
put([12, 19], Layer=C, Eligibility="Descriptive only (C)", Exposure_class="ICV-STZ", Reason="Non-hippocampal tissue; targeted assay")
put([13], Layer=EXCL, Eligibility="Excluded", Exposure_class="ICV-STZ", Reason="Non-brain tissue (duodenum); protein assays")
put([14, 15, 16], Layer=C, Eligibility="Descriptive only (C)", Exposure_class="ICV-STZ", Molecule="Protein", Reason="Proteomics (supporting evidence)")
put([18], Layer=C, Eligibility="Descriptive only (C)", Exposure_class="ICV-STZ", Reason="Hippocampus but targeted 84-gene qPCR panel (below D-07)")

# --- nicotine, explicit exclusions (condition 1/2, out of scope)
excl_rows = {
    60: "No in vivo nicotine contrast",
    61: "No independent nicotine contrast",
    62: "Parental (paternal) exposure; offspring not directly exposed",
    63: "Developmental (maternal) exposure; out of scope",
    64: "Parental (paternal) exposure; offspring not directly exposed",
    65: "Prenatal e-cigarette exposure (mixture; developmental)",
    66: "Prenatal exposure; DNA methylation only",
    67: "In vitro; no nicotine contrast",
    68: "Parental exposure; methylation; linked record",
    71: "E-cigarette mixture; non-brain tissue",
    72: "In vitro cell culture",
    73: "In vitro; not nicotine (acetamiprid)",
    74: "In vitro; not nicotine (imidacloprid)",
    75: "In vitro cell culture",
    76: "Non-brain tissue (aorta)",
    77: "Human cell line; in vitro",
    78: "Parental exposure; liver",
    79: "Parental exposure; ATAC-seq; liver",
    80: "E-cigarette mixture; colon",
    81: "No nicotine exposure (cocaine)",
    82: "Human observational smoking",
    83: "No nicotine contrast; DRG",
    84: "Tobacco-smoke mixture; respiratory tissue",
    85: "Prenatal exposure; palate",
    86: "Parental exposure; liver",
    87: "Human in vitro lung cells",
    88: "No nicotine contrast; lung",
    89: "Human observational; no isolated nicotine contrast",
    90: "Tobacco mixtures; human in vitro",
    91: "E-cigarette extract; in vitro",
    92: "Heated tobacco aerosol; human in vitro",
    93: "E-cigarette aerosol; aorta",
    94: "Nicotine-free e-cigarette; human",
    95: "Nicotine-free e-cigarette; human methylation",
    96: "Human observational",
    97: "E-cigarette aerosol; aorta",
    98: "Human smoking; airway",
    99: "Cigarette smoke; ocular tissue",
    100: "Smoking-associated ocular study",
    101: "Human in vitro vaping",
    102: "Human observational; microbiome",
    103: "Paternal morphine; no nicotine",
    104: "Morphine; no nicotine",
    105: "Human OUD; no nicotine",
    106: "Pancreatitis model; no nicotine",
    107: "1,4-dioxane; no nicotine",
    108: "Human periodontitis",
    109: "Human COPD observational",
    110: "Developmental (maternal) exposure",
    111: "Prenatal exposure",
    113: "Ketamine; no nicotine contrast",
    116: "Nicotine e-liquid aerosol (mixture)",
    117: "Basal strain comparison; no nicotine",
    118: "Perinatal (maternal) exposure",
    119: "Flavored e-cigarette aerosol",
    121: "Methamphetamine; no nicotine",
    122: "Reused reference expression; no nicotine expression contrast",
    126: "Non-brain tissue (adrenal)",
    127: "Developmental e-cigarette exposure",
    128: "Psilocybin/ketanserin; no nicotine",
    130: "Perinatal nicotine+alcohol co-exposure",
    134: "Gestational exposure",
    137: "Alcohol/cocaine; no nicotine",
    138: "Cocaine; no nicotine",
    141: "E-cigarette aerosol",
    142: "E-cigarette (vaping) exposure",
    147: "Cocaine/tDCS; no nicotine",
    159: "Non-brain tissue (adrenal)",
    160: "Genotype comparison; no nicotine-vs-control expression",
    163: "Cocaine pre-treatment (co-exposure)",
    164: "No nicotine exposure",
    165: "Review; no dataset",
    166: "Muscle tissue; no nicotine RNA contrast",
    167: "Alcohol+nicotine co-access (co-exposure)",
    168: "Basal genotype contrast; no nicotine",
    169: "Paternal morphine",
    173: "Human; no nicotine exposure",
    176: "Maternal smoke/e-cigarette (developmental)",
    178: "In vitro cultured neurons",
}
for r, why in excl_rows.items():
    put([r], Layer=EXCL, Eligibility="Excluded", Reason=why)

# --- duplicates
for r in (195, 196, 197, 198, 199):
    put([r], Layer=EXCL, Eligibility="Linked record (SuperSeries duplicate)", Reason="SuperSeries parent; counted under child records")

# --- everything else: Layer C (direct in vivo nicotine or ICV-STZ, but non-hippocampal / targeted / other molecule / no data)
for r in range(2, NROW + 1):
    if r not in L:
        put([r], Layer=C, Eligibility="Descriptive only (C)", Reason=None)

# heuristic overrides after review
put([37], Exposure_class="Repeated (adult arm; separate adolescent arm)")
put([50], Exposure_class="Repeated (14 d s.c.)")
put([144], Exposure_class="Repeated (s.c.)")
put([172, 56], Reason=None)

# tier-3 pooled / single-sample rows
for r in (50, 69, 70, 131):
    put([r], Stat_Tier="3 (pooled or <2 animals)")

# ---------------------------------------------------------------- 4. heuristic fields for remaining rows
def exposure_class(r):
    t = " ".join(str(val(r, h) or "") for h in ("Exposure", "Candidate_Contrast")).lower()
    if "icv" in t or "intracerebroventricular" in t:
        return "ICV-STZ" if "stz" in t or "streptozotocin" in t else "Other"
    if re.search(r"paternal|maternal|prenatal|gestation|perinatal", t):
        return "Developmental/parental"
    if "in vitro" in t:
        return "In vitro"
    if re.search(r"e-cig|smoke|tobacco|aerosol|vap", t):
        return "Mixture/vapor"
    if "nicotin" not in t:
        return "None"
    if "withdrawal" in t or "abstinen" in t or "cessation" in t:
        return "Repeated + withdrawal"
    if re.search(r"acute|single", t):
        return "Acute"
    if re.search(r"adolescen|p2\d|p3\d", t):
        return "Repeated (adolescent)"
    return "Repeated (unverified)"

def molecule(r):
    t = str(val(r, "Assay") or "").lower()
    parts = []
    genome = re.search(r"rna-seq|rna seq|mrna-seq|mrna seq|microarray|transcriptom|sequencing|genechip|affymetrix|agilent|illumina|codelink", t)
    targeted = re.search(r"qpcr|q-pcr|rt-pcr|real-time|in situ|pcr array|panel|targeted", t)
    if genome and not re.search(r"^(?=.*(mirna|microrna|small rna|trna))(?!.*mrna)", t):
        parts.append("mRNA")
    elif targeted:
        parts.append("mRNA (targeted)")
    if re.search(r"mirna|microrna|small rna|trna|tsrna", t):
        parts.append("Small RNA")
    if re.search(r"proteom|lc-ms|mass spec|itraq|tmt|2-de|maldi", t):
        parts.append("Protein")
    elif re.search(r"immuno|western|fos protein|fosb protein|c-fos|binding", t):
        parts.append("Protein (targeted)")
    if re.search(r"methyl|bisulfite|medip", t):
        parts.append("DNA methylation")
    if "atac" in t:
        parts.append("Chromatin")
    if "16s" in t:
        parts.append("Microbiome")
    if not parts:
        parts.append("Other/behavior")
    return " + ".join(parts)

for r in range(2, NROW + 1):
    d = L[r]
    d.setdefault("Exposure_class", exposure_class(r))
    d.setdefault("Molecule", molecule(r))
    d.setdefault("Age_status", "Not assessed")
    d.setdefault("Genotype", "Not assessed")
    d.setdefault("Independent_Animals", "Not assessed")
    d.setdefault("Stat_Tier", "NA")
    d.setdefault("Matrix_type", "Not assessed")
    d.setdefault("Verification", "M2a screening (abstract/GEO); not formally verified")
    d.setdefault("Funding_COI", "Not assessed")
    if not d.get("Reason"):
        legacy = str(val(r, "Preliminary_Status") or "")
        d["Reason"] = legacy.split(" - ", 1)[1] if " - " in legacy else legacy

# Contact references
contact_ref = {4: "C-01; C-02", 23: "C-03", 2: "C-05", 21: "C-05", 20: "C-05", 24: "C-05", 25: "C-05", 193: "C-05"}

# ---------------------------------------------------------------- 5. write new columns
new_cols = ["Layer", "Eligibility_Status", "Verification_Status", "Reason", "Exposure_class", "Age_status", "Genotype",
            "Independent_Animals", "Stat_Tier", "Matrix_type", "Molecule", "Funding_COI", "Contact_Log_Ref", "Last_Updated"]
key_map = {"Eligibility_Status": "Eligibility", "Verification_Status": "Verification"}
start = len(hdr) + 1
hdr_font = copy(ws.cell(1, 1).font)
hdr_fill = copy(ws.cell(1, 1).fill)
for j, h in enumerate(new_cols):
    c = ws.cell(1, start + j, h)
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.cell(1, col["Preliminary_Status"]).value = "Preliminary_Status (legacy v10)"

layer_fill = {A: "D9EAD3", B: "FFF2CC", C: "EDEDED", EXCL: "F4CCCC", P: "CFE2F3"}
for r in range(2, NROW + 1):
    d = L[r]
    for j, h in enumerate(new_cols):
        if h == "Contact_Log_Ref":
            v = contact_ref.get(r, "")
        elif h == "Last_Updated":
            v = TODAY if r in (2, 3, 4, 5, 20, 21, 22, 23, 24, 25, 26, 35, 44, 57, 58, 179, 193, 194) else ""
        else:
            v = d.get(key_map.get(h, h))
        c = ws.cell(r, start + j, v)
        c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.cell(r, start).fill = PatternFill("solid", fgColor=layer_fill[d["Layer"]])
    ws.cell(r, start).font = Font(bold=True)

for j in range(len(new_cols)):
    ws.column_dimensions[get_column_letter(start + j)].width = 22 if j not in (2, 3) else 40
ws.freeze_panes = "B2"
ws.auto_filter.ref = f"A1:{get_column_letter(start + len(new_cols) - 1)}{NROW}"

change_log.append(("Candidate_Datasets", "All rows", "Added protocol v5.2 columns: " + ", ".join(new_cols) + ". 'Preliminary_Status' kept as legacy v10 column.", "Protocol v5.2 Appendix A / Steps v1.2 Appendix D"))
change_log.append(("Candidate_Datasets", "Rows 2, 23, 24, 44", "Moved to Layer A after D-01 (no minimum duration) and D-09 (age not an inclusion criterion), decided by the researcher on 2026-10-22; age/duration kept as labels; eligibility still pending sample-level data.", "Researcher decision D-01/D-09"))
change_log.append(("Candidate_Datasets", "Rows 35 & 179", "PMID 17234382 (was 'Secondary candidate') and PMID 16814262 (was 'Not primary') harmonised: both Layer C (adolescent hippocampal arrays without sample-level data).", "Inconsistent status for the same study family"))

# ---------------------------------------------------------------- 6. PubMed sheet: fix stale Inventory_Rows
wp = wb["M2a_PubMed_89"]
ph = [c.value for c in wp[1]]
pc = {h: i + 1 for i, h in enumerate(ph)}
row_text = {r: " ".join(str(ws.cell(r, c).value or "") for c in range(1, len(hdr) + 1)) for r in range(2, NROW + 1)}
stale_col = wp.max_column + 1
id_col = stale_col + 1
layer_col = stale_col + 2
for j, h in enumerate(["Inventory_Rows_v10_stale", "Inventory_IDs", "Inventory_Layer"]):
    c = wp.cell(1, stale_col + j, h)
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
nfix = 0
for r in range(2, wp.max_row + 1):
    pm = str(wp.cell(r, pc["PMID"]).value or "").strip()
    if not pm:
        continue
    # primary match: rows whose GSE_ID is PMID:pm or whose Notes cite it first; fallback: any mention
    prim = [x for x in range(2, NROW + 1) if str(val(x, "GSE_ID")) == f"PMID:{pm}" or primary_pmid(x) == pm]
    found = prim or [x for x in range(2, NROW + 1) if re.search(rf"\b{pm}\b", row_text[x])]
    old = wp.cell(r, pc["Inventory_Rows"]).value
    wp.cell(r, stale_col, old)
    new = ", ".join(str(x) for x in found)
    if str(old) != new:
        nfix += 1
    wp.cell(r, pc["Inventory_Rows"], new)
    wp.cell(r, id_col, "; ".join(str(val(x, "GSE_ID")) for x in found))
    wp.cell(r, layer_col, "; ".join(L[x]["Layer"] for x in found))
change_log.append(("M2a_PubMed_89", f"{nfix} of {wp.max_row - 1} items", "Inventory_Rows pointed to wrong rows (stale after row reordering). Recomputed by PMID match; old values kept in 'Inventory_Rows_v10_stale'; added Inventory_IDs and Inventory_Layer.", "Broken cross-reference"))

# ---------------------------------------------------------------- 7. Contact_Log sheet
wc = wb.create_sheet("Contact_Log")
chdr = ["Contact_ID", "Study (row / ID)", "Recipient", "Address used", "Date_sent", "Date_reply", "Status", "Questions asked", "Reply summary", "Source of record", "Action taken"]
wc.append(chdr)
wc.append(["C-01", "Row 4 / GSE137782", "Dr. Huerta (Northwell, original GEO contact)", "Northwell address (not recorded)", "To confirm", "—", "Bounced: address no longer active", "Control-sample identity", "—", "Stated in user's email to Sankowski (2026-10-22)", "Re-routed to Sankowski (C-02)"])
wc.append(["C-02", "Row 4 / GSE137782", "PD Dr. Roman Sankowski, Universitätsklinikum Freiburg", "roman.sankowski@uniklinik-freiburg.de (cc: yalabed@northwell.edu)", "2026-10-22 14:26 (Tehran) / 12:57 CEST", "2026-10-22 14:42 (Tehran)", "Answered", "(1) GSM4087793/94 one mouse? (2) WT-C-1 vehicle-injected? (3) Veh1/Veh2 columns = WT-C-1/WT-C-2?", "(1) Yes, sequenced deeper -> 2 files, 1 animal; (2) all controls were Veh-injected; (3) yes", "Gmail thread screenshots shared by user, 2026-10-22", "Row 4 updated; Layer A; Stat_Tier 2"])
wc.append(["C-03", "Row 23 / PMID:37864452", "Dr. Xinrong Tao", "xrtao1116@hotmail.com", "2026-10-21 (per v10 Data_Availability note; time to confirm)", "", "Awaiting reply", "FASTQ or raw count matrix; sample-to-animal map; age; exposure duration; collection time; platform", "", "Inventory v10 note", "Follow up after 7–10 days"])
wc.append(["C-04", "To confirm", "Corresponding author 'Xue'", "To confirm", "To confirm", "—", "Bounced: mailbox full", "To confirm", "—", "User analysis of 2026-10-22", "Confirm study/date; retry later or use co-author"])
wc.append(["C-05", "Rows 2, 20, 21, 24, 25, 193", "Corresponding authors of PMID 35741643, 41139043, 39545064, 41236580, 40620832; submitter of PRJNA1533848", "To confirm", "Sent (user-confirmed 2026-10-22); exact dates to fill", "", "Sent — no reply yet", "Sample-level data / design clarifications", "", "User statement, 2026-10-22", "Fill exact send date per contact; follow up after 7–10 days"])
for c in wc[1]:
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
for i, w in enumerate([10, 22, 32, 34, 26, 20, 26, 44, 44, 30, 30], start=1):
    wc.column_dimensions[get_column_letter(i)].width = w
for row in wc.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")
change_log.append(("Contact_Log", "New sheet", "Created with C-01..C-05. Only C-02 (Sankowski) is fully documented; others marked 'To confirm'/'Not logged' per the protocol rule that no contact is logged as sent without a real date and source.", "Protocol v5.2 §4; Steps v1.2 sub-step 17"))

# ---------------------------------------------------------------- 8. Feasibility matrix
wf = wb.create_sheet("Feasibility_Matrix")
wf.append(["Hippocampal 4-cell matrix by layer — status 2026-10-22 (D-01/D-09 decided; D-07 open; provisional)"])
wf.append([])
wf.append(["Cell", "Layer A (core; incl. pending data)", "Pending (verification)", "Layer B (hippocampus, one non-core feature)", "Public data now usable in A", "Main bottleneck"])
wf.append(["Rat × ICV-STZ", "GSE281803 (3 v 3; tier 2)\nPMID:35741643 (3 v 3; adolescent label; data on request)", "PMID:39545064 (4 v 4; AEA HOLD)\nPMID:41139043 (unverified)", "—", "k = 1 (+1 if PMID:35741643 data received)", "Data on request"])
wf.append(["Mouse × ICV-STZ", "GSE137782 (3 v 2; tier 2; author-verified)", "—", "—", "k = 1", "Small control arm"])
wf.append(["Rat × Nicotine", "GSE47474 (12 v 12; tier 1; FASTQ reprocessing)\nPMID:41236580 (aged label; 6 v 6; data on request)\nPMID:18164502 (3-day; adolescent label; data?)", "—", "—", "k = 1 (+2 if data received)", "FASTQ -> counts; author data"])
wf.append(["Mouse × Nicotine", "PMID:37864452 (3 v 3; data from author pending)", "PRJNA1533848 (5 v 5; unverified)\nKeady-Turner snRNA (abstract)", "GSE291083 (acute; 6 v 6)\nGSE6388 (acute, juvenile; 6 v 6)\nGSE86828 (APP/PS1; 3 v 3 × 2 ages)\nPMID:40620832 (withdrawal; 5 v 5)", "k = 0", "No verified core dataset"])
wf.append([])
wf.append(["Note: Stat_Tier is a label, not a layer (protocol v5.2 §5). Tier-2 studies stay in A with a 'limited power' label. Strain differs between rat cells (Long-Evans vs F344): compare direction/overlap only."])
wf["A1"].font = Font(bold=True, size=12, color="1F4E6B")
for c in wf[3]:
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
for i, w in enumerate([18, 34, 40, 40, 18, 26], start=1):
    wf.column_dimensions[get_column_letter(i)].width = w
for row in wf.iter_rows(min_row=3, max_row=7):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")

# ---------------------------------------------------------------- 9. README + Change log
counts = {}
for r in range(2, NROW + 1):
    counts[L[r]["Layer"]] = counts.get(L[r]["Layer"], 0) + 1

wr = wb.create_sheet("README_v11", 0)
readme = [
    ["M2a Dataset Inventory — version 11 (2026-10-22)"],
    ["Basis: STZ–Nicotine Master Protocol v5.2 (consistency-reviewed) and Steps-P v1.2. Version 10 is unchanged in the archive."],
    [],
    ["Column", "Allowed values / meaning"],
    ["Layer", "A = core (all 5 fixed conditions + WT + ICV-STZ or repeated nicotine per D-01 (any duration, any age) + hippocampus + analysable data + ≥2 animals/group); B = hippocampus with one non-core feature (genotype e.g. APP/PS1, acute single-day nicotine, withdrawal state, processed matrix only); C = descriptive/gap map (other regions, other molecules, targeted assays, no sample-level data, tier 3); Exclude = condition 1 or 2 fails, or duplicate/linked record; Pending = A or B, awaiting verification of accession/design"],
    ["Eligibility_Status", "Eligible-conditional | Pending (reason) | Descriptive only (C) | Excluded | Linked record"],
    ["Stat_Tier", "1 = ≥ SAP threshold (set in SAP before DE); 2 = ≥2 animals/group but below threshold; 3 = <2 animals or pooled. A label only — does not decide the layer. 'provisional' until SAP is locked."],
    ["Age_status", "Label only — age is NOT an inclusion criterion (D-09, 2026-10-22). Juvenile/Adolescent <8 wk (PND 56) at exposure start; Adult 8 wk to <18 months; Aged ≥18 months; Unknown | To verify | Not assessed. Used for the pre-registered 'adult only' sensitivity analysis."],
    ["Exposure_class", "ICV-STZ | Systemic STZ | Repeated | Repeated-short | Acute | Withdrawal / Repeated + withdrawal | Developmental/parental | Mixture/vapor | In vitro | None. For rows outside A/B/Pending, this field is keyword-derived from the Exposure text and is not verified."],
    ["Molecule", "mRNA | Small RNA | Protein | Protein/other (targeted) | DNA methylation | Chromatin | Microbiome (keyword-derived from Assay)"],
    ["Contact_Log_Ref", "Links to the Contact_Log sheet."],
    [],
    ["Layer counts (198 rows)", "; ".join(f"{k}: {v}" for k, v in sorted(counts.items()))],
    [],
    ["Decisions", "D-01 (2026-10-22): no minimum exposure duration; repeated = administration on more than one day or continuous; single-day = acute (B). D-09 (2026-10-22): age is not an inclusion criterion. Both recorded as labels; sensitivity analyses '≥7 days' and 'adult only' pre-registered (protocol v5.2 §8.1)."],
    ["Caution", "Classification is provisional (M2a). Pending rows depend on verification. No DE result has been seen; all classifications are made before any analysis."],
]
for row in readme:
    wr.append(row)
wr["A1"].font = Font(bold=True, size=13, color="1F4E6B")
for c in wr[4]:
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
wr.column_dimensions["A"].width = 24
wr.column_dimensions["B"].width = 130
for row in wr.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")

wl = wb.create_sheet("Change_Log_v11")
wl.append(["Sheet", "Scope", "Change", "Reason"])
for x in change_log:
    wl.append(list(x))
for c in wl[1]:
    c.font = Font(bold=True, color="FFFFFF")
    c.fill = PatternFill("solid", fgColor="1F4E6B")
for i, w in enumerate([22, 22, 100, 50], start=1):
    wl.column_dimensions[get_column_letter(i)].width = w
for row in wl.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")

wb.save(OUT)
print("saved", OUT)
print("layer counts", counts)
print("filled IDs", len(filled), "pubmed fixes", nfix)
