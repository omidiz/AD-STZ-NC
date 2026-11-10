import openpyxl, collections
from openpyxl.styles import Alignment, PatternFill

UF = "/root/.claude/uploads/0f189cc7-07bc-5679-bf1b-7840d0352f87/6119b1c5-M2a_Dataset_Inventory.xlsx"
OF = "/home/user/M2a_Dataset_Inventory_17.xlsx"
NF = "/home/user/M2a_Dataset_Inventory_18.xlsx"
TODAY = "2026-10-22"
FILL = {"A": "D9EAD3", "B": "FFF2CC", "C": "EDEDED", "Exclude": "F4CCCC", "Pending": "CFE2F3"}
WR = Alignment(wrap_text=True, vertical="top")

u = openpyxl.load_workbook(UF, data_only=True)
wb = openpyxl.load_workbook(OF)
cl = wb["Change_Log"]

def S(v): return "" if v is None else str(v).strip()

# ---------- Candidate_Datasets: apply the researcher's edits ----------
cd = wb["Candidate_Datasets"]; ucd = u["Candidate_Datasets"]
H = {c.value: i + 1 for i, c in enumerate(cd[1])}
uh = [c.value for c in ucd[1]]
orow = {}
for r in range(2, cd.max_row + 1):
    k = S(cd.cell(r, 1).value)
    if k: orow.setdefault(k, r)
changed = []
for vals in ucd.iter_rows(min_row=2, values_only=True):
    k = S(vals[0])
    if not k or k not in orow: continue
    r = orow[k]; d = dict(zip(uh, vals)); touched = False
    for col, v in d.items():
        if col in ("Contact_Log_Ref",):   # researcher's file predates Contact_Log C-01..C-08
            continue
        if col == "Last_Updated":
            continue
        if S(v) != S(cd.cell(r, H[col]).value) and S(v) != "":
            cd.cell(r, H[col]).value = v; touched = True
    if touched:
        cd.cell(r, H["Last_Updated"]).value = TODAY; changed.append(k)

def setrow(k, **kw):
    r = orow[k]
    for col, v in kw.items():
        col = col.replace("__", " ")
        if col.endswith("_append"):
            col = col[:-7]; old = S(cd.cell(r, H[col]).value)
            v = (old + "\n\n" if old else "") + v
        cd.cell(r, H[col]).value = v
    cd.cell(r, H["Last_Updated"]).value = TODAY

# ---------- v18 verification: PMID:39545064 ----------
setrow("PMID:39545064",
    Layer="A",
    Eligibility_Status="Eligible-conditional (A): injection ambiguity traced to copied source Methods; author confirmation requested (C-04); SAP to pre-specify a sensitivity analysis without this study",
    Verification_Status="Full text (Europe PMC PMC11560463) + source Methods of Moreira-Silva 2018 (PMID 30333717, PMC6176656) + Table S4 column sums checked (v18, 2026-10-22)",
    Reason="Hippocampal ICV-STZ (buffer + STZ) vs sham (buffer + buffer), 4 v 4, public sample-level count matrix. The 'citrate buffer or AEA' sentence is copied almost verbatim from Moreira-Silva 2018, whose design was a 2x2 factorial (vehicle/AEA x vehicle/STZ). Ren et al. define only Sham, Model, DPN and CPGB groups (16 rats each), report no AEA arm or AEA result, and use AEA only in that sentence. CPGB arm excluded from the contrast.",
    Matrix_type="Public gene x sample integer matrix (Table S4: 20,057 genes x 12). Column sums 9.6-12.8 M and unequal; 2,300-2,800 zeros/sample -> unnormalised gene-level read counts (not FPKM/TPM/CPM). Counting pipeline not stated.",
    Audit_Notes_append="CURRENT v18 VERIFICATION (2026-10-22; supersedes the HOLD above): (1) The ICV paragraph of Ren et al. says 'Following a previous study (Moreira-Silva et al., 2018)'. Moreira-Silva 2018 (Front Neurosci 12:653; PMID 30333717) states: 'the first one was citrate (vehicle) or AEA (100 ng), followed by another injection of vehicle or STZ (2 mg/kg) 5 min later' - the source of the ambiguous sentence; there the 'or' reflects four groups (Veh/Veh, Veh/STZ, AEA/Veh, AEA/STZ). (2) Ren et al. list only Sham, Model, DPN and CPGB L/M/H groups (16 rats each); AEA appears nowhere else in the article (Methods, Results, figures, glossary only). The only interpretation consistent with the paper is Sham = buffer/buffer and Model = buffer/STZ. Residual risk is a copy-editing error, not an unequal co-treatment; ask the author to confirm (C-04) and pre-specify a leave-out sensitivity analysis. (3) Table S4 column sums 9.6-12.8 M with unequal totals and many zeros -> raw gene-level counts, usable for count-based DE after QC. Sham vs Model shows a strong expected neuroinflammatory signal (e.g. Cd74 16-27 vs 111-470 counts) - noted for QC only, not as a result. Sources: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11560463/fullTextXML ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6176656/")

# ---------- v18 verification: PRJNA910147 ----------
setrow("PRJNA910147",
    Layer="C",
    Tissue="Brain; read-level markers show mixed regions (cerebellum in C2, C3, N2; striatum in C1; brainstem in N3) - not isolated hippocampus",
    Eligibility_Status="Descriptive only (C): RNA is not isolated hippocampus (read-level marker check, v18)",
    Verification_Status_append="v18 (2026-10-22): first ~310-330k reads of each run (ENA FASTQ, first 40 MB) screened with 29 region-marker k-mer sets against a hippocampal reference (GSE137782 SRR10153140) and a whole-brain reference (GSE115188 SRR7244518).",
    Reason="Not hippocampal tissue: cerebellar granule-cell marker Gabra6 is 173-271 per million reads in C2/C3 (27 in N2; 36 in the whole-brain reference; 0 in the hippocampal reference), with matching Cbln1/Car8; C1 carries a striatal signature (Gpr88 81, Ppp1r1b 185 vs 0/19 in hippocampus); N3 carries brainstem markers (Th 51, Tph2 76). Regional composition also differs between samples. Fails condition 4 (hippocampus) -> C.",
    Secondary_Use="Brain-level nicotine context only; sample-to-sample regional heterogeneity is a confounder - do not use for gene-level cross-checks without adjustment.",
    Audit_Notes_append="CURRENT v18 VERIFICATION (2026-10-22; supersedes 'Pending for RNA anatomy'): read-level marker check (CPM, 25-mer exact matches, partial FASTQ). HIP reference: Prox1 78, Zbtb20 708, Gabra6 0, Cbln1 0, Gpr88 0. PRJNA910147: Gabra6 C1 0 / C2 173 / C3 271 / N1 0 / N2 27 / N3 0; Car8 19 / 470 / 871 / 19 / 139 / 39 (HIP ref 24); Gpr88 81 / 6 / 3 / 22 / 9 / 9; Th 0 / 6 / 13 / 0 / 18 / 51; Tph2 0 / 9 / 0 / 0 / 15 / 76; Prox1 6-43 (HIP ref 78). Isolated hippocampus would show no Gabra6 and no Th/Tph2. The libraries are whole-brain or variably dissected brain pieces. Author e-mail C-08 stays open; if the author reports hippocampus, the marker evidence must be reconciled before any change.")

# ---------- v18: PMID:19460297 age label ----------
setrow("PMID:19460297",
    Age_status_append="v18: the stated 250-300 g body weight fits young-adult female SD rats, not 22-month-old rats; treat '22-month' as a probable typographical error (label: Unknown/likely adult).",
    Audit_Notes_append="v18 note (2026-10-22): mouse dopaminergic-library cDNA clones were hybridised with rat RNA (cross-species; restricts mappable genes). Balanced dye-swap design: each control RNA paired with one nicotine RNA, so the per-region data unit is 5 paired log-ratios, not 10 independent intensities - the SAP must use a paired/one-sample model if data are recovered. Matrix not in GEO (author/contributor queries V18-04); obtain from the author (Ming D. Li, senior author).")

# ---------- layer fills ----------
lc = collections.Counter()
for r in range(2, cd.max_row + 1):
    if not S(cd.cell(r, 1).value): continue
    L = S(cd.cell(r, H["Layer"]).value); lc[L] += 1
    if L in FILL: cd.cell(r, H["Layer"]).fill = PatternFill("solid", fgColor=FILL[L])
    for c in range(1, cd.max_column + 1): cd.cell(r, c).alignment = WR
nrec = sum(lc.values())

# ---------- Search_Log ----------
sl = wb["Search_Log"]; have = {S(sl.cell(r, 1).value) for r in range(2, sl.max_row + 1)}
for vals in u["Search_Log"].iter_rows(min_row=2, values_only=True):
    if S(vals[0]) and S(vals[0]) not in have:
        sl.append(list(vals[:8]) + [("Researcher targeted check (known-record follow-up; not PRISMA yield). " + S(vals[8])).strip()])
for row in [
    ["V18-01", TODAY, "Europe PMC full text (fullTextXML)", "PMC11560463 ; PMC6176656", "Methods tracing for PMID39545064 injection wording", 2, "PMID:39545064", 0, "ICV sentence copied from Moreira-Silva 2018 (PMID 30333717) 2x2 AEA/STZ design; Ren et al. have no AEA group. Known-record follow-up."],
    ["V18-02", TODAY, "Europe PMC supplementaryFiles", "PMC11560463/supplementaryFiles (Table4.XLSX, Table3.DOCX)", "Matrix unit check", "12 columns", "PMID:39545064", 0, "Column sums 9.6-12.8 M, unequal, many zeros -> raw gene-level counts. Raw reads 69-93 M per sample (Table S3)."],
    ["V18-03", TODAY, "ENA read_run filereport + partial FASTQ", "PRJNA910147 (SRR22576528-33); refs SRR10153140 (GSE137782 HIP), SRR7244518 (GSE115188 whole brain)", "First 40 MB of each FASTQ (~310-330k reads); 29 marker genes (RefSeq mRNA), exact 25-mers", 8, "PRJNA910147", 0, "Cerebellar/striatal/brainstem markers present in PRJNA910147 libraries -> not isolated hippocampus. Data-level check, not a new search."],
    ["V18-04", TODAY, "NCBI GEO DataSets (E-utilities)", "PNU-282987 AND hippocampus | nicotine AND minipump AND rat AND (hippocampus OR \"anterior hippocampus\") | Li MD[Contributor] AND nicotine | nicotine AND dopaminergic AND cDNA array | Fryxell[Contributor] OR Polesskaya[Contributor] | Waring JF[Contributor]", "gds", "0 | 0 | 3 | 3 | 10 | 9", "PMID:18164502; PMID:19460297; PMID:17234382; PMID:16814262", 0, "All hits unrelated (human GWAS GSE148812/GSE148375, human NAc GSE20568, HS-rat genetics GSE173136-41/GSE330152, drug-toxicology GSE39525/39850/39875 etc.). Legacy matrices are not in GEO; author contact needed."],
    ["V18-05", TODAY, "NCBI BioC (PMC OA)", "PMC2783500/unicode", "Age/weight and dye-swap design check", 1, "PMID:19460297", 0, "'Twenty-two-month-old' vs 250-300 g female SD (young-adult weight). Paired dye-swap: 5 control-nicotine pairs per region."],
]:
    sl.append(row)
for rr in sl.iter_rows(min_row=2):
    for c in rr: c.alignment = WR

# ---------- M2a_PubMed_89: take researcher's text/links ----------
pm = wb["M2a_PubMed_89"]; upm = u["M2a_PubMed_89"]
for r in range(1, upm.max_row + 1):
    for c in range(1, upm.max_column + 1):
        v = upm.cell(r, c).value
        if S(v) != S(pm.cell(r, c).value) and S(v) != "": pm.cell(r, c).value = v
# sync Inventory_Layer for the two v18 changes
ph = {S(c.value): i + 1 for i, c in enumerate(pm[1])}
for r in range(2, pm.max_row + 1):
    row_txt = " ".join(S(pm.cell(r, c).value) for c in range(1, pm.max_column + 1))
    if "39545064" in row_txt and "Inventory_Layer" in ph: pm.cell(r, ph["Inventory_Layer"]).value = "A"

# ---------- Feasibility_Matrix ----------
fm = wb["Feasibility_Matrix"]
fm["A1"] = "Hippocampal 4-cell matrix - v18, 2026-10-22 (researcher re-review merged with v15-v17 + v18 checks); design scope is separate from analysis readiness"
fm["E3"] = "Public core data leads (provisional, before QC)"
fm["B4"] = "GSE281803 (3 v 3; tier 2)\nPMID:39545064 (4 v 4; public raw-count matrix S4; AEA wording traced to copied source Methods - author confirmation requested)\nPMID:35741643 (3 v 3; adolescent label; data on request)"
fm["C4"] = "PMID:41139043 (actual RNA design/data and corrigendum text unverified)"
fm["D4"] = "-"
fm["E4"] = "2 public leads (GSE281803; PMID:39545064 S4); +1 if PMID:35741643 data obtained; QC pending"
fm["F4"] = "Author confirmation of injections (PMID:39545064); PMID:41139043 full text; data provenance"
fm["C5"] = "-"; fm["D5"] = "GSE137782:MAVSKO (MAVS-KO background; 6 v 8)"
fm["E5"] = "1 public lead (GSE137782); QC pending"
fm["B6"] = u["Feasibility_Matrix"]["B6"].value
fm["C6"] = u["Feasibility_Matrix"]["C6"].value
fm["D6"] = "GSE47474:HIV1Tg (HIV-1Tg background; 12 v 12)\n" + S(u["Feasibility_Matrix"]["D6"].value)
fm["E6"] = u["Feasibility_Matrix"]["E6"].value
fm["F6"] = "FASTQ processing; author matrices (PMID:19460297 - paired dye-swap ratios; PMID:18164502); legacy probe annotation; cohort overlap"
fm["C7"] = "Keady-Turner HIP snRNA (thesis: work ongoing; counts/animal N/vapor control unavailable)"
fm["D7"] = u["Feasibility_Matrix"]["D7"].value
fm["E7"] = u["Feasibility_Matrix"]["E7"].value
fm["F7"] = "FASTQ processing; regimen/sample mapping"
fm["A9"] = S(u["Feasibility_Matrix"]["A9"].value) + " v18: PRJNA910147 moved to C (read-level markers show mixed brain regions, not hippocampus)."
for rr in fm.iter_rows():
    for c in rr: c.alignment = WR

# ---------- Contact_Log note on C-08 ----------
ct = wb["Contact_Log"]; chh = {S(c.value): i + 1 for i, c in enumerate(ct[1])}
ncol = chh.get("Notes") or ct.max_column
for r in range(2, ct.max_row + 1):
    if S(ct.cell(r, 1).value) == "C-08":
        ct.cell(r, ncol).value = S(ct.cell(r, ncol).value) + " | v18: read-level marker check shows mixed brain regions (cerebellum/striatum/brainstem) -> C. If the author says 'hippocampus', reconcile with this evidence before changing the layer."
        ct.cell(r, ncol).alignment = WR

# ---------- README ----------
rd = wb["README"]; urd = [tuple(r) for r in u["README"].iter_rows(values_only=True)]
udef = {S(r[0]): r[1] for r in urd if r[0]}
rows = [
    ("M2a/M2b Dataset Inventory - version 18 (2026-10-22)", None),
    ("Basis: STZ-Nicotine Master Protocol v5.2 and Steps-P v1.2. v18 merges the researcher's re-reviewed file (their v15/v16 branch) with v15-v17 of this file (two new B strata, Secondary_Use, Contact_Log C-01..C-08, M2a search log) and adds v18 verification. Version 10 is unchanged in the archive.", None),
    (None, None),
    ("Column", "Allowed values / meaning"),
]
for k in ("Layer", "Eligibility_Status", "Stat_Tier", "Age_status", "Exposure_class", "Molecule", "Contact_Log_Ref"):
    rows.append((k, udef.get(k)))
rows.append(("Secondary_Use", "Explicit secondary role for C/Exclude rows: D-05 comparator candidates (systemic STZ, Abeta models), protein-level triangulation, gene-level cross-checks, small-RNA layer - so that non-core data are used, not lost."))
rows += [(None, None),
    (f"Layer counts ({nrec} records)", "; ".join(f"{k}: {lc[k]}" for k in ("A", "B", "C", "Exclude", "Pending"))),
    (None, None),
    ("Decisions", "D-01 (2026-10-22): no minimum duration; repeated = more than one day or continuous administration; single-day exposure = acute (B); documented withdrawal = B. A 24 h post-dose interval alone is not proof of withdrawal. D-09 (2026-10-22): age is not an entry condition for any layer (label only). D-07 is still OPEN in protocol v5.2 and must be dated before DE. Working rule used in this inventory (not yet a registered decision): no record is rejected solely on a numerical gene count; intentionally targeted panels stay C for target-level support; broad legacy arrays are judged by annotation/QC and the actual testable universe. Sensitivity analyses '>=7 days' and 'adult only' remain as recorded in protocol v5.2."),
    ("Caution", "Current decisions are in Layer/Eligibility_Status/Reason; preliminary labels are historical. Dated CURRENT/v18 notes supersede older wording. Pending is not an eligibility decision; failed searches do not prove data absence. No DE result has been seen."),
    (None, None),
    ("Records re-reviewed (researcher v16 + v18)", "Outcome as of 2026-10-22"),
    ("PMID:39545064", "v18: Pending -> A (Eligible-conditional). 'Buffer or AEA' sentence traced to Moreira-Silva 2018 2x2 design; Ren et al. have only Sham/Model/DPN/CPGB groups. Table S4 = raw counts (unequal column sums 9.6-12.8 M). Author confirmation requested; leave-out sensitivity analysis to be pre-specified in SAP."),
    ("PRJNA910147", "v18: Pending -> C. Read-level markers: cerebellum (Gabra6/Car8/Cbln1) in C2, C3, N2; striatum in C1; brainstem in N3. Not isolated hippocampus."),
    ("PMID:19460297", "A biological design (5+5 HIP, 7 d minipump). Matrix not public (GEO author/contributor queries negative) -> author request. Paired dye-swap ratios; cross-species mouse cDNA array; '22-month' age conflicts with 250-300 g weight."),
    ("PMID:18164502", "A design (3 d i.p., 3 rats/arm); matrix not in GEO -> author request."),
    ("PMID:17234382", "Pending: array N/pooling and matrix not recoverable from public sources -> author (K. Fryxell, GMU)."),
    ("PMID:16814262", "Pending: whether HIP was on discovery arrays needs full Methods -> author/full text."),
    ("PMID:41139043", "Pending: RNA tissue/arms/N and corrigendum text need full text (not open access)."),
    ("Keady-Turner HIP snRNA", "Pending: thesis says HIP work ongoing; no public data -> wait/author."),
    ("Analysis gate", "Only records with verified design AND obtainable sample-level data enter M3. Age/duration/gene-count restrictions were not reintroduced."),
]
rd.delete_rows(1, rd.max_row)
for r in rows: rd.append(list(r))
for rr in rd.iter_rows():
    for c in rr: c.alignment = WR

# ---------- Change_Log ----------
ucl = [tuple(r) for r in u["Change_Log"].iter_rows(values_only=True)]
start = [i for i, r in enumerate(ucl) if S(r[1]) == "S-18 + SYS-*"][0] + 1
cl.append(["- Researcher's re-review branch (their v15/v16, 2026-10-22), merged in v18 -", None, None, None])
for r in ucl[start:]:
    cl.append([("[researcher] " + S(r[0])) if r[0] and not S(r[0]).startswith("-") and not S(r[0]).startswith("—") else r[0], r[1], r[2], r[3]])
cl.append(["- v18 (2026-10-22; merge + verification) -", None, None, None])
cl.append(["Candidate_Datasets", f"{len(changed)} rows", "Researcher's edits applied to: " + ", ".join(changed) + ". Kept from v15-v17: Contact_Log_Ref links (researcher file predates C-01..C-08), Secondary_Use column, GSE137782:MAVSKO and GSE47474:HIV1Tg rows.", "Researcher's re-reviewed file"])
cl.append(["Candidate_Datasets", "PMID:39545064", "Pending -> A (Eligible-conditional): injection wording traced to copied Moreira-Silva 2018 Methods; no AEA group in Ren et al.; Table S4 confirmed as raw counts.", "V18-01, V18-02"])
cl.append(["Candidate_Datasets", "PRJNA910147", "Pending -> C: read-level marker check shows cerebellar/striatal/brainstem RNA, not isolated hippocampus.", "V18-03"])
cl.append(["Candidate_Datasets", "PMID:19460297", "Age label note (weight vs '22-month'), paired dye-swap/cross-species notes; legacy matrices not in GEO.", "V18-04, V18-05"])
cl.append(["README; Feasibility_Matrix; M2a_PubMed_89; Search_Log; Contact_Log", "Synchronised", "README rebuilt from researcher's rule text; D-07 wording kept OPEN per protocol v5.2 (working rule recorded separately). Feasibility: Rat x ICV-STZ now 2 public leads. Search_Log: PEND-01..12 (researcher) + V18-01..05. C-08 note added.", "Merge"])
for rr in cl.iter_rows():
    for c in rr: c.alignment = WR

wb.save(NF)
print("changed:", len(changed), changed)
print("records", nrec, dict(lc))
