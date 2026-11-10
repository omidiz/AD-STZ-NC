"""Live author-contact log -> sheet Contact_Log in ND-AD_Inventory_v1.xlsx.
Source of truth: contacts/contact_log.tsv (one row per contact; edit the TSV, then run this script).
Contact_Log_v19 stays as the frozen copy of the v19 log (C-01 to C-12 as of 2026-10-22).
Email texts: contacts/Author_Emails_*.md."""
import os
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OUT = HERE + "../inventory/ND-AD_Inventory_v1.xlsx"
T = pd.read_csv(HERE + "contact_log.tsv", sep="\t", dtype=str).fillna("")
assert T.Contact_ID.is_unique, "duplicate Contact_ID"

wb = load_workbook(OUT)
if "Contact_Log" in wb.sheetnames:
    pos = wb.sheetnames.index("Contact_Log"); del wb["Contact_Log"]
else:
    pos = wb.sheetnames.index("Contact_Log_v19")
ws = wb.create_sheet("Contact_Log", pos)
ws.append(list(T.columns))
for r in T.itertuples(index=False): ws.append(list(r))
fill = {"Answered": "E2F0D9", "Partly answered": "FFF2CC", "Bounced": "F8CBAD"}
for c in ws[1]: c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E6B"); c.alignment = Alignment(wrap_text=True, vertical="top")
sc = list(T.columns).index("Status") + 1
for r in range(2, ws.max_row + 1):
    for c in ws[r]: c.alignment = Alignment(wrap_text=True, vertical="top")
    k = next((k for k in fill if str(ws.cell(r, sc).value).startswith(k)), None)
    if k:
        for c in range(1, 3): ws.cell(r, c).fill = PatternFill("solid", fgColor=fill[k])
for col in ws.columns:
    L = max(len(str(c.value or "")) for c in col)
    ws.column_dimensions[get_column_letter(col[0].column)].width = min(max(10, L * 0.9), 60)
ws.freeze_panes = "B2"; ws.auto_filter.ref = ws.dimensions

rd = wb["README"]
line = ("Contact_Log: live log of author data requests (source contacts/contact_log.tsv, built by contacts/build_contact_log.py; "
        "email texts in contacts/Author_Emails_*.md). Contact_Log_v19 is the frozen v19 copy (C-01 to C-12 as of 2026-10-22).")
old = next((rd.cell(r, 1) for r in range(1, rd.max_row + 1) if str(rd.cell(r, 1).value or "").startswith("Contact_Log: live")), None)
if old is not None: old.value = line
else: rd.append([line])
wb.save(OUT)
print(T.Status.str.split(" —|;|\\.", regex=True).str[0].value_counts().to_string())
