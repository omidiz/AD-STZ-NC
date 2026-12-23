# Known accessions of the rodent inventory (all records seen at Screen 1, any decision) -> known.json. Usage: python3 known_accessions.py OUT.json [GEO_RELATIONS.tsv]
import sys, json, re, glob, pandas as pd
R = "/home/user/ad-stz-nc/"
S = R + "search/2026-10-28_scoping/"
K = {"GSE": set(), "PRJ": set(), "AE": set(), "SRAP": set(), "OTHER": set()}
def add(text):
    for g in re.findall(r"GSE\d+", text): K["GSE"].add(g)
    for g in re.findall(r"PRJ[A-Z]{1,2}\d+", text): K["PRJ"].add(g)
    for g in re.findall(r"E-[A-Z]{4}-\d+", text): K["AE"].add(g)
    for g in re.findall(r"\b[SED]RP\d+", text): K["SRAP"].add(g)
    for g in re.findall(r"\b(?:CRA|CNP|CNX)\d+", text): K["OTHER"].add(g)
for f in glob.glob(S + "*.tsv"):
    t = open(f, encoding="utf-8", errors="replace").read(); add(t)
xl = pd.ExcelFile(R + "inventory/ND-AD_Inventory_v1.xlsx")
for sh in ["Prior_Candidates", "Prior_v19_Rescreen", "New_Candidates", "Rodent_Screening", "NonGEO_Screening", "Screen2_Rodent", "Screen3_Rodent"]:
    df = pd.read_excel(xl, sheet_name=sh, dtype=str).fillna("")
    add(" ".join(df.astype(str).values.ravel()))
rel = sys.argv[2] if len(sys.argv) > 2 else None
if rel:
    for l in open(rel):
        p = l.rstrip("\n").split("\t")
        if len(p) == 3 and p[1] == "BioProject": K["PRJ"].add(p[2])
json.dump({k: sorted(v) for k, v in K.items()}, open(sys.argv[1], "w"))
print({k: len(v) for k, v in K.items()})
