# Routine Screen 3 fields for group 3 records (paper, what was read, design, units, files, RNA quality mention, funding, COI, tobacco),
# written to REPO/search/screen3/g3_auto.tsv. Manual decisions in s3_g3_*.py override any field.
import csv, json, os, re, sys
import xml.etree.ElementTree as ET
import pandas as pd
SP, REPO = sys.argv[1], sys.argv[2]
C = os.path.join(SP, "s3cache"); P = os.path.join(C, "papers")
links = json.load(open(os.path.join(C, "g3", "links.json")))
chosen = json.load(open(os.path.join(C, "g3", "chosen.json"))) if os.path.exists(os.path.join(C, "g3", "chosen.json")) else {}
F = os.path.join(REPO, "inventory/ND-AD_Inventory_v1.xlsx")
c2 = pd.read_excel(F, sheet_name="Screen2_Cells", dtype=str).fillna("")
r2 = pd.read_excel(F, sheet_name="Screen2_Rodent", dtype=str).fillna("")
gs = pd.read_csv(os.path.join(REPO, "search/screen2/geo_samples.tsv.gz"), sep="\t", dtype=str).fillna("")
ser = pd.read_csv(os.path.join(REPO, "search/screen2/geo_series.tsv"), sep="\t", dtype=str).fillna("")
ids = [r["Record_ID"] for r in csv.DictReader(open(os.path.join(C, "g3_ids.tsv")), delimiter="\t")]
TOB = re.compile(r"tobacco|Philip Morris|Altria|Reynolds|British American Tobacco|Japan Tobacco|Imperial Brands|Swedish Match", re.I)
def txt(e): return re.sub(r"\s+", " ", "".join(e.itertext())).strip() if e is not None else ""
rows = []
for rid in ids:
    L = links.get(rid, {}); acc = L.get("acc", rid)
    pms = list(L.get("pmid_geo", [])) or chosen.get(rid, [])
    papers, src, fund, coi, tob, rinq = [], "Repository metadata only (no paper found)", [], [], [], ""
    for pm in pms[:3]:
        f = os.path.join(P, f"pm_{pm}.xml")
        if not (os.path.exists(f) and os.path.getsize(f)): papers.append(f"PMID {pm}"); continue
        a = ET.parse(f).getroot().find(".//PubmedArticle")
        if a is None: papers.append(f"PMID {pm}"); continue
        papers.append(f"PMID {pm} ({a.findtext('.//ISOAbbreviation')} {a.findtext('.//PubDate/Year') or (a.findtext('.//PubDate/MedlineDate') or '')[:4]})")
        ag = sorted(set(x.findtext("Agency") or "" for x in a.iter("Grant")) - {""})
        if ag: fund.append("; ".join(ag)[:160])
        cs = txt(a.find(".//CoiStatement"))
        if cs: coi.append(cs[:160])
        affs = " ".join(txt(x) for x in a.iter("Affiliation"))
        if TOB.search(affs): tob.append(f"affiliation (PMID {pm})")
        ft = os.path.join(P, f"ft_{pm}.xml")
        if os.path.exists(ft) and os.path.getsize(ft) > 2000 and b"<body" in open(ft, "rb").read():
            src = "Full text (Europe PMC / PMC)"
            r = ET.parse(ft).getroot()
            fg = " ".join(txt(x) for x in r.iter("funding-group")) or " ".join(txt(s)[:300] for s in r.iter("sec") if re.search(r"fund", txt(s.find("title")), re.I))
            if fg and not ag: fund.append(fg[:160])
            if TOB.search(fg + " ".join(txt(x) for x in r.iter("aff"))): tob.append(f"funding/affiliation (PMID {pm})")
            body = txt(r.find(".//body"))
            if re.search(r"\bRIN\b|RNA integrity number", body): rinq = "RIN reported"
            if not cs:
                c_ = [txt(x)[:160] for x in r.iter("fn") if re.search(r"COI|conflict|competing", (x.get("fn-type") or "") + txt(x)[:80], re.I)]
                if c_: coi.append(c_[0])
        elif src.startswith("Repository"):
            src = "PubMed abstract + repository metadata"
    units = "; ".join(f"{y.Tissue_code} {y.n_control} v {y.n_case}" for _, y in c2[c2.Record_ID == rid].iterrows())
    if acc.startswith("GSE"):
        s = gs[gs.GSE == acc]; t = s.type.value_counts().to_dict()
        sr = ser[ser.GSE == acc]; sup = sr.suppl.iloc[0] if len(sr) else ""
        parts = []
        if t.get("SRA"): parts.append("FASTQ (SRA)")
        if t.get("RNA"):
            ext = " ".join(s.suppl.tolist()) + " " + sup
            parts.append("array raw files" if re.search(r"CEL|\.txt|RAW\.tar|non-normalized", ext, re.I) else "array series matrix")
        if re.search(r"count", sup, re.I): parts.append("counts (GEO)")
        elif re.search(r"FPKM|TPM|RPKM|normali", sup, re.I): parts.append("processed FPKM/TPM/normalised table (GEO)")
        files = " + ".join(parts) or "GEO series matrix"
        design = (L.get("soft", {}).get("design", "") or (sr.design.iloc[0] if len(sr) else ""))[:260]
    else:
        files = {"PRJNA": "FASTQ (SRA)", "PRJEB": "FASTQ (ENA)", "PRJDB": "FASTQ (DDBJ)", "PRJCA": "FASTQ (GSA)", "CRA": "FASTQ (GSA)",
                 "CNP": "FASTQ (CNGB)", "E-MTAB": "ArrayExpress raw files"}.get(re.match(r"^[A-Z]+(?:-MTAB)?", acc).group(0), "Repository files")
        design = r2.loc[r2.Record_ID == rid, "Screen2_note"].iloc[0][:200]
    rows.append({"Record_ID": rid, "paper": "; ".join(papers) or "None found", "source": src, "design": design, "units": units, "files": files,
                 "quality": rinq or "Not reported", "funding": " | ".join(fund)[:200] or "Not captured", "coi": " | ".join(coi)[:200] or "Not captured",
                 "tobacco": ("Y: " + "; ".join(tob)) if tob else "N"})
pd.DataFrame(rows).to_csv(os.path.join(REPO, "search/screen3/g3_auto.tsv"), sep="\t", index=False)
print(len(rows), "rows;", sum(r["source"].startswith("Full") for r in rows), "full text;", sum(r["paper"] == "None found" for r in rows), "no paper;",
      sum(r["tobacco"] != "N" for r in rows), "tobacco")
