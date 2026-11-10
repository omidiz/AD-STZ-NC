# Compact Screen 3 fact sheets for group 3 records: Screen 2 cells, repository labels, files, linked paper sentences, automatic checks.
# Usage: python3 -I g3_sheet.py SCRATCH REPO BATCH_START BATCH_END > sheet.txt
import csv, json, os, re, sys, gzip
import xml.etree.ElementTree as ET
SP, REPO, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
C = os.path.join(SP, "s3cache"); P = os.path.join(C, "papers")
links = json.load(open(os.path.join(C, "g3", "links.json")))
chosen = json.load(open(os.path.join(C, "g3", "chosen.json"))) if os.path.exists(os.path.join(C, "g3", "chosen.json")) else {}
import pandas as pd
F = os.path.join(REPO, "inventory/ND-AD_Inventory_v1.xlsx")
r2 = pd.read_excel(F, sheet_name="Screen2_Rodent", dtype=str).fillna("")
c2 = pd.read_excel(F, sheet_name="Screen2_Cells", dtype=str).fillna("")
gs = pd.read_csv(os.path.join(REPO, "search/screen2/geo_samples.tsv.gz"), sep="\t", dtype=str).fillna("")
ser = pd.read_csv(os.path.join(REPO, "search/screen2/geo_series.tsv"), sep="\t", dtype=str).fillna("")
ng = pd.read_csv(os.path.join(REPO, "search/screen2/nongeo_samples.tsv.gz"), sep="\t", dtype=str).fillna("")
ids = [r["Record_ID"] for r in csv.DictReader(open(os.path.join(C, "g3_ids.tsv")), delimiter="\t")][a:b]
REG = [("HIP", r"hippocamp|dentate|\bCA1\b|\bCA3\b"), ("CTX", r"cortex|cortices|cortical"), ("PFC", r"prefrontal"), ("FCX", r"frontal"),
       ("WB", r"whole brain|hemisphere|hemibrain|hemi-brain|half brain|entire brain|forebrain"), ("CB", r"cerebell"), ("STR", r"striat"),
       ("ENT", r"entorhinal"), ("THAL", r"thalam"), ("HYP", r"hypothalam"), ("BS", r"brain ?stem"), ("CP", r"choroid"), ("RET", r"retina"), ("SC", r"spinal")]
IND = re.compile(r"Pfizer|Janssen|Lundbeck|Roche|Genentech|Novartis|AbbVie|Abbott|Biogen|Eli Lilly|Lilly Research|Merck|GlaxoSmithKline|GSK|Takeda|Sanofi|"
                 r"AstraZeneca|Boehringer|Bayer|Amgen|Eisai|Alector|Denali|Regeneron|Novo Nordisk|Astellas|Daiichi|Otsuka|Servier|Ipsen|UCB\b|Teva|Bristol|BMS\b|Calico", re.I)
TOB = re.compile(r"tobacco|Philip Morris|Altria|Reynolds|British American Tobacco|Japan Tobacco|Imperial Brands|Swedish Match", re.I)
def txt(e): return re.sub(r"\s+", " ", "".join(e.itertext())).strip() if e is not None else ""
def paper(pmid):
    out = []
    pm = os.path.join(P, f"pm_{pmid}.xml")
    if not (os.path.exists(pm) and os.path.getsize(pm)): return [f"  paper {pmid}: not fetched"], set(), ""
    a_ = ET.parse(pm).getroot().find(".//PubmedArticle")
    if a_ is None: return [f"  paper {pmid}: no record"], set(), ""
    head = f"  PMID {pmid} | {a_.findtext('.//ISOAbbreviation')} {a_.findtext('.//PubDate/Year') or ''} | {txt(a_.find('.//ArticleTitle'))[:110]}"
    affs = " ".join(txt(x) for x in a_.iter("Affiliation")); grants = " ".join(txt(x) for x in a_.iter("Grant")); coi = txt(a_.find(".//CoiStatement"))
    flags = []
    if TOB.search(affs + grants + coi): flags.append("TOBACCO?")
    if IND.search(affs + grants): flags.append("INDUSTRY?:" + ",".join(sorted(set(m.group(0) for m in IND.finditer(affs + grants))))[:60])
    ft = os.path.join(P, f"ft_{pmid}.xml"); regs = set(); body_txt = ""
    if os.path.exists(ft) and os.path.getsize(ft) > 2000 and b"<body" in open(ft, "rb").read():
        r = ET.parse(ft).getroot(); body = r.find(".//body"); sents = []
        for sec in body.iter("sec"):
            for p_ in sec.findall("p"): sents += re.split(r"(?<=[.;])\s+(?=[A-Z(])", txt(p_))
        fund = " ".join(txt(x) for x in r.iter("funding-group")) + " ".join(txt(x) for x in r.iter("ack"))
        if TOB.search(fund + " ".join(txt(x) for x in r.iter("aff"))) and "TOBACCO?" not in flags: flags.append("TOBACCO?")
        m_ = IND.findall(fund)
        if m_ and not any(f.startswith("INDUSTRY") for f in flags): flags.append("INDUSTRY?(funding):" + ",".join(sorted(set(m_)))[:50])
        rna = [s for s in sents if re.search(r"RNA", s) and re.search(r"extract|isolat|sequenc|RNA-?seq|microarray|librar", s, re.I)]
        rna_reg = [s for s in rna if any(re.search(rx, s, re.I) for _, rx in REG)][:2]
        for s in rna_reg:
            for code, rx in REG:
                if re.search(rx, s, re.I): regs.add(code)
        ctrl = [s for s in sents if re.search(r"littermate|non-?transgenic|wild[- ]type|\bWT\b|purchased|Jackson|background", s)][:2]
        agesex = [s for s in sents if re.search(r"(months?|weeks?)[- ](of age|old)|month-old|\bmale|\bfemale", s)][:1]
        out += [head + " | full text " + (" ".join(flags))]
        out += ["    RNA: " + " || ".join(x[:260] for x in rna_reg)] if rna_reg else ["    RNA: (no region sentence)" + (" || " + rna[0][:200] if rna else "")]
        out += ["    CTRL: " + " || ".join(x[:200] for x in ctrl)] if ctrl else []
        out += ["    AGE/SEX: " + agesex[0][:180]] if agesex else []
        out += ["    COI: " + coi[:120]] if coi else []
        lit = any(re.search(r"littermate", s, re.I) for s in sents)
        out += [f"    littermate mentioned: {'yes' if lit else 'no'}"]
    else:
        ab = " ".join(txt(x) for x in a_.iter("AbstractText"))
        out += [head + " | abstract only " + " ".join(flags), "    ABS: " + ab[:420]]
        for code, rx in REG:
            if re.search(rx, ab, re.I): regs.add(code)
    return out, regs, " ".join(flags)
for rid in ids:
    x = r2[r2.Record_ID == rid].iloc[0]; L = links.get(rid, {})
    cc = c2[c2.Record_ID == rid]
    print(f"### {x.Cand_ID} {rid} | {x.Screen2_decision[:9]} | {x['Role (record)'][:9]} | {x.Species[:30]} | {x.Screen2_batch}")
    tis = set()
    for _, y in cc.iterrows():
        tis.add(y.Tissue_code.split("-")[0])
        print(f"  S2: {y.Cell_role[:9]} {y.Tissue_code} {y.Class}: {y['Model / regimen'][:45]} | {y.Control[:28]} {y.n_control}v{y.n_case} | {y.Details[:100]}")
    if x.Screen2_note: print("  S2 note:", x.Screen2_note[:170])
    acc = L.get("acc", rid)
    if acc.startswith("GSE"):
        s = gs[gs.GSE == acc]; so = L.get("soft", {})
        tl = s.char.str.extract(r"(?:tissue|region|brain region|organ|cell type)[^:]*: ([^|]+)", flags=re.I)[0].str.strip().value_counts().head(3).to_dict()
        src = s.source.str.slice(0, 40).value_counts().head(2).to_dict()
        types = s.type.value_counts().to_dict(); sr = ser[ser.GSE == acc]
        print(f"  GEO: {so.get('title','')[:90]} | {so.get('submitted','')} | {so.get('institute','')[:50]} | contrib {', '.join(so.get('contrib', [])[:3])[:60]}")
        print(f"  GEO tissue {tl} | source {src} | types {types} | suppl {(sr.suppl.iloc[0] if len(sr) else '')[:110]}")
    else:
        s = ng[ng.record == acc]
        att = s["attrs"].str.extract(r"tissue: ([^|]+)")[0].str.strip().value_counts().head(3).to_dict() if len(s) else {}
        print(f"  REPO {acc}: {len(s)} samples; tissue {att}; e.g. {(s['attrs'].iloc[0][:120] if len(s) else '')}")
    pm = list(L.get("pmid_geo", [])) or chosen.get(rid, [])
    regs_all = set()
    if pm:
        for p_ in pm[:2]:
            lines, regs, fl = paper(p_); regs_all |= regs
            for l in lines: print(l)
    else:
        hits = L.get("search", [])
        print("  PAPER: none linked" + (f"; search hits: " + " || ".join(f"{h[0]} {h[2]} {h[3][:40]} {h[4][:60]}" for h in hits[:3]) if hits else ""))
    if regs_all and tis and not (tis & regs_all) and not ("WB" in tis and regs_all <= {"WB", "CTX", "HIP"} and "WB" in regs_all):
        print(f"  !! CHECK tissue: cells {sorted(tis)} vs paper RNA {sorted(regs_all)}")
    print()
