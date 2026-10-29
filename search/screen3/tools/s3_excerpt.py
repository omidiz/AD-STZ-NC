# Build compact per-paper excerpts (design, regimen, timing, n, RNA, funding, COI, affiliations) from cached JATS / PubMed XML / HTML.
import json, os, re, sys, html as H
import xml.etree.ElementTree as ET
C = sys.argv[1]; P = os.path.join(C, "papers"); OUT = os.path.join(C, "excerpts"); os.makedirs(OUT, exist_ok=True)
KEY = re.compile(r"nicotin|mg/kg|µg/m|ug/m|mg/l|minipump|osmotic|drinking water|vapou?r|e-cig|smok|self-administ|place preference|CPP|withdraw|mecamylamine|saline|vehicle|"
                 r"sacrific|euthan|decapitat|killed|dissect|punch|harvest|collected|RNA|RIN\b|librar|sequenc|microarray|array|pool|n ?= ?\d|per group|"
                 r"male|female|weeks? old|week-old|postnatal|PND|age|strain|C57|DBA|Sprague|Wistar|Long[- ]Evans|F344|Fischer|purchased|batch|cohort|tobacco|"
                 r"accession|GEO|GSE|SRA|PRJ|deposit|availab|somatic|anxiety|behavio|"
                 r"transgen|littermate|wild[- ]type|\bWT\b|non-?transgenic|APP|PS1|PSEN|5x?FAD|3xTg|Tg2576|P301|PS19|rTg4510|TgF344|hemizyg|heterozyg|"
                 r"month|hemisphere|cortex|cortical|hippocamp|prefrontal|whole brain|hemibrain|sham|ICV|i\.c\.v|streptozotocin|STZ|oligomer|amyloid|tau", re.I)
TOB = re.compile(r"tobacco|philip morris|altria|reynolds|british american|japan tobacco|imperial brands|swedish match|CNTC|CTQTC", re.I)
def txt(e): return re.sub(r"\s+", " ", "".join(e.itertext())).strip() if e is not None else ""
def pubmed(pmid):
    f = f"{P}/pm_{pmid}.xml"
    if not os.path.exists(f) or not os.path.getsize(f): return {}
    r = ET.parse(f).getroot(); a = r.find(".//PubmedArticle")
    if a is None: return {}
    affs = sorted({txt(x) for x in a.iter("Affiliation")})
    grants = ["; ".join(filter(None, [g.findtext("GrantID"), g.findtext("Agency"), g.findtext("Country")])) for g in a.iter("Grant")]
    return {"title": txt(a.find(".//ArticleTitle")), "journal": a.findtext(".//Journal/ISOAbbreviation"), "year": a.findtext(".//PubDate/Year") or a.findtext(".//PubDate/MedlineDate"),
            "abstract": " ".join(txt(x) for x in a.iter("AbstractText")), "affs": affs, "grants": grants, "coi": txt(a.find(".//CoiStatement")),
            "authors": ", ".join(f"{x.findtext('LastName')} {x.findtext('Initials')}" for x in a.iter("Author") if x.findtext("LastName"))}
def jats(f):
    r = ET.parse(f).getroot()
    out = {"methods": [], "funding": [], "coi": [], "data": [], "legends": [], "affs": [txt(x) for x in r.iter("aff")]}
    for fg in r.iter("funding-group"): out["funding"].append(txt(fg))
    for fn in r.iter("fn"):
        t = (fn.get("fn-type") or "") + " " + txt(fn)[:60]
        if re.search(r"COI|conflict|competing|interest", t, re.I): out["coi"].append(txt(fn))
    for sec in r.iter("sec"):
        title = txt(sec.find("title"))
        if re.search(r"competing|conflict|declaration of interest|disclosure", title, re.I): out["coi"].append(title + ": " + txt(sec)[:800])
        elif re.search(r"fund|acknowledg", title, re.I): out["funding"].append(title + ": " + txt(sec)[:900])
        elif re.search(r"data availab|availability of data|accession|deposit", title, re.I): out["data"].append(txt(sec)[:700])
    for ack in r.iter("ack"): out["funding"].append("ACK: " + txt(ack)[:900])
    body = r.find(".//body")
    if body is not None:
        for sec in body.iter("sec"):
            title = txt(sec.find("title"))
            if re.search(r"method|material|animal|procedure|experimental design|subjects|drug|treatment|tissue|RNA|sequenc|microarray|statist|behavio|withdraw|self-admin", title, re.I):
                for p in sec.findall("p"):
                    t = txt(p)
                    if KEY.search(t): out["methods"].append(f"[{title}] " + t[:1400])
    for fig in r.iter("fig"):
        t = txt(fig.find("caption"))
        if re.search(r"n ?= ?\d|per group|mice|rats", t): out["legends"].append(t[:500])
    for k in ("methods", "legends"):
        seen, keep = set(), []
        for t in out[k]:
            if t not in seen: seen.add(t); keep.append(t)
        out[k] = keep
    return out
def html_text(f):
    s = open(f, encoding="utf-8", errors="ignore").read()
    s = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", s, flags=re.S)
    paras = [H.unescape(re.sub(r"<[^>]+>", " ", p)) for p in re.findall(r"<p[^>]*>(.*?)</p>", s, re.S)]
    paras = [re.sub(r"\s+", " ", p).strip() for p in paras]
    return {"methods": [p[:1400] for p in paras if KEY.search(p) and len(p) > 80], "funding": [p for p in paras if re.search(r"funded|grant|supported by|competing|conflict", p, re.I)][:8]}
for pmid in sys.argv[2].split(","):
    pm = pubmed(pmid); L = [f"PMID {pmid} | {pm.get('journal')} {pm.get('year')} | {pm.get('title')}", f"AUTHORS: {pm.get('authors')}", ""]
    tob = [a for a in pm.get("affs", []) if TOB.search(a)]
    L += ["AFFILIATIONS (tobacco-related): " + (" || ".join(tob) if tob else "none found"), "GRANTS (PubMed): " + (" | ".join(pm.get("grants", [])) or "none listed"),
          "COI (PubMed): " + (pm.get("coi") or "none"), "", "ABSTRACT: " + pm.get("abstract", ""), ""]
    ft = f"{P}/ft_{pmid}.xml"; src = None
    if os.path.exists(ft) and os.path.getsize(ft) > 1000:
        J = jats(ft); src = "Europe PMC full text"
    else:
        J = None
        for h in os.listdir(P):
            if h.startswith("html_") and pmid in open(f"{P}/{h}", errors="ignore").read()[:300000] and "reCAPTCHA" not in open(f"{P}/{h}", errors="ignore").read()[:2000]:
                J = html_text(f"{P}/{h}"); src = "PMC web page"; break
    if J:
        L.append(f"FULL TEXT SOURCE: {src}")
        if "affs" in J:
            tobj = [a for a in J["affs"] if TOB.search(a)]
            L.append("FULL-TEXT AFFILIATIONS (tobacco-related): " + (" || ".join(tobj) if tobj else "none found"))
        L += ["FUNDING: " + " || ".join(J.get("funding", []))[:2500], "COI: " + " || ".join(J.get("coi", []))[:1500], "DATA: " + " || ".join(J.get("data", []))[:1200], "", "METHODS EXCERPTS:"]
        L += ["- " + m for m in J["methods"]]
        if J.get("legends"): L += ["", "LEGENDS WITH n:"] + ["- " + m for m in J["legends"][:12]]
    else:
        L.append("FULL TEXT: not available (abstract only)")
    open(f"{OUT}/{pmid}.txt", "w", encoding="utf-8").write("\n".join(L))
    print(pmid, src or "abstract only", sum(len(x) for x in L))
