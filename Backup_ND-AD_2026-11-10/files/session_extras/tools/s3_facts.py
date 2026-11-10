# Compact per-paper fact sheet for AD-model records: methods sentences by category (animals, control, age/sex, tissue, assay, n, rigor),
# plus funding / COI / tobacco mentions. Reads cached JATS full text (Europe PMC) or falls back to the abstract.
import os, re, sys, json
import xml.etree.ElementTree as ET
C = sys.argv[1]; P = os.path.join(C, "papers")
CAT = [("animals", r"purchased|obtained from|Jackson|JAX|Charles River|Taconic|MMRRC|bred|breeding|backcross|background|hemizyg|heterozyg|congenic|line"),
       ("control", r"littermate|non-?transgenic|non-?carrier|wild[- ]type|\bWT\b|\bNTG\b|sham|vehicle|PBS|saline"),
       ("age_sex", r"months? (of age|old)|month-old|weeks? (of age|old)|\bmo\b|\bmale|\bfemale|both sexes|sex"),
       ("tissue", r"hemisphere|hemibrain|cortex|cortical|hippocamp|prefrontal|whole brain|dissect|forebrain|brain was|brains were"),
       ("assay", r"RNA-?seq|sequenc|microarray|GeneChip|Affymetrix|Illumina|Agilent|librar|RIN\b|RNA integrity|pool"),
       ("n", r"\bn ?= ?\d+|per group|mice per|rats per|animals per|biological replicates"),
       ("rigor", r"random|blind|counterbalanc|allocation"),
       ("intervention", r"i\.c\.v|ICV|intracerebroventricular|streptozotocin|STZ|oligomer|Aβ1-42|Aβ 1-42|AAV|stereotax|inject")]
def txt(e): return re.sub(r"\s+", " ", "".join(e.itertext())).strip() if e is not None else ""
for pmid in sys.argv[2].split(","):
    f = f"{P}/ft_{pmid}.xml"; out = [f"#### PMID {pmid}"]
    pm = f"{P}/pm_{pmid}.xml"
    if os.path.exists(pm) and os.path.getsize(pm):
        a = ET.parse(pm).getroot().find(".//PubmedArticle")
        out.append(f"{a.findtext('.//ISOAbbreviation')} | {txt(a.find('.//ArticleTitle'))[:150]}")
        affs = " ".join(txt(x) for x in a.iter("Affiliation"))
        if re.search(r"tobacco", affs, re.I): out.append("!! TOBACCO in affiliation")
        out.append("COI(PubMed): " + txt(a.find(".//CoiStatement"))[:200])
        g = "; ".join(f"{x.findtext('Agency')}" for x in a.iter("Grant"))
        if g: out.append("GRANTS: " + g[:250])
    if os.path.exists(f) and os.path.getsize(f) > 1000:
        r = ET.parse(f).getroot(); body = r.find(".//body")
        secs = []
        if body is not None:
            for sec in body.iter("sec"):
                t = txt(sec.find("title"))
                if re.search(r"method|material|animal|procedure|experimental|design|subjects|tissue|RNA|sequenc|microarray|statist|transcriptom", t, re.I):
                    for p in sec.findall("p"): secs.append(txt(p))
        sent = []
        for p in secs: sent += re.split(r"(?<=[.;])\s+(?=[A-Z(])", p)
        seen = set()
        for cat, rx in CAT:
            hits = [s for s in sent if re.search(rx, s) and s not in seen][:4]
            for s in hits: seen.add(s)
            if hits: out.append(f"[{cat}] " + " | ".join(h[:330] for h in hits))
        fund = [txt(x) for x in r.iter("funding-group")] + [txt(s)[:400] for s in r.iter("sec") if re.search(r"fund", txt(s.find("title")), re.I)] + [txt(x)[:400] for x in r.iter("ack")]
        out.append("FUNDING: " + " || ".join(fund)[:500])
        coi = [txt(x)[:250] for x in r.iter("fn") if re.search(r"COI|conflict|competing", (x.get("fn-type") or "") + txt(x)[:80], re.I)]
        coi += [txt(s)[:250] for s in r.iter("sec") if re.search(r"competing|conflict|declaration of interest", txt(s.find("title")), re.I)]
        out.append("COI: " + " || ".join(coi)[:300])
        if re.search(r"tobacco", " ".join(txt(x) for x in r.iter("aff")) + " ".join(fund), re.I): out.append("!! TOBACCO in full-text affiliation/funding")
    else:
        out.append("NO FULL TEXT — abstract:")
        if os.path.exists(pm) and os.path.getsize(pm): out.append(" ".join(txt(x) for x in ET.parse(pm).getroot().iter("AbstractText"))[:1500])
    print("\n".join(out)); print()
