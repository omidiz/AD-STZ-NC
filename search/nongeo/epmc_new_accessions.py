# New accessions from the Europe PMC mining run. Usage: python3 -I epmc_new_accessions.py DL_EPMC KNOWN_GSE_LIST REL_TSV KNOWN_JSON OUT_TSV
import sys, json, re, collections
dl, kg, rel, kj, out = sys.argv[1:6]
arts = json.load(open(dl + "/articles.json"))
known_gse = set(l.strip() for l in open(kg) if l.strip())
K = json.load(open(kj))
gse2bp = collections.defaultdict(set)
for l in open(rel):
    p = l.rstrip("\n").split("\t")
    if len(p) == 3 and p[1] == "BioProject": gse2bp[p[0]].add(p[2])
known_bp = set(K["PRJ"]) | {b for s in gse2bp.values() for b in s}
known_ae, known_srap = set(K["AE"]), set(K["SRAP"])
PAT = {"GSE": r"\bGSE\d{3,7}\b", "GSM": r"\bGSM\d{3,8}\b", "PRJ": r"\bPRJ(?:NA|EB|DB)\d+\b", "AE": r"\bE-[A-Z]{4}-\d+\b",
       "SRAP": r"\b[SED]RP\d{5,}\b", "SRAX": r"\b[SED]R[RXS]\d{5,}\b", "SAMN": r"\bSAM[NED][A-Z]?\d+\b"}
hits = collections.defaultdict(lambda: {"articles": set(), "sections": collections.Counter()})
for l in list(open(dl + "/accessions.tsv"))[1:]:
    p = l.rstrip("\n").split("\t")
    if len(p) < 5: continue
    art, pmc, exact, uri, sec = p
    for kind, pat in PAT.items():
        for a in re.findall(pat, exact + " " + uri):
            h = hits[(kind, a)]; h["articles"].add(art); h["sections"][sec] += 1
def known(kind, a):
    return {"GSE": a in known_gse, "PRJ": a in known_bp, "AE": a in known_ae, "SRAP": a in known_srap}.get(kind, False)
rows = []
for (kind, a), h in hits.items():
    q = collections.Counter(q for art in h["articles"] for q in arts.get(art, {}).get("queries", []))
    rows.append((kind, a, "known" if known(kind, a) else "new", len(h["articles"]), ";".join(sorted(q)),
                 ";".join(f"{s}:{n}" for s, n in h["sections"].most_common(3)), ";".join(sorted(h["articles"])[:6])))
rows.sort(key=lambda r: (r[0], r[2], -r[3]))
with open(out, "w") as w:
    w.write("kind\taccession\tstatus\tn_articles\tqueries\tsections\tarticles\n")
    for r in rows: w.write("\t".join(map(str, r)) + "\n")
c = collections.Counter((r[0], r[2]) for r in rows)
print(sorted(c.items()))
