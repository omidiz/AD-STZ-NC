"""P3 data manifest (session, metadata only): one row per record of the stage-2 cell map, with its tier, cells, platform(s) and the
data source proposed by protocol 8.1. Run from the repository root: python3 -I analysis/human/stage3/P3_manifest.py

Tiers: A = primary compartments (protocol 5.2, chosen from the gate before DE: whole blood and DLPFC, bulk mRNA);
       B = secondary cells (other brain regions and blood cell types, bulk; miRNA M1; other substance use S1);
       C = reference only (single-cell, sorted or micro-dissected fractions).
Source rules (protocol 8.1): RNA-seq -> author gene counts if deposited, else FASTQ -> salmon (Ensembl 112) + tximport;
Affymetrix -> CEL -> RMA; Illumina beadarray -> non-normalized intensities -> neqc; Agilent / two-colour -> raw files -> limma;
otherwise the processed matrix with documented methods (flag PROCESSED). TPM / FPKM are never used as counts."""
import collections, csv, os, re

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
S2 = HERE + "../stage2/"
HUM = HERE + "../"


def read(p):
    with open(p, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


cmap = read(S2 + "S2_cell_map.tsv")
s3 = {r["id"]: r for r in read(S2 + "S2_screen3_hand.tsv")}
groups = {}
for g in read(S2 + "S2_groups.tsv"):
    for i in g["records"].split():
        groups[i] = g["group"]
files = {r["id"]: r for r in read(S2 + "S2b_files.tsv")}
plat_title = {r["platform"]: r["title"] for r in read(HUM + "H0c_platforms.tsv")}
plats = collections.defaultdict(set)
for r in read(S2 + "S2b_cohorts.tsv"):
    plats[r["id"]].add(r["platform"])

PRIMARY = {"whole blood", "DLPFC (BA9/46)"}
REF_KINDS = ("single-cell", "sorted", "laser-capture")


def tier(m):
    if any(k in m["kind"] for k in REF_KINDS):
        return "C"
    if m["tissue"] in PRIMARY and m["kind"] == "bulk" and m["cell"] != "S1":
        return "A"
    return "B"


def tech(i):
    t = " ".join(plat_title.get(p, p) for p in sorted(plats[i])).lower()
    f = files.get(i, {})
    if i.startswith(("PRJ", "SRP", "ERP")) or int(f.get("sra_linked_samples") or 0) > 0 or re.search(r"hiseq|novaseq|nextseq|bgiseq|dnbseq|ion torrent|sequenc", t):
        return "RNA-seq"
    if re.search(r"affymetrix|a-affy|\[hg-|\[hugene|\[hta|\[primeview|u133|hg-u95", t):
        return "Affymetrix"
    if re.search(r"illumina|humanht|humanwg|humanref|a-mexp-1171|beadarray|sentrix", t):
        return "Illumina beadarray"
    if re.search(r"agilent|two.colou?r|cdna|spotted|a-mexp", t):
        return "Agilent / two-colour"
    if re.search(r"nanostring|taqman|qpcr|toray|3d-gene|exiqon|mirchip", t):
        return "targeted / other array"
    return "unknown (read the platform)"


RAW_RX = r"non.?normali[sz]ed|_raw|raw_data|raw\.txt|originaldata"


def source(i, tk):
    f = files.get(i, {})
    st, sf, ft = f.get("supplementary_types", ""), f.get("supplementary_files", ""), f.get("sample_file_types", "")
    sra = int(f.get("sra_linked_samples") or 0)
    if i.startswith("E-"):
        return "ArrayExpress files (list at run time): " + {"Affymetrix": "CEL -> RMA", "Illumina beadarray": "raw -> neqc",
                                                             "RNA-seq": "counts or FASTQ (ENA)"}.get(tk, "raw or processed"), ""
    if i.startswith("PRJ"):
        return "FASTQ (SRA/ENA) -> salmon + tximport", "FASTQ"
    raw = [x for x in sf.split("; ") if re.search(RAW_RX, x, re.I)]
    if tk == "RNA-seq":
        cnt = [x for x in sf.split("; ") if re.search(r"count", x, re.I)]
        if cnt:
            return "author gene counts: " + "; ".join(cnt)[:200], ""
        if "RAW.tar" in sf and re.search(r"counts|other", ft):
            return "per-sample files in RAW.tar (counts expected; check), else FASTQ -> salmon", "CHECK"
        if sra:
            return "FASTQ (SRA/ENA) -> salmon + tximport" + (" (deposited matrix is TPM/FPKM or normalized only)" if st else ""), "FASTQ"
        if "TPM/FPKM" in st:
            return "TPM/FPKM only, no FASTQ: log scale with limma-trend (not counts)", "FPKM-ONLY"
        return "processed matrix only: " + sf[:150], "PROCESSED"
    if tk == "Affymetrix":
        return ("CEL (RAW.tar or per-sample) -> RMA", "") if "CEL" in ft else ("series matrix (processed)", "PROCESSED")
    if tk == "Illumina beadarray":
        return ("non-normalized intensities -> neqc: " + "; ".join(raw)[:150], "") if raw else ("series matrix (processed)", "PROCESSED")
    if tk == "Agilent / two-colour":
        if "RAW.tar" in sf:
            return "raw feature files (RAW.tar) -> limma (normexp; within- and between-array)", ""
        if raw:
            return "non-normalized intensities -> limma (normexp, quantile): " + "; ".join(raw)[:120], ""
        return "series matrix (processed)", "PROCESSED"
    return "series matrix or supplementary (read by hand)", "CHECK"


rows = {}
for m in cmap:
    i = m["id"]
    r = rows.setdefault(i, {"id": i, "tier": "C", "decision": m["decision"], "group": groups.get(i, i), "cells": [], "tissues": set()})
    t = tier(m)
    r["tier"] = min(r["tier"], t)  # A < B < C
    r["cells"].append(f"{m['cell']} {m['tissue']} {m['kind']} ({m['donors_A']} v {m['donors_B']}; {m['decision']})")
    r["tissues"].add(m["tissue"])
    if m["decision"] == "INCL":
        r["decision"] = "INCL"
hand = {r["id"]: r for r in read(HERE + "P3_manifest_hand.tsv")} if os.path.exists(HERE + "P3_manifest_hand.tsv") else {}
out = []
for i, r in sorted(rows.items(), key=lambda kv: (kv[1]["tier"], kv[0])):
    tk = tech(i)
    src, fl = source(i, tk)
    if i in hand:  # hand-set source (P3_manifest_hand.tsv): technology, source, flag, note
        h = hand[i]; tk = h["technology"] or tk; src = h["source"]; fl = h["source_flag"]; src += f" [hand: {h['note']}]" if h["note"] else " [hand]"
    f = files.get(i, {})
    flags = s3.get(i, {}).get("flags", "")
    out.append({"id": i, "tier": r["tier"], "decision": r["decision"], "group": r["group"], "technology": tk,
                "platforms": "; ".join(f"{p} {plat_title.get(p, '')[:40]}".strip() for p in sorted(plats[i])),
                "n_samples": f.get("n_samples", ""), "source": src, "source_flag": fl, "screen3_flags": flags,
                "cells": " | ".join(r["cells"])[:500], "matrix": f.get("matrix", "")[:200]})
with open(HERE + "P3_manifest.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
c = collections.Counter((r["tier"], r["technology"]) for r in out)
print(f"P3 manifest: {len(out)} records;", dict(collections.Counter(r["tier"] for r in out)))
for k in sorted(c):
    print("  ", k, c[k])
print("  source flags:", dict(collections.Counter((r["tier"], r["source_flag"]) for r in out if r["source_flag"])))
