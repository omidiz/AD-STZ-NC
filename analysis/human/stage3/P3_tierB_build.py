"""P3.7, Tier B batch 1 (session, metadata only): the run table P3_tierB1.tsv for run_stage3.sh (ROLE=tierB1).
One row per record, or per analysis cell when a record holds several tissues or cell types (id "<record>__<tag>"), so that
normalisation (RMA, neqc, quantile) and the sample checks run within one analysis cell. The samples of a cell are the GSMs whose
stage-2 sample fields (S2b: tissue, title, characteristics) match the cell's tissue (file tierB1/cells/<id>.txt; P3_preprocess.R
filter "gsmfile=..."). Method and files follow protocol 8.1 from the stage-2 file list (S2b_files.tsv) and the P3 manifest;
HAND overrides the rules where a record was read by hand. Left out of this batch (listed at the end): FASTQ records (mRNA:
salmon round 3; small RNA: a separate pipeline) and the records marked LATER (files that need a reader not yet written).
Usage: python3 -I analysis/human/stage3/P3_tierB_build.py"""
import collections, csv, gzip, os, re

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
S2 = HERE + "../stage2/"
CELLS = HERE + "tierB1/cells/"


def read(p):
    with (gzip.open(p, "rt", newline="") if p.endswith(".gz") else open(p, newline="")) as h:
        return list(csv.DictReader(h, delimiter="\t"))


man = [r for r in read(HERE + "P3_manifest.tsv") if r["tier"] == "B"]
files = {r["id"]: r for r in read(S2 + "S2b_files.tsv")}
cmap = collections.defaultdict(list)
for r in read(S2 + "S2_cell_map.tsv"):
    cmap[r["id"]].append(r)
smp = collections.defaultdict(list)
for r in read(S2 + "S2b_samples.tsv.gz"):
    smp[r["id"]].append(r)
plats = collections.defaultdict(set)
for r in read(S2 + "S2b_cohorts.tsv"):
    plats[r["id"]].add(r["platform"])

# tissue label of the cell map -> pattern on the S2b sample text (tissue, title, characteristics); NOT: patterns that exclude
TISSUE = {
    "entorhinal cortex": (r"entorhinal|\bec\b|ba ?28\b", None), "hippocampus": (r"hippocamp|\bhip\b|\bhc\b|dentate", None),
    "occipital / visual cortex": (r"occipital|visual|\bv1\b|ba ?17\b|\bocc\b", r"occipitotemporal"),
    "frontal cortex (other or unstated subregion)": (r"frontal|\bfc\b|\bsfg\b|\bba ?(6|8|10)\b", r"dorsolateral|dlpfc|ba ?9\b|ba ?46\b|orbito"),
    "temporal cortex": (r"temporal|\bmtg\b|\bstg\b|\bitg\b|\btc\b|ba ?(20|21|22|38|41)\b", r"entorhinal"),
    "parietal cortex": (r"parietal|ba ?(7|39|40)\b|\bpc\b", None), "cerebellum": (r"cerebell", None), "cingulate cortex": (r"cingul|\bba ?(23|24|25|32|33)\b", None),
    "insula": (r"insula", None), "nucleus accumbens": (r"accumbens|\bnac\b", None), "caudate": (r"caudate", None),
    "putamen": (r"putamen", None), "amygdala": (r"amygdala", None), "VTA / midbrain": (r"\bvta\b|ventral tegmental|midbrain", None),
    "olfactory bulb": (r"olfactory", None),
    "PBMC": (r"pbmc|peripheral blood mononuclear|mononuclear", r"cd ?\d|monocyte|t.?cell|b.?cell|\bnk\b"),
    "CD4 T cells": (r"cd ?4\b|cd4\+|cd4 ", r"cd ?8"), "CD8 T cells": (r"cd ?8\b|cd8\+|cd8 ", None),
    "monocytes": (r"cd ?14|monocyte", None), "B cells": (r"cd ?19|b.?cell|\bb lymph", None),
    "neutrophils": (r"neutrophil|cd ?15\b|cd ?16\b|granulocyte|polymorpho", None), "platelets": (r"platelet", None), "NK cells": (r"\bnk\b|cd ?56|natural killer", None),
    "lymphocytes": (r"lymphocyte", None), "leukocytes": (r"leukocyte|white blood|buffy", None),
    "plasma": (r"plasma", None), "serum": (r"serum", None), "whole blood": (r"whole.?blood|paxgene|tempus|\bblood\b", r"pbmc|plasma|serum|cd ?\d"),
}
TAG = {"entorhinal cortex": "EC", "hippocampus": "HIP", "occipital / visual cortex": "OCC", "frontal cortex (other or unstated subregion)": "FC",
       "temporal cortex": "TC", "parietal cortex": "PAR", "cerebellum": "CB", "cingulate cortex": "CING", "insula": "INS",
       "nucleus accumbens": "NAC", "caudate": "CAU", "putamen": "PUT", "amygdala": "AMY", "VTA / midbrain": "VTA",
       "olfactory bulb": "OB", "PBMC": "PBMC", "CD4 T cells": "CD4", "CD8 T cells": "CD8", "monocytes": "MONO", "B cells": "B",
       "neutrophils": "NEUT", "platelets": "PLT", "NK cells": "NK", "lymphocytes": "LYM", "leukocytes": "LEUK", "plasma": "PLASMA", "serum": "SERUM",
       "whole blood": "WB"}

# records read by hand: method, files, note ("-" files = none; LATER = not in this batch)
HAND = {
    "E-MTAB-11983": ("affy_rma", r"\.CEL$", "ArrayExpress CEL (A-MTAB-537, miRNA array)"),
    "E-MTAB-14167": ("counts", r"ApoE-iron_readcounts\.txt", "ArrayExpress read counts; cerebellum and frontal cortex"),
    "E-MTAB-2325": ("table_quantile", r"^raw_data\.txt$", "ArrayExpress Agilent raw table (A-AGIL-28)"),
    "E-MTAB-5621": ("processed", r"^Matrix_data_2017_Array_express_UK\.txt$", "ArrayExpress processed matrix (A-MEXP-930); column names may not match the SDRF"),
    "E-MTAB-6094": ("LATER", "", "Agilent GE1 feature files of two sizes (limma read.maimages stops: 'fewer rows'): two array designs? read by hand"),
    "E-MTAB-6667": ("LATER", "", "CEDAR: 2967 Illumina idat files; needs the HT-12 v4 BGX manifest (limma read.idat)"),
    "E-TABM-305": ("LATER", "", "SAFHS: 1240 per-sample Illumina raw csv files; needs a per-sample reader"),
    "E-MTAB-11103": ("FASTQ-SMALL", "", "plasma small RNA-seq, FASTQ only (ENA)"),
    "GSE354056": ("counts", "GSE354056_Serum_smallRNA_raw_counts.txt.gz", "small RNA raw counts; one file per tissue (Serum, TC)"),
    "GSE266459": ("LATER", "", "RAW.tar holds bigWig coverage files only (no counts): FASTQ -> salmon, or leave out (P3.6)"),
    "GSE260461": ("LATER", "", "per-sample 10x features / matrix files: single-cell, tier C, not bulk (P3.6)"),
    "GSE148822": ("LATER", "", "counts of FANS-sorted nuclei only (counts_neun, counts_olig; titles SN_...): tier C (sorted), not bulk"),
}
SMALL = ("miRNA", "small RNA", "extracellular RNA")
NOTE = {"GSE5281": "the arrays are laser-captured layer III pyramidal neurons (sample field 'cell type'): tier C, not bulk? (P3.6)",
        "GSE264648": "counts_all_celltype: check whether the columns are sorted cell types (tier C) and split the regions (P3.6)",
        "GSE148822": "counts_neun / counts_olig files: sorted nuclei (tier C?); the bulk file is used if there is one (P3.6)"}


def pick(names, good, bad=r"$^"):
    c = [x for x in names if re.search(good, x, re.I) and not re.search(bad, x, re.I)]
    raw = [x for x in c if re.search(r"raw|non.?normali", x, re.I)]
    return (raw or c)[:1]


def rule(i, tk, fl, src):
    f = files.get(i, {})
    sf = [x for x in f.get("supplementary_files", "").split("; ") if x and x != "filelist.txt"]
    ft = f.get("sample_file_types", "")
    rawtar = [x for x in sf if x.endswith("_RAW.tar")]
    if fl == "FASTQ":
        return ("FASTQ", "", src)
    if tk == "Affymetrix":
        if "CEL" in ft:
            return ("affy_rma", rawtar[0] if rawtar else "GSM:%s:." % sorted(plats[i])[0], "CEL -> RMA")
        return ("series", "-", "no CEL files: series matrix values (FLAG PROCESSED)")
    if tk == "Illumina beadarray":
        p = pick([x for x in sf if not x.endswith("_RAW.tar")], r"non.?normali|_raw|raw_|raw\.|probe_?data|matrix_raw|raw_count")
        if p:
            return ("illumina_neqc", p[0], "non-normalised intensities -> neqc")
        return ("inspect", rawtar[0] if rawtar else "-", "Illumina without a non-normalised table: read the files first")
    if tk == "Agilent / two-colour":
        if rawtar:
            return ("agilent_auto", rawtar[0], "Agilent feature files -> limma")
        p = pick(sf, r"raw|non.?normali")
        if p:
            return ("table_quantile", p[0], "Agilent raw table -> log2 + quantile")
        return ("series", "-", "series matrix values (FLAG PROCESSED)")
    if tk == "RNA-seq":
        if fl == "CHECK":
            return ("counts_persample", rawtar[0] if rawtar else "-", "per-sample files -> counts (check the log)")
        if fl == "PROCESSED":
            p = [x for x in sf if not x.endswith("_RAW.tar")]
            return ("processed", p[0] if p else "-", "processed matrix only (FLAG PROCESSED)")
        p = pick(sf, r"count", r"norm|cpm|tpm|fpkm|rpkm|vst|log")
        return ("counts", p[0] if p else "-", "author counts")
    # targeted arrays and unknown platforms: the series matrix values when the matrix holds a table
    m = re.search(r"x (\d+) lines", f.get("matrix", ""))
    if m and int(m.group(1)) > 50:
        return ("series", "-", "series matrix values (FLAG PROCESSED); platform read by hand later if needed")
    return ("inspect", rawtar[0] if rawtar else ";".join(sf[:2]) or "-", "no value table in the series matrix: read the files first")


FIELDS = ("tissue", "title", "characteristics", "compartment")  # the first field that separates the cells of a record is used


def choose(ss, tissues):
    for fld in FIELDS:
        S = {}
        for t in tissues:
            if t not in TISSUE:
                break
            good, bad = TISSUE[t]
            S[t] = {x["gsm"] for x in ss if re.search(good, x[fld].lower()) and not (bad and re.search(bad, x[fld].lower()))}
        if len(S) == len(tissues) and all(S.values()) and all(not (S[a] & S[b]) for a in S for b in S if a < b):
            return fld, S
    return None, {}


os.makedirs(CELLS, exist_ok=True)
out, left, check = [], [], []
for r in man:
    i, tk, fl = r["id"], r["technology"], r["source_flag"]
    m, fs, note = HAND.get(i) or rule(i, tk, fl, r["source"])
    if m in ("FASTQ", "FASTQ-SMALL", "LATER"):
        kinds = {c["kind"] for c in cmap[i]}
        left.append((i, m if m != "FASTQ" else ("FASTQ-SMALL" if any(k in " ".join(kinds) for k in SMALL) else "FASTQ-mRNA"), note)); continue
    tissues = sorted({c["tissue"] for c in cmap[i]})
    ss = smp.get(i, [])
    fld, S = choose(ss, tissues) if ss else (None, {})
    if ss and fld is None and len(tissues) > 1:  # the cells share the samples (e.g. GSE159541: "temporal and inferior parietal cortex")
        check.append(f"{i}: no sample field separates {tissues}: one row without a sample filter")
        tissues = [" + ".join(tissues)]
    for t in tissues:
        rid = i if len(tissues) == 1 else f"{i}__{TAG.get(t, re.sub(r'[^A-Za-z]', '', t)[:6].upper())}"
        filt, nsel = "-", ""
        exp = sum(int(c["donors_A"] or 0) + int(c["donors_B"] or 0) for c in cmap[i] if c["tissue"] in t.split(" + "))
        if fld and t in S and (len(tissues) > 1 or len(S[t]) < len(ss)):
            nsel = len(S[t])
            open(CELLS + rid + ".txt", "w").write("\n".join(sorted(S[t])) + "\n"); filt = f"gsmfile=analysis/human/stage3/tierB1/cells/{rid}.txt"
            if nsel < exp:
                check.append(f"{rid}: {nsel} samples selected for '{t}' (field {fld}), cell map donors {exp}")
        elif i.startswith("E-") and len(tissues) > 1:
            filt = {"cerebellum": "cerebell", "frontal cortex (other or unstated subregion)": "frontal"}.get(t, t)
        fs_t = fs
        if len(tissues) > 1 and fs and fs != "-":  # one file per tissue (GSE215789 plasma / serum, GSE354056 Serum / TC): swap the word
            sf = [x for x in files.get(i, {}).get("supplementary_files", "").split("; ") if x]
            words = lambda tt: {TAG.get(tt, ""), tt.split(" ")[0]} - {""}
            for o in tissues:
                if o == t:
                    continue
                for w in words(o):
                    mm = re.search(r"(?<![A-Za-z])" + re.escape(w) + r"(?![A-Za-z])", fs, re.I)
                    if not mm:
                        continue
                    for v in words(t):
                        for vv in (v, v.lower(), v.upper(), v.capitalize()):
                            c2 = fs[:mm.start()] + vv + fs[mm.end():]
                            if c2 in sf:
                                fs_t = c2
        cells = "; ".join(f"{c['cell']} {c['kind']} ({c['donors_A']} v {c['donors_B']}; {c['decision']})" for c in cmap[i] if c["tissue"] in t.split(" + "))
        extra = f"; CHECK: {NOTE[i]}" if i in NOTE else ""
        out.append([rid, m, fs_t or "-", f"{note}; {t}: {cells}" + (f"; {nsel} samples" if nsel != "" else "") + extra, filt])

nsam = {r["id"]: int(r["n_samples"] or 0) for r in man}
out.sort(key=lambda o: -nsam.get(o[0].split("__")[0], 0))  # large records first, so that no slot ends with a long tail
with open(HERE + "P3_tierB1.tsv", "w") as h:
    h.write("id\tmethod\tfiles\tnote\tsamples\n")
    for o in out:
        h.write("\t".join(x.replace("\t", " ") for x in o) + "\n")
print(f"P3_tierB1.tsv: {len(out)} rows from {len({o[0].split('__')[0] for o in out})} records; methods {dict(collections.Counter(o[1] for o in out))}")
print(f"left for later: {len(left)}", dict(collections.Counter(x[1] for x in left)))
for x in left:
    print("  ", x[0], x[1], "-", x[2][:90])
print(f"cells to check ({len(check)}):")
for c in check:
    print("  ", c)
