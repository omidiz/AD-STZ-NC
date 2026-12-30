"""Stage 2 (P2) build: independence groups, analysis cells with provisional roles (protocol 5.4), the feasibility gate (5.3),
PRISMA 2020 counts and flow diagram, and the human stage-2 workbook.

Inputs (all in this folder unless noted): S2_screen1.tsv, S2_screen2_hand.tsv, S2_screen3_hand.tsv, S2_cell_map.tsv (hand-reviewed map of
record x cell -> tissue, data kind and donors), S2b_cohorts.tsv, S2b_files.tsv, S2b_overlap.tsv, S2a_search_log.tsv, S3_papers.tsv,
S3_tobacco.tsv, ../H0c_cohorts.tsv, ../H0_streams.tsv.
Outputs: S2_groups.tsv, S2_cells.tsv, S2_gate.tsv, S2_prisma.tsv, S2_prisma.svg, S2_build_summary.txt and
ND-AD_human_stage2_workbook.xlsx.

Metadata only: no expression values are read. Runs in about a second (a short check, so it runs in the session).
Run:  python3 -I analysis/human/stage2/S2_build.py
"""
import collections
import csv
import gzip
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
UP = HERE + "../"
csv.field_size_limit(10 ** 8)


def read(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows, cols):
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def num(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


S1 = read(HERE + "S2_screen1.tsv")
S2 = read(HERE + "S2_screen2_hand.tsv")
S3 = read(HERE + "S2_screen3_hand.tsv")
MAP = read(HERE + "S2_cell_map.tsv")
COH = read(HERE + "S2b_cohorts.tsv")
FILES = read(HERE + "S2b_files.tsv")
OVL = read(HERE + "S2b_overlap.tsv")
H0C = read(UP + "H0c_cohorts.tsv")

# ---------------------------------------------------------------- independence groups (criteria section 5)
# Hand group labels with their reason (Screen 2 and Screen 3 notes).
HAND_GROUPS = [
    ("HBTRC", "GSE33000 GSE44770 GSE44768 GSE44771", "same bank and region (GSE33000, GSE44770); one donor set for 3 regions (Zhang 2013)"),
    ("Banner Sun Health", "GSE125583 GSE95587 GSE125050", "shared donor IDs and age-sex-PMI tuples (Screen 2)"),
    ("AddNeuroMed", "GSE63060 GSE63061", "SuperSeries GSE63063"),
    ("LIBD NAc / DLPFC", "GSE171936 GSE253155", "about 16 donors share age at death (0.01 y) and sex (Screen 2)"),
    ("NSW TRC (AUD series)", "GSE161986 GSE161997 GSE161999 GSE62699 GSE44456",
     "same bank and lab; shared GSM, age-sex-PMI tuples (S2b); GSE62699 by hand (Screen 3)"),
    ("AUD 8 regions (GSE181982)", "GSE181982 GSE181520 GSE181741 GSE181804 GSE181813 GSE181981 GSE182173 GSE182223 GSE182440 GSE182649 "
     "GSE180722 GSE180700", "SuperSeries and SubSeries; GSE180722 / GSE180700 share 3 donors (Screen 2)"),
    ("COPDGene", "GSE158699 GSE324136 GSE171730 GSE42057", "same cohort (Screen 3)"),
    ("CEDAR", "E-MTAB-6666 E-MTAB-6667", "223 shared donor IDs (Screen 2)"),
    ("PMI cohorts", "E-MTAB-5278 E-MTAB-5279", "same project; 39 matching age-sex-status tuples (Screen 2)"),
    ("NIEHS-CRU", "GSE220113 GSE138974", "same clinical protocol 10-E-0063 (Screen 3)"),
    ("Wistar lung nodules", "GSE135304 GSE108375", "same study and paper (Screen 3)"),
    ("GSE97474 SuperSeries", "GSE97474 GSE97810", "SuperSeries GSE97476 / GSE97948"),
    ("GSE248423 SuperSeries", "GSE248417 GSE248422", "SuperSeries GSE248423"),
    ("GSE276756 / GSE276898", "GSE276756 GSE276898", "same donors (mRNA and miRNA)"),
    ("GSE243750 SuperSeries", "GSE243743 GSE260461", "SuperSeries of blood neutrophils and parietal cortex; the donors probably differ, kept "
     "together to be safe (different cells)"),
    ("MACS Los Angeles (HIV monocytes)", "GSE50011 GSE104640", "same cohort and lab (Multicenter AIDS Cohort Study; Screen 3)"),
    ("Japan Tobacco switching study", "GSE329249 GSE328687", "same donors (miRNA and mRNA; hand screening)"),
    ("CHASRS (Cole)", "GSE65213 GSE65298 GSE65317 GSE65341 GSE65403", "one cohort measured in years 5, 7, 8, 9 and 10 (Screen 2)"),
]
par = {}


def find(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb:
        par[max(ra, rb)] = min(ra, rb)


basis = collections.defaultdict(set)
for name, ids, why in HAND_GROUPS:
    ids = ids.split()
    for i in ids[1:]:
        union(ids[0], i)
    for i in ids:
        basis[i].add("hand: " + why)
for r in OVL:
    union(r["record_1"], r["record_2"])
    basis[r["record_1"]].add(f"S2b: {r['basis']} with {r['record_2']}")
    basis[r["record_2"]].add(f"S2b: {r['basis']} with {r['record_1']}")
for r in H0C:
    g = r.get("independence_group", "")
    if "+" in g:
        ids = [x for x in g.split("+") if x and x != "..."]
        for i in ids:
            union(r["id"], i)
        basis[r["id"]].add("H0c: " + g)

MAP_IDS = sorted({r["id"] for r in MAP})
members = collections.defaultdict(set)
for i in MAP_IDS:
    members[find(i)].add(i)
hand_name = {}
for name, ids, why in HAND_GROUPS:
    for i in ids.split():
        hand_name[find(i)] = name


def gname(i):
    root = find(i)
    if root in hand_name:
        return hand_name[root]
    mm = sorted(members[root])
    return mm[0] if len(mm) == 1 else " + ".join(mm[:3]) + (" + ..." if len(mm) > 3 else "")


GROUP = {i: gname(i) for i in MAP_IDS}

# ---------------------------------------------------------------- record facts from Screen 3
S3ROW = {}
for r in S3:
    S3ROW[(r["id"], r["cell"])] = r
S3ID = collections.defaultdict(list)
for r in S3:
    S3ID[r["id"]].append(r)


def facts(i, cell):
    r = S3ROW.get((i, cell)) or (S3ID[i][0] if S3ID.get(i) else None)
    if r is None:  # region SubSeries that inherit the decision of GSE181741
        r = S3ROW.get(("GSE181741", "SMK-CN"))
    return r


def within(text):
    m = re.search(r"(\d+)\s*v\s*(\d+)", text or "")
    return (int(m.group(1)), int(m.group(2))) if m else None


KIND_CLASS = [("miRNA", "miRNA (M1)"), ("single-cell", "single-cell (reference)"), ("extracellular", "extracellular RNA"),
              ("sorted", "sorted or micro-dissected"), ("laser", "sorted or micro-dissected"), ("bulk", "bulk")]


def kclass(k):
    for key, val in KIND_CLASS:
        if key in k:
            return val
    return k


def compartment(t):
    blood = {"whole blood", "PBMC", "B cells", "CD4 T cells", "CD8 T cells", "monocytes", "neutrophils", "lymphocytes", "platelets",
             "NK cells", "plasma", "serum", "leukocytes"}
    return "blood" if t in blood else "brain"


# ---------------------------------------------------------------- analysis cells and roles
ent = collections.defaultdict(list)  # (cell, tissue, class) -> entries
for m in MAP:
    f = facts(m["id"], m["cell"])
    flags = set((f["flags"] if f else "").split())
    a, b = num(m["donors_A"]), num(m["donors_B"])
    path = m["cell"] == "AD-PATH"
    size = a if path else (min(a, b) if a is not None and b is not None else None)
    wc = within(f["within_controls"]) if f and "STUDYFOCUS" in flags else None
    eff = min(wc) if wc else (None if "STUDYFOCUS" in flags else size)
    clean = m["decision"] == "INCL" and "CONFOUNDED" not in flags and eff is not None and eff >= 20
    ent[(m["cell"], m["tissue"], kclass(m["kind"]))].append(dict(
        id=m["id"], decision=m["decision"], kind=m["kind"], A=a, B=b, size=size, eff=eff, clean=clean, flags=flags,
        within=(f["within_controls"] if f else ""), group=GROUP[m["id"]], basis=m["basis"]))

ROLE_ORDER = ["D", "T", "D", "T", "R"]
CELL_ROWS = []
for (cell, tissue, kc), es in sorted(ent.items()):
    # one unit per independence group: the largest record represents it
    by_g = collections.defaultdict(list)
    for e in es:
        by_g[e["group"]].append(e)
    units = []
    for g, ge in by_g.items():
        ge.sort(key=lambda e: (e["decision"] != "INCL", -(e["eff"] or e["size"] or 0)))
        rep = ge[0]
        units.append(dict(rep, others=[e["id"] for e in ge[1:]]))
    incl = sorted([u for u in units if u["decision"] == "INCL" and "CONFOUNDED" not in u["flags"]],
                  key=lambda u: (-(u["eff"] if u["eff"] is not None else (u["size"] or 0) / 2), u["id"]))
    for k, u in enumerate(incl):  # protocol 5.4: with 1-2 cohorts all are D (fixed 2026-12-30); 3: D, T, D; 4: D, T, D, T; 5+: one R
        u["role"] = "D" if len(incl) <= 2 else (ROLE_ORDER[k] if k < len(ROLE_ORDER) else "D")
    for u in units:
        if "role" not in u:
            u["role"] = "U" if u["decision"] == "UNC" else "S"
        note = []
        if "STUDYFOCUS" in u["flags"]:
            note.append(f"D or T only through the within-control or adjusted contrast ({u['within'] or 'within-control counts not given'})")
        if "CONFOUNDED" in u["flags"]:
            note.append("CONFOUNDED: sensitivity or S1 only")
        if u["others"]:
            note.append("same donor set, not counted again: " + ", ".join(u["others"]))
        CELL_ROWS.append(dict(
            contrast=cell, tissue=tissue, compartment=compartment(tissue), data_class=kc, group=u["group"], record=u["id"],
            decision=u["decision"], donors_A=u["A"] if u["A"] is not None else "", donors_B=u["B"] if u["B"] is not None else "",
            within_controls=u["within"], effective_min_arm=u["eff"] if u["eff"] is not None else "",
            clean_20=("yes" if u["clean"] else "no"), flags=" ".join(sorted(u["flags"])), provisional_role=u["role"],
            role_note="; ".join(note), kind=u["kind"], map_basis=u["basis"]))
CELL_COLS = ["contrast", "tissue", "compartment", "data_class", "group", "record", "decision", "donors_A", "donors_B", "within_controls",
             "effective_min_arm", "clean_20", "flags", "provisional_role", "role_note", "kind", "map_basis"]
CELL_ROWS.sort(key=lambda r: (r["compartment"], r["tissue"], r["data_class"], r["contrast"],
                              "DTRUS".index(r["provisional_role"]), r["record"]))
write(HERE + "S2_cells.tsv", CELL_ROWS, CELL_COLS)

# ---------------------------------------------------------------- groups table
GROUP_ROWS = []
for g in sorted(set(GROUP.values())):
    ids = sorted(i for i in MAP_IDS if GROUP[i] == g)
    cells = sorted({f"{r['contrast']} {r['tissue']}" for r in CELL_ROWS if r["group"] == g})
    GROUP_ROWS.append(dict(group=g, n_records=len(ids), records=" ".join(ids), cells="; ".join(cells),
                           basis=" | ".join(sorted(set().union(*[basis[i] for i in ids])))[:1500]))
write(HERE + "S2_groups.tsv", GROUP_ROWS, ["group", "n_records", "records", "cells", "basis"])

# ---------------------------------------------------------------- gate (protocol 5.3), counted in independence groups
SMOKE_BROAD = {"SMK-CN", "SMK-CNC"}
GATE = []
for comp_tissue in sorted({(r["compartment"], r["tissue"]) for r in CELL_ROWS}):
    comp, tissue = comp_tissue
    for kc in ("bulk", "miRNA (M1)"):
        rows = [r for r in CELL_ROWS if r["tissue"] == tissue and r["data_class"] == kc and r["provisional_role"] != "S"]
        if not rows:
            continue

        def groups(pred):
            return sorted({r["group"] for r in rows if pred(r)})
        s_incl = groups(lambda r: r["contrast"] in SMOKE_BROAD and r["decision"] == "INCL")
        s_clean = groups(lambda r: r["contrast"] in SMOKE_BROAD and r["clean_20"] == "yes")
        s_all = groups(lambda r: r["contrast"] in SMOKE_BROAD)
        c_incl = groups(lambda r: r["contrast"] == "SMK-CN" and r["decision"] == "INCL")
        c_clean = groups(lambda r: r["contrast"] == "SMK-CN" and r["clean_20"] == "yes")
        o_all = groups(lambda r: r["contrast"] in ("SMK-CF", "SMK-EN"))
        a_incl = groups(lambda r: r["contrast"] == "AD-C" and r["decision"] == "INCL")
        a_clean = groups(lambda r: r["contrast"] == "AD-C" and r["clean_20"] == "yes")
        a_all = groups(lambda r: r["contrast"] == "AD-C")
        p_all = groups(lambda r: r["contrast"] in ("AD-PATH", "AD-MCI"))

        def big(gs, contrasts):  # groups that would be clean_20 if their UNC records were confirmed
            return [g for g in gs if any(r["group"] == g and r["contrast"] in contrasts and "CONFOUNDED" not in r["flags"]
                                         and (r["effective_min_arm"] or 0) >= 20 for r in rows)]

        def level(si, sc, ai, ac):
            if len(si) >= 2 and len(ai) >= 2:
                return "Level 2"
            if sc and ac:
                return "Level 1"
            return "below Level 1"
        if not (s_all or o_all) and not (a_all or p_all):
            continue
        GATE.append(dict(
            compartment=comp, tissue=tissue, data_class=kc,
            smoking_groups_INCL=len(s_incl), smoking_groups_clean20=len(s_clean), smoking_groups_with_UNC=len(s_all),
            SMK_CN_groups_INCL=len(c_incl), SMK_CN_groups_clean20=len(c_clean),
            AD_groups_INCL=len(a_incl), AD_groups_clean20=len(a_clean), AD_groups_with_UNC=len(a_all),
            level=level(s_incl, s_clean, a_incl, a_clean), level_SMK_CN_only=level(c_incl, c_clean, a_incl, a_clean),
            level_if_UNC_confirmed=level(s_all, big(s_all, SMOKE_BROAD), a_all, big(a_all, {"AD-C"})),
            smoking_groups="; ".join(s_all), other_smoking_contrasts="; ".join(o_all), AD_groups="; ".join(a_all),
            AD_PATH_MCI_groups="; ".join(p_all)))
GATE_COLS = list(GATE[0].keys())
LV = {"Level 2": 0, "Level 1": 1, "below Level 1": 2}
GATE.sort(key=lambda r: (r["data_class"] != "bulk", LV[r["level"]], LV[r["level_if_UNC_confirmed"]], r["compartment"], r["tissue"]))
write(HERE + "S2_gate.tsv", GATE, GATE_COLS)

# ---------------------------------------------------------------- PRISMA 2020 counts
ROUTE_NAMES = {
    "EPMC_H_smoking": "Europe PMC articles (smoking query) -> accessions", "EPMC_H_AD": "Europe PMC articles (AD query) -> accessions",
    "A": "GEO query A (AD brain)", "B": "GEO query B (smoking brain)", "C1": "GEO query C1 (AD blood)", "C2": "GEO query C2 (smoking blood)",
    "D": "GEO query D (other substance use, brain)", "H1": "GEO query H1 (miRNA)",
    "GSM_smoking_brain": "GEO sample search (smoking, brain)", "GSM_smoking_blood": "GEO sample search (smoking, blood)",
    "GSM_AD_brain": "GEO sample search (AD, brain)", "GSM_AD_blood": "GEO sample search (AD, blood)",
    "GEO_SuperSeries_links": "GEO SuperSeries / SubSeries links", "known": "known key series (P0)", "S2a": "S2a search completion (prefilters)",
    "OmicsDI": "OmicsDI", "SRA BioSample": "SRA BioSample", "NGDC_human": "CNCB-NGDC BioProject", "EA_human_topic": "Expression Atlas",
    "CNGB_topic": "CNGBdb", "rodent_screen_handover": "rodent screen hand-over"}
route_n = collections.Counter()
for r in S1:
    for t in set(r["found_by"].split(";")):
        route_n[ROUTE_NAMES.get(t, "ArrayExpress / BioStudies keyword search (H0e)")] += 1
s1_dec = collections.Counter(r["decision"] for r in S1)
s1_codes = collections.Counter(r["code"] for r in S1 if r["decision"] == "EXCL")
pend = collections.Counter(r["database"] for r in S1 if r["decision"] == "PEND")
s1_pass = {r["id"]: r for r in S1 if r["decision"] in ("INCL", "UNC")}

n_samples = {r["id"]: num(r["n_samples"]) or 0 for r in FILES}
coh = collections.defaultdict(list)
for r in COH:
    coh[r["id"]].append(r)
copies = {r["record_1"] for r in OVL if "ArrayExpress copy" in r["basis"]}
s2h = collections.defaultdict(list)
for r in S2:
    s2h[r["id"]].append(r)
RANK = ["INCL", "UNC", "MAP", "LINK", "PEND", "EXCL"]


def best(rows):
    return sorted(rows, key=lambda r: RANK.index(r["decision"]) if r["decision"] in RANK else 9)[0]


s2cat = collections.Counter()
s2_excl_codes = collections.Counter()
S2DISP = []
for i, r in sorted(s1_pass.items()):
    if i in S3ID and not (i in s2h and best(s2h[i])["decision"] in ("INCL", "UNC")):
        c = "added by hand at Screen 3"
    elif i in s2h:
        b = best(s2h[i])
        c = "hand review: " + b["decision"]
        if b["decision"] == "EXCL":
            s2_excl_codes[b["code"]] += 1
    elif i in copies:
        c = "duplicate (ArrayExpress copy of a GEO series)"
    elif r["decision"] == "UNC":  # Screen 1 sent these to hand screening; none has a hand decision yet
        c = ("awaiting hand screening: S2a record outside GEO" if "S2a" in r["reason"] else
             "awaiting hand screening: GEO record flagged at Screen 1")
    elif i not in n_samples or n_samples[i] == 0:
        c = "awaiting hand screening: no sample table read (SRA)"
    elif not coh[i]:
        c = "excluded by the sample audit: no cohort row (no comparison group or no per-sample labels; HX06 / HX11)"
    else:
        mx = max((num(x["donors_A"]) or 0) // 2 if x["cell"] == "AD-PATH" else min(num(x["donors_A"]) or 0, num(x["donors_B"]) or 0)
                 for x in coh[i])
        c = ("evidence map only: cohorts of 2 to 9 donors per arm (not hand-reviewed)" if mx < 10 else
             "NOT REVIEWED (>= 10 per arm): check")
    s2cat[c] += 1
    S2DISP.append(dict(id=i, database=r["database"], screen1=r["decision"], screen2=c))
s3_rec = {}
for i, rows in S3ID.items():
    s3_rec[i] = best(rows)["decision"]
s3_dec = collections.Counter(s3_rec.values())
inc_ids = {i for i, d in s3_rec.items() if d == "INCL"}
inc_groups_smk = {r["group"] for r in CELL_ROWS if r["decision"] == "INCL" and r["contrast"].startswith("SMK")}
inc_groups_ad = {r["group"] for r in CELL_ROWS if r["decision"] == "INCL" and r["contrast"].startswith("AD")}

P = []


def p(stage, item, n, note=""):
    P.append(dict(stage=stage, item=item, n=n, note=note))


for k, v in route_n.most_common():
    p("Identification", "records found by route: " + k, v, "a record can be found by several routes")
p("Identification", "records found, sum over routes", sum(route_n.values()))
p("Identification", "duplicates removed (same accession found by several routes)", sum(route_n.values()) - len(S1))
p("Identification", "unique dataset records screened", len(S1))
p("Screen 1 (title, summary, record metadata)", "excluded", s1_dec["EXCL"], "; ".join(f"{k} {v}" for k, v in s1_codes.most_common()))
p("Screen 1 (title, summary, record metadata)", "linked to another record (LINK)", s1_dec["LINK"])
p("Screen 1 (title, summary, record metadata)", "controlled access: sought, not retrieved (PEND)", s1_dec["PEND"],
  "; ".join(f"{k} {v}" for k, v in pend.most_common()))
p("Screen 1 (title, summary, record metadata)", "passed to Screen 2 (INCL + UNC)", len(s1_pass), f"INCL {s1_dec['INCL']}, UNC {s1_dec['UNC']}")
for k, v in sorted(s2cat.items(), key=lambda kv: -kv[1]):
    p("Screen 2 (sample metadata)", k, v, "; ".join(f"{a} {b}" for a, b in s2_excl_codes.items()) if k == "hand review: EXCL" else "")
p("Screen 3 (papers and files)", "records assessed", len(s3_rec))
for k in ("INCL", "UNC", "EXCL"):
    p("Screen 3 (papers and files)", "records " + k, s3_dec.get(k, 0))
p("Included", "records included (INCL)", len(inc_ids))
p("Included", "independence groups with an INCL smoking cell", len(inc_groups_smk))
p("Included", "independence groups with an INCL AD cell", len(inc_groups_ad))
p("Included", "records still uncertain (UNC, to resolve in P3)", s3_dec.get("UNC", 0))
write(HERE + "S2_prisma.tsv", P, ["stage", "item", "n", "note"])
write(HERE + "S2_screen2_disposition.tsv", S2DISP, ["id", "database", "screen1", "screen2"])


# ---------------------------------------------------------------- PRISMA flow diagram (SVG)
def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def box(x, y, w, h, lines, bold=False, fill="#ffffff"):
    out = [f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="3" fill="{fill}" stroke="#333" stroke-width="1"/>']
    for k, ln in enumerate(lines):
        wt = ' font-weight="bold"' if (bold and k == 0) else ""
        out.append(f'<text x="{x + 8}" y="{y + 18 + 15 * k}" font-size="12"{wt}>{esc(ln)}</text>')
    return out


def arrow(x1, y1, x2, y2):
    return [f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#333" stroke-width="1.2" marker-end="url(#a)"/>']


get = {(r["stage"], r["item"]): r["n"] for r in P}
s2 = {k: v for k, v in s2cat.items()}
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="980" height="900" font-family="Arial, Helvetica, sans-serif">',
       '<defs><marker id="a" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#333"/></marker></defs>',
       '<rect width="980" height="900" fill="#fff"/>',
       '<text x="20" y="28" font-size="16" font-weight="bold">PRISMA 2020 flow: human datasets (ND-AD, stage 2)</text>']
L, R_, W, W2 = 20, 520, 440, 440
top = [f"Records found by {len(route_n)} routes: {sum(route_n.values())}",
       "(GEO queries and sample searches, Europe PMC accession",
       "mining, ArrayExpress / BioStudies, OmicsDI, SRA BioSample,",
       "NGDC, CNGBdb, Expression Atlas, P0 key series)"]
svg += box(L, 50, W, 85, ["Identification"] + top, bold=True, fill="#eef3fb")
svg += box(R_, 50, W2, 80, ["Removed before screening", f"Duplicate accessions across routes: {sum(route_n.values()) - len(S1)}"], bold=True)
svg += arrow(L + W, 90, R_, 90)
svg += box(L, 160, W, 50, ["Screen 1: records screened", f"{len(S1)} unique dataset records"], bold=True, fill="#eef3fb")
svg += arrow(L + W / 2, 135, L + W / 2, 160)
ex_lines = [f"Excluded: {s1_dec['EXCL']}"] + ["  " + ", ".join(f"{k} {v}" for k, v in list(s1_codes.most_common())[i:i + 4])
                                                for i in range(0, len(s1_codes), 4)]
svg += box(R_, 150, W2, 40 + 15 * len(ex_lines), ["Screen 1 outcome"] + ex_lines + [f"Linked to another record: {s1_dec['LINK']}"], bold=True)
svg += arrow(L + W, 185, R_, 185)
svg += box(R_, 280, W2, 50, ["Sought but not retrieved (controlled access)",
                              f"{s1_dec['PEND']}: " + ", ".join(f"{k} {v}" for k, v in pend.most_common())], bold=True)
svg += box(L, 270, W, 50, ["Screen 2: sample metadata", f"{len(s1_pass)} records (INCL {s1_dec['INCL']}, UNC {s1_dec['UNC']})"],
           bold=True, fill="#eef3fb")
svg += arrow(L + W / 2, 210, L + W / 2, 270)
svg += arrow(L + W / 2 + 60, 240, R_, 305)
s2lines = [f"{v}: {k}" for k, v in sorted(s2.items(), key=lambda kv: -kv[1]) if not k.startswith("hand review: INCL")
           and not k.startswith("hand review: UNC") and not k.startswith("added")]
wrapped = []
for ln in s2lines:
    while len(ln) > 62:
        cut = ln.rfind(" ", 0, 62)
        wrapped.append(ln[:cut])
        ln = "    " + ln[cut + 1:]
    wrapped.append(ln)
svg += box(R_, 350, W2, 30 + 15 * len(wrapped), ["Screen 2 outcome (not passed on)"] + wrapped, bold=True)
svg += arrow(L + W, 295, R_, 370)
n3 = len(s3_rec)
svg += box(L, 520, W, 65, ["Screen 3: papers and files", f"{n3} records (Screen 2 INCL {s2.get('hand review: INCL', 0)}, "
                                                          f"UNC {s2.get('hand review: UNC', 0)},",
                            f"added by hand {s2.get('added by hand at Screen 3', 0)})"], bold=True, fill="#eef3fb")
svg += arrow(L + W / 2, 320, L + W / 2, 520)
svg += box(R_, 520, W2, 50, ["Screen 3 outcome", f"Excluded: {s3_dec.get('EXCL', 0)}; uncertain (UNC, to resolve in P3): {s3_dec.get('UNC', 0)}"],
           bold=True)
svg += arrow(L + W, 550, R_, 545)
svg += box(L, 630, W, 95, ["Included", f"{len(inc_ids)} records (INCL)",
                           f"{len(inc_groups_smk)} independence groups with a smoking cell",
                           f"{len(inc_groups_ad)} independence groups with an AD cell",
                           "Units: donors; cells: contrast x tissue x data kind"], bold=True, fill="#e8f5e9")
svg += arrow(L + W / 2, 585, L + W / 2, 630)
svg += [f'<text x="20" y="{770 + 15 * k}" font-size="11" fill="#555">{esc(t)}</text>' for k, t in enumerate([
    "Built by S2_build.py from S2_screen1.tsv, S2_screen2_hand.tsv, S2_screen3_hand.tsv and the S2b sample audit (metadata only).",
    "Codes: HX01 not human; HX02 off topic; HX03 in vitro; HX04 prenatal or passive exposure; HX05 tissue out of scope;",
    "HX06 no comparison group; HX07 fewer than 2 donors per group; HX09 assay out of scope; HX11 no labels.",
    "One reviewer for Screens 1 to 3 (protocol 7; reported as a limitation)."])]
svg.append("</svg>")
open(HERE + "S2_prisma.svg", "w").write("\n".join(svg))

# ---------------------------------------------------------------- summary
lines = [f"S2 build: {len(MAP)} map rows, {len(MAP_IDS)} records, {len(set(GROUP.values()))} independence groups, {len(CELL_ROWS)} cell rows,"
         f" {len(GATE)} gate rows"]
lines.append("Gate (bulk):")
for g in GATE:
    if g["data_class"] == "bulk" and (g["smoking_groups_with_UNC"] and g["AD_groups_with_UNC"]):
        lines.append(f"  {g['tissue']}: {g['level']} (SMK-CN only: {g['level_SMK_CN_only']}; if UNC confirmed: {g['level_if_UNC_confirmed']});"
                     f" smoking INCL {g['smoking_groups_INCL']} / clean>=20 {g['smoking_groups_clean20']} / with UNC {g['smoking_groups_with_UNC']};"
                     f" AD INCL {g['AD_groups_INCL']} / clean>=20 {g['AD_groups_clean20']}")
lines.append("Screen 2 disposition: " + "; ".join(f"{k} {v}" for k, v in sorted(s2cat.items(), key=lambda kv: -kv[1])))
open(HERE + "S2_build_summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# ---------------------------------------------------------------- workbook
try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("openpyxl not installed: TSV outputs written, workbook skipped")

wb = Workbook()
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
HEAD = PatternFill("solid", fgColor="DDE7F3")


def sheet(title, rows, cols, widths=None, note=None):
    ws = wb.create_sheet(title)
    r0 = 1
    if note:
        ws.cell(1, 1, note).font = Font(name="Arial", size=10, italic=True)
        r0 = 3
    for j, c in enumerate(cols, 1):
        cell = ws.cell(r0, j, c)
        cell.font, cell.fill = BOLD, HEAD
    for i, r in enumerate(rows, r0 + 1):
        for j, c in enumerate(cols, 1):
            v = r.get(c, "")
            if isinstance(v, str) and re.fullmatch(r"-?\d+", v) and len(v) < 10:
                v = int(v)
            ws.cell(i, j, v).font = FONT
    ws.freeze_panes = ws.cell(r0 + 1, 1)
    ws.auto_filter.ref = f"A{r0}:{get_column_letter(len(cols))}{r0 + len(rows)}"
    for j, c in enumerate(cols, 1):
        width = (widths or {}).get(c) or min(60, max(10, len(c) + 2, *(len(str(r.get(c, ""))) + 1 for r in rows[:300])))
        ws.column_dimensions[get_column_letter(j)].width = width
    return ws


readme = wb.active
readme.title = "README"
text = [
    ("ND-AD human arm: stage 2 (P2) workbook", True),
    ("Protocol ND-AD v1.6; criteria analysis/human/stage2/S2_criteria.md v1.1. Metadata only: no expression values were opened.", False),
    ("Built by analysis/human/stage2/S2_build.py from the TSV files of the same folder. Edit the TSV inputs, not this workbook.", False),
    ("", False),
    ("Sheets", True),
    ("Gate: protocol 5.3 per tissue, counted in independence groups (bulk mRNA; miRNA rows are cell M1).", False),
    ("Analysis_cells: one row per contrast x tissue x data kind x independence group, with the provisional role (5.4).", False),
    ("Independence_groups: donor sets; two accessions are not two cohorts.", False),
    ("Screen3_decisions: the final hand decisions (one row per record and cell).", False),
    ("Cell_map: hand-reviewed map of each decision row to tissue, data kind and donors.", False),
    ("PRISMA: counts for the PRISMA 2020 flow (diagram in S2_prisma.svg).", False),
    ("Screen2_disposition: Screen 2 outcome of every record that passed Screen 1.", False),
    ("Controlled_access: PEND records (dbGaP, EGA, Synapse, GSA-Human, CNGBdb) for access requests.", False),
    ("Tobacco: tobacco-industry matches (D-25).", False),
    ("Search_log: S2a routes and the GEO streams of Appendix A.", False),
    ("", False),
    ("Definitions", True),
    ("Contrasts: SMK-CN current v never; SMK-CNC current v non-current; SMK-CF current v former; SMK-EN ever v never; "
     "AD-C AD v controls; AD-MCI MCI v controls; AD-PATH pathology stage (no control arm).", False),
    ("Decisions: INCL included; UNC uncertain (resolve in P3); roles: D discovery, R replication, T test, U undecided (UNC), "
     "S sensitivity only (CONFOUNDED).", False),
    ("Provisional roles: default rule of protocol 5.4 applied to INCL groups ordered by effective size (within-control arm for "
     "STUDYFOCUS records), in the order D, T, D, T, R, then D. Final roles are fixed in the SAP (P3).", False),
    ("clean_20: INCL, not CONFOUNDED, and at least 20 donors in the smaller arm (the within-control arms for STUDYFOCUS records).", False),
    ("Gate levels: Level 2 = at least 2 independent INCL groups for smoking (SMK-CN or SMK-CNC) and for AD-C in the same tissue; "
     "Level 1 = at least one clean_20 group for each; otherwise below Level 1 (exploratory).", False),
]
for i, (t, b) in enumerate(text, 1):
    readme.cell(i, 1, t).font = BOLD if b else FONT
readme.column_dimensions["A"].width = 150
for i in range(1, len(text) + 1):
    readme.cell(i, 1).alignment = Alignment(wrap_text=True, vertical="top")

sheet("Gate", GATE, GATE_COLS, note="Protocol 5.3, metadata only. 'with_UNC' counts show what is reachable if the UNC records are confirmed in P3.")
sheet("Analysis_cells", CELL_ROWS, CELL_COLS, widths={"role_note": 70, "map_basis": 45, "within_controls": 40},
      note="Provisional roles (protocol 5.4); the SAP (P3) fixes them before DE.")
sheet("Independence_groups", GROUP_ROWS, ["group", "n_records", "records", "cells", "basis"], widths={"basis": 90, "cells": 70, "records": 50})
s3cols = list(S3[0].keys())
sheet("Screen3_decisions", S3, s3cols, widths={"note": 90, "smoking_source": 50, "smoking_definition": 50, "diagnosis_criteria": 50,
                                               "papers": 40, "flags": 30, "within_controls": 40})
sheet("Cell_map", MAP, list(MAP[0].keys()))
sheet("PRISMA", P, ["stage", "item", "n", "note"], widths={"item": 90, "note": 80, "stage": 42})
sheet("Screen2_disposition", S2DISP, ["id", "database", "screen1", "screen2"], widths={"screen2": 100})
sheet("Controlled_access", [r for r in S1 if r["decision"] == "PEND"], ["id", "database", "found_by", "reason", "cells", "title"],
      widths={"title": 90, "reason": 50})
if os.path.exists(HERE + "S3_tobacco.tsv"):
    tob = read(HERE + "S3_tobacco.tsv")
    if tob:
        sheet("Tobacco", tob, list(tob[0].keys()), widths={k: 50 for k in tob[0]})
log = read(HERE + "S2a_search_log.tsv")
streams = read(UP + "H0_streams.tsv")
for s in streams:
    log.append(dict(route=s["stream"], database="GEO (E-utilities)", date_run=s["date_run"], filters="Appendix A data-type filter",
                    count=s["count"], retrieved=s["retrieved"], query=s["query"]))
sheet("Search_log", log, ["route", "database", "date_run", "filters", "count", "retrieved", "query"], widths={"query": 100})
wb.save(HERE + "ND-AD_human_stage2_workbook.xlsx")
print("workbook written")
