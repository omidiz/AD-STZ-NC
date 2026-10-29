"""Compact Screen 2 review sheets: per record, constant metadata + a group table (varying sample fields x counts).
Screening aid only — the group table is computed from deposited metadata and never decides eligibility by itself.
Usage: python3 summarize.py <out_dir> [batch_size]
  writes <out_dir>/s2_NN.txt (records ordered by candidate group and Screen 1 decision) and s2_index.tsv
"""
import os, re, sys
from collections import Counter, OrderedDict
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
INV = HERE + "../../inventory/ND-AD_Inventory_v1.xlsx"
PRIOR_ACC = {"PMID:39289039": "PRJDB17923", "PMID:39574597": "PRJNA1175674", "PRJNA910147": "PRJNA910147", "CRA007157": "PRJCA009953",
             "PRJCA074229": "PRJCA074229", "CRA016632": "PRJCA026298", "PRJNA1521358": "PRJNA1521358", "PRJNA1533848": "PRJNA1533848",
             "PMID:42843638": "PRJNA1458337"}
IDKEY = re.compile(r"\b(id|ids|replicate|rep|animal|mouse|mice|rat|subject|individual|sample|barcode|well|plate|lane|run|flowcell|"
                   r"library|cell ?id|index|number|no\.?|name|label|code|tag|i7|i5|umi|position|cell barcode)\b", re.I)
SC = re.compile(r"single cell|single-cell|single nucle|scRNA|snRNA|10x|smart-?seq|drop-?seq|mars-?seq", re.I)

def parse_char(s):
    d = OrderedDict()
    for i, part in enumerate([p for p in str(s).split(" || ") if p.strip()]):
        k, sep, v = part.partition(":")
        k, v = (k.strip().lower(), v.strip()) if sep and len(k) <= 60 else (f"char{i + 1}", part.strip())
        k0, j = k, 2
        while k in d: k = f"{k0}#{j}"; j += 1
        d[k] = v
    return d

def title_pattern(t):
    t = re.sub(r"GSM\d+", "", str(t))
    t = re.sub(r"(?i)([-_ .]?(rep|replicate|r|s|n|m|f|#|mouse|rat|animal|sample|no\.?)?[-_ .]?\d+)+$", "", t.strip())
    return re.sub(r"\d+", "#", t).strip(" -_.") or "(numeric)"

def group_table(recs, extra_keys=("molecule", "lib_strategy", "lib_source", "platform")):
    """recs: list of dicts (field -> value). Returns constant dict, varying keys, combo counter, id-like keys."""
    n = len(recs)
    keys = list(OrderedDict.fromkeys(k for r in recs for k in r))
    vals = {k: [r.get(k, "") for r in recs] for k in keys}
    const = OrderedDict((k, v[0]) for k, v in vals.items() if len(set(v)) == 1 and v[0])
    vary = [k for k, v in vals.items() if len(set(v)) > 1]
    idlike = [k for k in vary if (len(set(vals[k])) == n and n >= 6) or (IDKEY.search(k) and len(set(vals[k])) > max(3, n / 2))]
    vary = [k for k in vary if k not in idlike]
    combos = Counter(" | ".join(f"{vals[k][i]}" for k in vary) for i in range(n)) if vary else Counter()
    return const, vary, combos, idlike

def fmt_groups(recs, titles, max_combos=24):
    const, vary, combos, idlike = group_table(recs)
    out = []
    if const: out.append("const: " + "; ".join(f"{k}={v[:70]}" for k, v in const.items())[:900])
    if vary and len(combos) <= max_combos:
        out.append("groups [" + " | ".join(vary) + "]:")
        out += [f"   {c[:230]} : {m}" for c, m in sorted(combos.items(), key=lambda x: x[0])]
    elif vary:
        out.append(f"groups: {len(combos)} combos over [" + " | ".join(vary) + "]; per key:")
        for k in vary:
            vc = Counter(r.get(k, "") for r in recs)
            out.append(f"   {k}: " + "; ".join(f"{v[:60]}={m}" for v, m in vc.most_common(14)) + (f" … ({len(vc)} values)" if len(vc) > 14 else ""))
    else:
        tp = Counter(title_pattern(t) for t in titles)
        if 1 < len(tp) <= max_combos:
            out.append("no varying characteristics; title patterns:")
            out += [f"   {p[:120]} : {m}" for p, m in sorted(tp.items())]
        else:
            out.append("no varying characteristics; titles: " + "; ".join(str(t)[:50] for t in titles[:12]) + (" …" if len(titles) > 12 else ""))
    if idlike: out.append("per-sample keys: " + ", ".join(idlike))
    return out

def geo_block(s, g, c):
    recs = []
    for _, r in g.iterrows():
        d = parse_char(r.char)
        if r.char2: d.update({"ch2 " + k: v for k, v in parse_char(r.char2).items()})
        if not any(k in d for k in ("tissue", "source")): d["source"] = r.source
        else: d["source_name"] = r.source
        for k in ("molecule", "lib_strategy", "lib_source", "platform"):
            if r[k]: d[k] = r[k]
        recs.append(d)
    sc = bool(SC.search(" ".join([s.title, s.design, " ".join(g.lib_source.unique())])))
    head = (f"## {c.Record_ID} | {s.organisms} | {s.type} | GSM={s.n_gsm} | {s.platforms} | PMID {s.pubmed or '-'}"
            f"{' | SC/per-cell?' if sc or s.n_gsm > 400 else ''}")
    lines = [head, f"S1: {c.Screen1_decision} — {c.Class} | {c.Tissue_exact} | {c.ND_tier} | {c.Screen1_note[:220]}",
             f"T: {s.title[:250]}", f"Design: {s.design[:420]}" if s.design else f"Summary: {s.summary[:420]}",
             f"Files: {s.suppl[:300] or '-'} | SRA: {'yes' if s.sra else 'no'}"
             + (f" | SuperSeries of {s.superseries_of[:80]}" if s.superseries_of else "") + (f" | SubSeries of {s.subseries_of}" if s.subseries_of else "")]
    lines += fmt_groups(recs, list(g.title))
    return lines

def nongeo_block(c, g):
    recs, titles = [], []
    for _, r in g.iterrows():
        d = parse_char(r["attrs"]) if r["attrs"] else OrderedDict()
        for k in ("lib_strategy", "lib_source", "lib_selection", "platform", "organism"):
            if r.get(k): d[k] = r[k]
        recs.append(d); titles.append(r.sample_name or r.title)
    units = g.unit.nunique()
    lines = [f"## {c.Record_ID} | {c.Repository} | {c.Organism} | assays={len(g)} units={units} | {c.Data_type[:60]}",
             f"S1: {c.Screen1_decision} — {c.Class} | {c.Tissue_exact} | {c.ND_tier} | {c.Screen1_note[:220]}",
             f"T: {c.Title[:250]}", f"Desc: {str(c.get('Description', ''))[:500]}"]
    lines += fmt_groups(recs, titles)
    tp = Counter(title_pattern(t) for t in titles)
    if len(tp) <= 24 and len(tp) > 1: lines.append("name patterns: " + "; ".join(f"{p[:40]}={m}" for p, m in sorted(tp.items())))
    return lines

if __name__ == "__main__":
    out, bs = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 40
    os.makedirs(out, exist_ok=True)
    nc = pd.read_excel(INV, sheet_name="New_Candidates", dtype=str).fillna("")
    ng = pd.read_excel(INV, sheet_name="NonGEO_Screening", dtype=str).fillna("")
    nc = nc.merge(ng[["Record_ID", "Description"]], on="Record_ID", how="left").fillna("")
    only = os.environ.get("S2_ONLY", "")          # "nongeo" -> review sheets for records outside GEO only
    if only == "nongeo":
        S = pd.DataFrame(columns=["GSE", "n_gsm"]).set_index("GSE"); G = pd.DataFrame(columns=["GSE"])
        nc = nc[nc.Repository != "GEO"]
    else:
        S = pd.read_csv(HERE + "geo_series.tsv", sep="\t", dtype=str).fillna("").set_index("GSE")
        S["n_gsm"] = S.n_gsm.astype(int)
        G = pd.read_csv(HERE + "geo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
    if only == "geo":
        nc = nc[nc.Repository == "GEO"]; N = pd.DataFrame(columns=["record"])
    else:
        N = pd.read_csv(HERE + "nongeo_samples.tsv.gz", sep="\t", dtype=str).fillna("")
    blocks, idx = [], []
    for _, c in nc.iterrows():
        if c.Repository == "GEO":
            b = geo_block(S.loc[c.Record_ID], G[G.GSE == c.Record_ID], c)
        else:
            b = nongeo_block(c, N[N.record == c.Record_ID])
        blocks.append((c.Cand_ID, c.Record_ID, "\n".join(b)))
    # prior (v19) rodent candidates — reviewed in the last batch(es), with their step-1 data
    pc = pd.read_excel(INV, sheet_name="Prior_Candidates", dtype=str).fillna("")
    pc = pc[~pc.Species.str.contains("Homo")]
    for _, p in pc.iterrows():
        c = pd.Series({"Cand_ID": p.Cand_ID, "Record_ID": p.Record_ID, "Repository": "Prior (v19)", "Organism": p.Species,
                       "Data_type": p.Assay, "Title": p.Rescreen_note[:250], "Description": p["Data_Availability (v19)"],
                       "Screen1_decision": p["Decision_v1.3"], "Class": p["Class_v1.3"], "Tissue_exact": p.Tissue_exact,
                       "ND_tier": p.ND_tier, "Screen1_note": f"v19 n: ctrl {p['N_Control (v19)']} / exposed {p['N_Exposed (v19)']}; "
                                                             f"{p.Contact_Log_Ref}; {p.Next_step}"})
        gse = re.findall(r"GSE\d+", p.Record_ID)
        acc = PRIOR_ACC.get(p.Record_ID, "")
        if (only == "nongeo" and gse) or (only == "geo" and not gse):
            continue
        if gse and gse[0] in S.index:
            b = geo_block(S.loc[gse[0]], G[G.GSE == gse[0]], c)
        elif acc:
            b = nongeo_block(c.rename({"Record_ID": "Record_ID"}), N[N.record == acc]); b[0] = b[0].replace("## ", f"## [{acc}] ")
        else:
            b = [f"## {p.Record_ID} | Prior (v19) | {p.Species} | no public sample-level accession",
                 f"S1: {c.Screen1_decision} — {c.Class} | {c.Tissue_exact} | {c.ND_tier} | {c.Screen1_note[:220]}",
                 f"Data (v19): {p['Data_Availability (v19)'][:300]}", f"Note: {p.Rescreen_note[:300]}"]
        blocks.append((p.Cand_ID, p.Record_ID, "\n".join(b)))
    # skip records that already have a Screen 2 decision (s2_*.py); new batches continue the numbering
    import glob, importlib.util
    done, last = set(), 0
    for f in glob.glob(HERE + "s2_*.py"):
        m = re.search(r"s2_(\d+)\.py$", f)
        if m: last = max(last, int(m.group(1)))
        sp = importlib.util.spec_from_file_location("m", f); mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
        done |= set(mod.D)
    blocks = [b for b in blocks if b[1] not in done]
    for i in range(0, len(blocks), bs):
        k = last + i // bs + 1
        with open(f"{out}/s2_{k:02d}.txt", "w") as f:
            f.write("\n\n".join(b for _, _, b in blocks[i:i + bs]) + "\n")
        idx += [{"batch": f"s2_{k:02d}", "Cand_ID": a, "Record_ID": r} for a, r, _ in blocks[i:i + bs]]
    pd.DataFrame(idx).to_csv(f"{out}/s2_index.tsv", sep="\t", index=False)
    print(len(blocks), "records in", (len(blocks) + bs - 1) // bs, "batches")
