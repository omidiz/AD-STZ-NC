"""Stage 2, Screen 1 (title, summary and automatic sample classification) for every human record (S2_criteria.md sections 2-3).
Rules, in order (the first that applies decides):
  1. a hand decision in S2_screen1_hand.tsv (id, decision, code, reason);
  2. a curation exclusion in ../H0c_curation.tsv;
  3. GEO and ArrayExpress records read by H0 / H0e, from H0c_disposition.tsv and H0c_cohorts.tsv:
       read error -> UNC; at least one cohort of a usable data kind (bulk, small RNA, single-cell, panel) -> INCL;
       gate cohorts of unusable kinds only -> EXCL HX09; no brain or blood samples -> EXCL HX05;
       labels present but one arm empty -> EXCL HX06; both arms present but fewer than 2 in one -> EXCL HX07;
       no smoking and no AD label -> EXCL HX11 (series with >= 20 brain/blood samples are listed for hand review instead);
       flagged for hand review in P0 -> UNC;
  4. S2a records not read by H0 / H0e / H0f: 'hand screen' -> UNC; controlled access -> PEND (listed); prefilter-rejected -> EXCL with
     the prefilter reason (HX01 not human, HX09 not expression, HX02 no topic word).
Output: S2_screen1.tsv (one row per record) and S2_screen1_summary.txt.
Run from the repository root after H0, H0e, H0c and S2a:  python3 -I analysis/human/stage2/S2_screen1.py"""
import collections, csv, gzip, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
HUM = os.path.dirname(HERE.rstrip("/")) + "/"
USABLE = ("bulk expression", "small RNA", "single-cell", "targeted panel")


def read(path):
    if not os.path.exists(path):
        return []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def main():
    hand = {r["id"]: r for r in read(HERE + "S2_screen1_hand.tsv")}
    cur = collections.defaultdict(list)
    for r in read(HUM + "H0c_curation.tsv"):
        cur[r["id"]].append(r)
    coh = collections.defaultdict(list)
    for r in read(HUM + "H0c_cohorts.tsv"):
        coh[r["id"]].append(r)
    out = []

    def put(i, db, route, dec, code, reason, title, cells="", basis="rule"):
        out.append({"id": i, "database": db, "found_by": route, "decision": dec, "code": code, "reason": reason, "cells": cells,
                    "basis": basis, "title": (title or "")[:160]})

    def cells_of(i):
        return "; ".join(sorted({f"{c['compartment']} | {c['condition']} | {c['kind']} ({c['group_a']} v {c['group_b']})" for c in coh[i]}))[:600]

    done = set()
    for r in read(HUM + "H0c_disposition.tsv"):
        i, d, t = r["GSE"], r["decision"], r["title"]
        done.add(i)
        bb = int(r["brain"] or 0) + int(r["blood"] or 0)
        if i in hand:
            h = hand[i]; put(i, "GEO", r["found_by"], h["decision"], h["code"], h["reason"], t, cells_of(i), "hand"); continue
        if d.startswith("read error"):
            put(i, "GEO", r["found_by"], "UNC", "", d, t); continue
        if d.startswith("excluded by hand"):
            code = "HX01" if re.search(r"mouse|rat\b", d) else "HX05" if re.search(r"kidney|buccal|lung", d) else "HX09" if re.search(r"array|mitochip", d, re.I) \
                else "HX02" if re.search(r"not alzheimer|dermatitis|pan-cancer|not an ad", d, re.I) else "HX03"
            put(i, "GEO", r["found_by"], "EXCL", code, d, t, basis="curation"); continue
        if d.startswith("in gate"):
            kinds = {c["kind"] for c in coh[i]}
            if any(k.startswith(USABLE) for k in kinds):
                put(i, "GEO", r["found_by"], "UNC" if r["hand_review"] else "INCL", "", "cohort(s) in the gate tables" +
                    (f"; hand review: {r['hand_review']}" if r["hand_review"] else ""), t, cells_of(i))
            else:
                put(i, "GEO", r["found_by"], "EXCL", "HX09", "only unusable data kinds: " + "; ".join(sorted(kinds)), t, cells_of(i))
            continue
        if r["hand_review"]:
            put(i, "GEO", r["found_by"], "UNC", "", f"{d}; hand review: {r['hand_review']}", t); continue
        if d.startswith("no brain or blood"):
            put(i, "GEO", r["found_by"], "EXCL", "HX05", d, t); continue
        if d.startswith("no smoking field and no AD"):
            if bb >= 20:
                put(i, "GEO", r["found_by"], "UNC", "", d + "; >= 20 brain/blood samples: hand review", t)
            else:
                put(i, "GEO", r["found_by"], "EXCL", "HX11", d + " (fewer than 20 brain/blood samples)", t)
            continue
        one_empty = bool(re.search(r"current\+ever 0|never\+non 0", d)) or bool(re.search(r"AD 0 v|control 0\b", d))
        put(i, "GEO", r["found_by"], "EXCL", "HX06" if one_empty else "HX07", d, t)
    for r in read(HUM + "H0e_studies.tsv"):
        i = r["accession"]; done.add(i)
        if i in hand:
            h = hand[i]; put(i, "ArrayExpress", r.get("queries", ""), h["decision"], h["code"], h["reason"], r["title"], cells_of(i), "hand"); continue
        kinds = {c["kind"] for c in coh[i]}
        if kinds and all(k.startswith("excluded") for k in kinds):  # curation exclusions (H0c_curation.tsv) apply to ArrayExpress too (fixed 2026-12-30)
            why = sorted(kinds)[0].split(":", 1)[-1].strip()
            code = "HX09" if re.search(r"methylation|genotyp|array", why, re.I) else "HX02" if re.search(r"not alzheimer|dermatitis|pan-cancer|not an ad", why, re.I) \
                else "HX01" if re.search(r"mouse|rat\b", why) else "HX05" if re.search(r"kidney|buccal|lung", why) else "HX03"
            put(i, "ArrayExpress", r.get("queries", ""), "EXCL", code, "excluded by hand: " + why, r["title"], basis="curation")
        elif coh[i]:
            put(i, "ArrayExpress", r.get("queries", ""), "INCL", "", "cohort(s) in the gate tables", r["title"], cells_of(i))
        elif int(r["brain"] or 0) + int(r["blood"] or 0) == 0:
            put(i, "ArrayExpress", r.get("queries", ""), "EXCL", "HX05", "no brain or blood samples", r["title"])
        elif r["smoking_keys"] or int(r["AD"] or 0) or int(r["control"] or 0):
            put(i, "ArrayExpress", r.get("queries", ""), "EXCL", "HX07", "labels present but fewer than 2 per arm in brain or blood", r["title"])
        else:
            put(i, "ArrayExpress", r.get("queries", ""), "EXCL", "HX11", "no smoking and no AD label in the SDRF", r["title"])
    for r in read(HUM + "H0f_projects.tsv"):
        i = r["bioproject"]
        if i in done:
            continue
        done.add(i)
        if i in hand:  # hand decisions apply to SRA projects too (fixed 2026-12-30)
            h = hand[i]; put(i, "SRA", "SRA BioSample", h["decision"], h["code"], h["reason"], r["example_title"], cells_of(i), "hand"); continue
        if coh[i] and not any(c["kind"].startswith(USABLE) for c in coh[i]):  # same data-kind check as GEO (fixed 2026-12-30)
            put(i, "SRA", "SRA BioSample", "EXCL", "HX09", "only unusable data kinds: " + "; ".join(sorted({c["kind"] for c in coh[i]})),
                r["example_title"], cells_of(i))
        elif coh[i]:
            put(i, "SRA", "SRA BioSample", "INCL", "", "cohort(s) in the gate tables", r["example_title"], cells_of(i))
        else:
            put(i, "SRA", "SRA BioSample", "EXCL", "HX07", "SRA BioSamples without GEO: fewer than 2 per arm or no expression library", r["example_title"])
    for r in read(HERE + "S2a_records.tsv"):
        i = r["accession"]
        if i in done or r["already_in"]:
            continue
        done.add(i)
        if i in hand:
            h = hand[i]; put(i, r["database"], r["routes"], h["decision"], h["code"], h["reason"], r["title"], basis="hand"); continue
        f, n = r["fed_to"], r["notes"]
        if f in ("H0", "H0e"):
            put(i, r["database"], r["routes"], "UNC", "", f"sent to {f} but not in its output (read failure?)", r["title"])
        elif f == "controlled-access list":
            put(i, r["database"], r["routes"], "PEND", "", "controlled access: data dictionary and access to be checked", r["title"])
        elif f == "hand screen":
            put(i, r["database"], r["routes"], "UNC", "", "found by S2a outside GEO/ArrayExpress: hand screening", r["title"])
        else:
            code = "HX01" if "no human samples" in n or "not human" in n else "HX09" if "not expression" in n else "HX02"
            put(i, r["database"], r["routes"], "EXCL", code, re.sub(r".*prefilter: ", "prefilter: ", n)[:200], r["title"])
    for i, h in hand.items():
        if i not in done:
            put(i, "", "hand", h["decision"], h["code"], h["reason"] + " (record not in the current H0 outputs)", "", basis="hand")
    cols = ["id", "database", "found_by", "decision", "code", "reason", "cells", "basis", "title"]
    with open(HERE + "S2_screen1.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out)
    c = collections.Counter(r["decision"] for r in out); x = collections.Counter(r["code"] for r in out if r["decision"] == "EXCL")
    txt = (f"Screen 1: {len(out)} records; " + ", ".join(f"{k} {v}" for k, v in c.most_common()) + "\nexclusion codes: " +
           ", ".join(f"{k} {v}" for k, v in sorted(x.items())) + f"\nhand decisions applied: {sum(r['basis'] == 'hand' for r in out)}\n")
    open(HERE + "S2_screen1_summary.txt", "w").write(txt); print(txt)


if __name__ == "__main__":
    sys.exit(main())
