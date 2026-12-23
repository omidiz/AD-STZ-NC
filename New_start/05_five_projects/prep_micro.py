"""Five-project stage, revision of 2026-12-13 (supervisor): the three microarray series, from their GEO series matrices
(the normalised values the authors deposited; as GEO2R). Downloads the series matrix of each series and writes
work/micro_<GSE>_expr.tsv.gz (probe x sample) and work/micro_<GSE>_samples.tsv (GSM, title, group, region).
  GSE181547  Affymetrix MTA 1.0 (GPL20775), nucleus accumbens, C57BL/6J and DBA/2J, chronic nicotine (minipump 14 d) or withdrawal
             (24 h) v saline. Used: C57BL/6J chronic nicotine v chronic saline (5 v 6), the arm that matches PRJNA1177499 (C57BL/6 NAc)
  GSE66451   Affymetrix Mouse Gene 2.0 ST (GPL16570), lateral and medial habenula, nicotine self-administration 44 d v control:
             1 array per group and region (no replicates)
  GSE6388    Affymetrix MG-U74Av2 (GPL81), neocortex and hippocampus, juvenile C57BL/6N, nicotine 10 mg/kg i.p. x3 (one day),
             tissue one week later; saline 6, nicotine 6 per region (the kainate group is not used); MAS5 values
Run from the repository root:  python New_start/05_five_projects/prep_micro.py"""
import gzip
import io
import os
import re
import urllib.request

import pandas as pd

W = "New_start/05_five_projects/work/"; os.makedirs(W, exist_ok=True)

def series_matrix(gse):
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{gse}_series_matrix.txt.gz"
    raw = gzip.decompress(urllib.request.urlopen(url, timeout=300).read()).decode("utf-8", "replace").splitlines()
    meta = {}
    for l in raw:
        if l.startswith("!Sample_"):
            k, *v = l.split("\t"); meta.setdefault(k, []).append([x.strip('"') for x in v])
    a = raw.index("!series_matrix_table_begin"); b = raw.index("!series_matrix_table_end")
    X = pd.read_csv(io.StringIO("\n".join(raw[a + 1:b])), sep="\t", index_col=0)
    X.index = X.index.astype(str)
    return X, meta

for gse in ("GSE181547", "GSE66451", "GSE6388"):
    X, m = series_matrix(gse)
    S = pd.DataFrame({"GSM": m["!Sample_geo_accession"][0], "Title": m["!Sample_title"][0]})
    if gse == "GSE181547":
        t = S.Title.str.extract(r"^(\S+) (chronic|withdrawal) (nicotine|saline|slaine) mouse")
        S["Region"] = "NAc"; S["Group"] = t[0] + " " + t[1] + " " + t[2].replace({"slaine": "saline"})
    elif gse == "GSE66451":
        S["Region"] = S.Title.str.extract(r"^(Lateral|Medial) habenula")[0].map({"Lateral": "LHb", "Medial": "MHb"})
        S["Group"] = S.Title.str.contains("nicotine").map({True: "Nicotine", False: "Control"})
    else:
        t = S.Title.str.extract(r"^(Saline control|Kainate|Nicotine)-(neocortex|hippocampus)")
        S["Group"] = t[0].replace({"Saline control": "Saline"}); S["Region"] = t[1]
    S["Sample"] = S.Group.str.replace(" ", "_") + "_" + S.Region + "_" + S.groupby(["Region", "Group"]).cumcount().add(1).astype(str)
    X = X[S.GSM.tolist()]
    X.index.name = "ID"
    X.to_csv(W + f"micro_{gse}_expr.tsv.gz", sep="\t")
    S.to_csv(W + f"micro_{gse}_samples.tsv", sep="\t", index=False)
    print(gse, X.shape, "value range", round(float(X.min().min()), 2), "-", round(float(X.max().max()), 2))
    print(S.groupby(["Region", "Group"]).size().to_string())
