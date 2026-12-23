"""Merge rodent search streams, de-duplicate by GSE, add keyword tags (screening aid only; not decisions)."""
import re, sys, pandas as pd
S = "2026-10-28_scoping/"
parts = [pd.read_csv(S + f, sep="\t", dtype=str) for f in
         ["E_rodent_AD_models.tsv", "E2_rodent_ICV_STZ_broad.tsv", "E3_rodent_Abeta_injection.tsv", "F_rodent_nicotine.tsv", "F2_rodent_smoke_vapour.tsv", "H2_miRNA_rodent.tsv", "PM_rodent_linked.tsv",
          "E4_rodent_AD_model_names.tsv", "H3_ncRNA_rodent_AD_model_names.tsv", "F3_rodent_nicotine_any_tissue.tsv",
          "H4_ncRNA_rodent_nicotine_any_tissue.tsv", "F4_rodent_smoke_any_tissue.tsv", "PMBP_rodent_GEO_linked.tsv",
          "E5_rodent_tau_seeding.tsv", "H5_ncRNA_rodent_tau_seeding.tsv"]]
d = pd.concat(parts, ignore_index=True).fillna("")
d = d[d.taxon.str.contains("Mus musculus|Rattus norvegicus")]
g = d.groupby("GSE").agg({"stream": lambda s: ";".join(sorted(set(s))), **{c: "first" for c in ["title", "taxon", "type", "n_samples", "platform", "pubdate", "pubmed", "summary"]}}).reset_index()

def has(t, pat): return bool(re.search(pat, t, re.I))
TISSUE = {"hippocampus": r"hippocamp|dentate gyrus|\bCA1\b|\bCA3\b", "PFC": r"prefrontal|\bmPFC\b|\bPFC\b|prelimbic|infralimbic|frontal cortex|orbitofrontal",
          "cortex(other/unspecified)": r"cortex|cortical|cortices", "entorhinal": r"entorhinal", "NAc/striatum": r"accumbens|striatum|striatal|caudate|putamen",
          "VTA/midbrain": r"ventral tegmental|\bVTA\b|substantia nigra|midbrain", "amygdala": r"amygdala", "habenula": r"habenula",
          "hypothalamus": r"hypothalam", "cerebellum": r"cerebell", "whole brain": r"whole brain|whole-brain|hemispher", "spinal cord": r"spinal cord",
          "retina/eye": r"retina|retinal|\beye\b", "blood/periphery": r"\bblood\b|serum|plasma|PBMC|liver|lung|heart|kidney|adipose|muscle|pancrea"}
MODEL = {"ICV-STZ": r"streptozotocin|\bSTZ\b", "APP/PS1": r"APP/?PS1|APPswe/?PS1|APP-PS1", "5xFAD": r"5x ?FAD|5XFAD", "3xTg": r"3x ?Tg",
         "Tg2576": r"Tg2576", "J20/TgCRND8/other APP": r"\bJ20\b|TgCRND8|PDAPP|APP23|APP\(?NL|App ?NL|NL-G-F|knock-?in", 
         "tau": r"P301S|P301L|rTg4510|PS19|\bhTau\b|tauopathy|\btau\b|MAPT", "APOE/TREM2 (risk gene)": r"APOE|ApoE|TREM2", "SAMP8/aging": r"SAMP8|senescence-accelerated"}
NIC = {"self-administration": r"self-?administ", "withdrawal": r"withdraw|abstinen|mecamylamine", "minipump": r"minipump|osmotic pump",
       "drinking water": r"drinking water|oral nicotine", "vapor/e-cig": r"vapo|e-cig|electronic cigarette|aerosol|smoke", "CPP": r"place preference|\bCPP\b",
       "acute": r"\bacute\b|single (dose|injection)", "chronic/repeated": r"chronic|repeated|daily"}
FLAG = {"in vitro/cells": r"cell line|cultured|culture|in vitro|organoid|iPSC|stem cell|primary neurons|BV-?2|HT22|SH-SY5Y|PC12|N2a",
        "developmental/parental": r"prenatal|perinatal|maternal|paternal|gestation|offspring|in utero|adolescent exposure of parents|F1 ",
        "systemic STZ/diabetes": r"diabet|insulin-deficien|(i\.p\.|intraperitoneal).{0,40}streptozotocin|streptozotocin.{0,40}(i\.p\.|intraperitoneal)",
        "single-cell/nucleus": r"single[- ]cell|single[- ]nucle|scRNA|snRNA|10x Genomics", "sorted cells": r"sorted|FACS|microglia|astrocyte|oligodendrocyte|neurons isolated",
        "ncRNA": r"miRNA|microRNA|small RNA|lncRNA|circRNA|tRNA-derived"}
for name, dic in [("tissue", TISSUE), ("model", MODEL), ("nicotine", NIC), ("flags", FLAG)]:
    g["tag_" + name] = [";".join(k for k, p in dic.items() if has(t + " " + s, p)) for t, s in zip(g.title, g.summary)]
g.loc[g.tag_tissue.str.contains("hippocampus|PFC|entorhinal|NAc|VTA|amygdala|habenula|hypothal|cerebell|whole brain"), "tag_tissue"] = \
    g.tag_tissue.str.replace(r"cortex\(other/unspecified\);?", "", regex=True).where(~g.tag_tissue.str.contains("PFC"), g.tag_tissue.str.replace(r";?cortex\(other/unspecified\)", "", regex=True))
g["nicotine_record"] = [has(t + " " + s, r"nicotin|tobacco|cigarette|smok|e-cig|vap(e|ing|our|or)") for t, s in zip(g.title, g.summary)]

old = pd.read_excel("/home/user/M2a_Dataset_Inventory_19.xlsx", sheet_name="Candidate_Datasets")
old["gse"] = old.GSE_ID.astype(str).str.extract(r"(GSE\d+)")[0]
om = old.dropna(subset=["gse"]).groupby("gse").Eligibility_Status.first()
g["old_inventory_v19"] = g.GSE.map(om).fillna("")
# also match v19 records registered by PMID (publication-level records) through GEO-linked PubMed IDs
old["pmid"] = old.GSE_ID.astype(str).str.extract(r"PMID:(\d+)")[0]
pm = old.dropna(subset=["pmid"]).set_index("pmid").GSE_ID
def by_pmid(s):
    hits = [pm[x] for x in str(s).split(";") if x in pm.index]
    return ("v19 " + "; ".join(sorted(set(hits)))) if hits else ""
g.loc[g.old_inventory_v19 == "", "old_inventory_v19"] = g.loc[g.old_inventory_v19 == "", "pubmed"].map(by_pmid)
for c in ["Screen1_decision", "Screen1_reason", "Species_verified", "Tissue_exact", "Class", "ND_tier", "N_control", "N_case", "Data_level", "Screen2_decision", "Screen2_reason", "Reviewer_notes"]:
    g[c] = ""
g = g.sort_values(["nicotine_record", "GSE"], ascending=[False, True])
g.to_csv(sys.argv[1], sep="\t", index=False)
print("unique rodent GSE:", len(g), "| nicotine-related:", g.nicotine_record.sum(), "| in old v19:", (g.old_inventory_v19 != "").sum())
print(g.tag_flags.str.split(";").explode().value_counts().to_string())
