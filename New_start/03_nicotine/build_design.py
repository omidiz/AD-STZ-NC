"""Step 1 (end), nicotine side: the design sheet of the mouse nicotine comparisons (hippocampus and prefrontal cortex), 2026-11-18.
For every comparison: the samples (treated v control), their runs, and the covariates the repositories give. Covariates the
repositories do not give (sex in three projects; pregnancy in smokingMouse) are read later on Kaggle (sex from Xist / Y genes;
pregnancy from the smokingMouse colData) and added then.
Inputs: the ENA run tables and BioSample attributes saved in New_start/01_datasets/sources_ENA_2026-11-18/ (no download here).
Run from the repository root:   python New_start/03_nicotine/build_design.py
Outputs: New_start/03_nicotine/Design_nicotine.xlsx (sheets Comparisons, Samples) and design_samples.tsv (read by the Kaggle code)."""
import csv, re
import pandas as pd

SRC = "New_start/01_datasets/sources_ENA_2026-11-18/"
OUT = "New_start/03_nicotine/"

def attr(p):
    return list(csv.DictReader(open(SRC + p + ".attr.tsv"), delimiter="\t"))

def kv(s, key):
    m = re.search(rf"(?:^|; ){re.escape(key)}=([^;]*)", s)
    return m.group(1).strip() if m else ""

rows = []   # one row per sample x comparison

def add(comp, group, sample, run, **cov):
    rows.append(dict(Comparison=comp, Group=group, Sample=sample, Run=run, **cov))

# --- PRJNA1533848: CPP (N v S) and withdrawal after CPP (NW v SW); HIP and PFC; the same animals give both regions
d = {r["name"]: r for r in attr("PRJNA1533848")}
for tis in ("HIP", "PFC"):
    for comp, case, ctrl in ((f"PRJNA1533848_{tis}_CPP", "N", "S"), (f"PRJNA1533848_{tis}_withdrawal", "NW", "SW")):
        for grp, pre in (("treated", case), ("control", ctrl)):
            for i in range(1, 7):
                n = f"{pre}{i}_{tis}"
                if n in d:
                    add(comp, grp, n, d[n]["run"], Animal=f"{pre}{i}", Sex="not reported (from data)", Age="not reported")

# --- PRJDB17923: mPFC, 18 days (the 3-day arm is out)
for r in attr("PRJDB17923"):
    m = re.match(r"([CD]\d)_(Male|Female)_18days_(Nicotine|Saline)$", r["title"])
    if m:
        add("PRJDB17923_mPFC_18d", "treated" if m.group(3) == "Nicotine" else "control", r["title"], r["run"],
            Animal=m.group(1), Sex=m.group(2).lower(), Age="8-10 weeks at start")

# --- PRJNA1175674 (smokingMouse): adult female frontal cortex; nicotine experiment and smoking experiment
for r in attr("PRJNA1175674"):
    a = r["attrs"]
    if "dev_stage=Adult" not in a or "tissue=Brain" not in a:
        continue
    iso = kv(a, "isolate")
    m = re.match(r"(Nicotine|Smoking)-exposure (experimental|control) group", iso)
    comp = "PRJNA1175674_FCX_nicotine" if m.group(1) == "Nicotine" else "PRJNA1175674_FCX_smoking"
    add(comp, "treated" if m.group(2) == "experimental" else "control", r["name"].replace("Sample_", ""), r["run"],
        Animal=r["name"].replace("Sample_", ""), Sex="female", Age="adult", Pregnancy="from smokingMouse colData (Kaggle)")

# --- PRJNA873087 (GSE211983): PFC, 11 months, nicotine in drinking water 3 months; WT (main) and PS1/2 cDKO (apart)
for r in attr("PRJNA873087"):
    m = re.match(r"(WT|DKO)-([NB])-(\d)$", r["title"])
    comp = "PRJNA873087_PFC_WT" if m.group(1) == "WT" else "PRJNA873087_PFC_DKO"
    add(comp, "treated" if m.group(2) == "N" else "control", r["title"], r["run"], Animal=r["title"],
        Sex="not in GEO (from data)", Age="11 months", Genotype="wild type" if m.group(1) == "WT" else "PS1/PS2 cDKO")

# --- PRJNA342656 (GSE86828): APP/PS1 hippocampus, nicotine minipump 14 d v saline, 7 and 18 months (labels from SRA)
for r in attr("PRJNA342656"):
    m = re.match(r"(7|18)M(\+Nic)?-(\d)$", r["title"])
    add("PRJNA342656_HIP_APPPS1", "treated" if m.group(2) else "control", r["title"], r["run"], Animal=r["title"],
        Sex="not in GEO (from data)", Age=f"{m.group(1)} months", Genotype="APP/PS1")

S = pd.DataFrame(rows).fillna("")
S["o"] = S.Group.map({"treated": 0, "control": 1})
S = S.sort_values(["Comparison", "o", "Sample"], kind="stable").drop(columns="o")

COMP = {  # comparison -> (tissue, analysis, exposure, covariates planned, notes)
    "PRJNA1533848_HIP_CPP": ("HIP", "main", "nicotine in a CPP paradigm (described as chronic); dose, route, duration not reported",
                             "sex if it varies (read from the data)", "the same animals as the PFC comparison"),
    "PRJNA1533848_HIP_withdrawal": ("HIP", "main", "withdrawal after the CPP paradigm; length not reported",
                                    "sex if it varies (read from the data)", "the same animals as the PFC comparison"),
    "PRJNA1533848_PFC_CPP": ("PFC", "main", "as HIP", "sex if it varies (read from the data)", ""),
    "PRJNA1533848_PFC_withdrawal": ("PFC", "main", "as HIP", "sex if it varies (read from the data)", ""),
    "PRJDB17923_mPFC_18d": ("PFC (mPFC)", "main", "0.5 mg/kg i.p. daily, 18 days; tissue 65 min after the last dose", "sex (3 males + 3 females per group)", ""),
    "PRJNA1175674_FCX_nicotine": ("PFC (frontal cortex)", "main", "1.5 mg/kg s.c. twice a day, 5 days a week, several weeks", "pregnancy (smokingMouse colData)", ""),
    "PRJNA1175674_FCX_smoking": ("PFC (frontal cortex)", "main", "chronic cigarette smoke v air", "pregnancy (smokingMouse colData)",
                                 "smoke is not pure nicotine; kept in the main analysis by the researcher's decision of 2026-11-18"),
    "PRJNA873087_PFC_WT": ("PFC", "main", "100 µg/mL in drinking water, 3 months (8 to 11 months of age)", "none possible if sex equals group",
                           "earlier finding: all nicotine mice female, all controls male (to be confirmed from the data)"),
    "PRJNA873087_PFC_DKO": ("PFC", "nicotine within an AD model (apart)", "as WT", "sex if it varies (read from the data)",
                            "PS1/PS2 cDKO background; analysed apart, like PRJNA342656 (researcher's decision of 2026-11-18)"),
    "PRJNA342656_HIP_APPPS1": ("HIP", "nicotine within an AD model (apart)", "s.c. minipump, 14 days", "age (7 and 18 months)",
                               "APP/PS1 only, no wild type; two 18-month labels corrected from SRA"),
}
C = []
for comp, (tis, role, exp, cov, note) in COMP.items():
    y = S[S.Comparison == comp]
    C.append(dict(Comparison=comp, Project=comp.split("_")[0], Tissue=tis, Analysis=role, Exposure=exp,
                  n_treated=(y.Group == "treated").sum(), n_control=(y.Group == "control").sum(), Covariates_planned=cov, Notes=note))
C = pd.DataFrame(C)

with pd.ExcelWriter(OUT + "Design_nicotine.xlsx") as w:
    C.to_excel(w, sheet_name="Comparisons", index=False)
    S.to_excel(w, sheet_name="Samples", index=False)
S.to_csv(OUT + "design_samples.tsv", sep="\t", index=False)
print(C[["Comparison", "Tissue", "Analysis", "n_treated", "n_control", "Covariates_planned"]].to_string())
print("samples", len(S), "runs", S.Run.nunique())
