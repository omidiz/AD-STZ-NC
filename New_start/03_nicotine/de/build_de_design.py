"""DEG stage of the nicotine side (new start, 2026-11-19): the list of analyses and the per-sample covariates, from the QC decisions.
Decisions of the researcher (2026-11-19, after the QC report):
  a. smokingMouse: the five samples flagged by our QC and by the authors' own QC (4053, 4060, 4063, FE1P3, FE3P2) are left out of the
     main analysis; all samples in a sensitivity analysis; pregnancy and sequencing flowcell as covariates.
  b. PRJNA342656: all 12 samples; age as covariate (nicotine compared within each age); each age also on its own; one sensitivity
     analysis without 7M-2.
  c. all other samples kept (PRJDB17923, PRJNA1533848 incl. NW4, PRJNA873087).
Decision of the supervisor (2026-11-22): PRJNA1533848 withdrawal samples (NW, SW) are not needed; only nicotine v its own control
(CPP: N v S). The two withdrawal analyses are kept in the table with Set = "removed ..." and are not used further.
Covariates fixed before any differential-expression result: sex where it varies and is not equal to the group (PRJDB17923, PRJNA873087
DKO); none where it is constant or equal to the group (PRJNA1533848, PRJNA873087 WT); pregnancy + flowcell (smokingMouse); age
(PRJNA342656). The R script drops a covariate only if the design is not of full rank, and reports it.
Run from the repository root:   python New_start/03_nicotine/de/build_de_design.py
Outputs: New_start/03_nicotine/de/de_analyses.tsv (one row per analysis) and de_samples.tsv (one row per sample: covariates)."""
import pandas as pd

NIC = "New_start/03_nicotine/"
q = pd.read_csv(NIC + "results/qc/qc_samples.tsv", sep="\t", dtype=str).fillna("")
cd = pd.read_csv(NIC + "results/qc/smokingmouse_coldata.tsv", sep="\t", dtype=str)
cd["Sample"] = cd.SAMPLE_ID.str.replace("Sample_", "", regex=False)
fc = dict(zip(cd.Sample, cd.flowcell)); preg = dict(zip(cd.Sample, cd.Pregnancy))

S = q[["Comparison", "Group", "Sample", "Run"]].copy()
S["group"] = S.Group.map({"treated": "treated", "control": "control"})
sex_design = q.Sex.where(q.Sex.isin(["male", "female"]), "")
S["sex"] = sex_design.where(sex_design != "", q.Sex_from_data.replace({"unclear": "male"}))   # NW4: Y genes present -> male
S["pregnancy"] = [preg.get(s, "") if c.startswith("PRJNA1175674") else "" for s, c in zip(S.Sample, S.Comparison)]
S["flowcell"] = [fc.get(s, "") if c.startswith("PRJNA1175674") else "" for s, c in zip(S.Sample, S.Comparison)]
S["age"] = q.Age.str.extract(r"^(\d+) months")[0].fillna("").map(lambda a: f"{a}mo" if a else "")
S = S.drop(columns="Group")
S.to_csv(NIC + "de/de_samples.tsv", sep="\t", index=False)

OUT_SM_NIC = ["4053", "4060", "4063"]; OUT_SM_SMK = ["FE1P3", "FE3P2"]
A = [  # id, comparison, analysis set, covariates, samples left out, note
    ("HIP_CPP", "PRJNA1533848_HIP_CPP", "main", "", "", "all male"),
    ("HIP_withdrawal", "PRJNA1533848_HIP_withdrawal", "removed (supervisor 2026-11-22: only nicotine v its own control)", "", "", "all male (NW4 kept)"),
    ("PFC_CPP", "PRJNA1533848_PFC_CPP", "main", "", "", "all male"),
    ("PFC_withdrawal", "PRJNA1533848_PFC_withdrawal", "removed (supervisor 2026-11-22: only nicotine v its own control)", "", "", "all male (NW4 kept)"),
    ("mPFC_18d", "PRJDB17923_mPFC_18d", "main", "sex", "", "3 males + 3 females per group"),
    ("FCX_nicotine", "PRJNA1175674_FCX_nicotine", "main", "pregnancy+flowcell", ",".join(OUT_SM_NIC), "QC decision a"),
    ("FCX_nicotine_all", "PRJNA1175674_FCX_nicotine", "sensitivity", "pregnancy+flowcell", "", "all samples"),
    ("FCX_smoking", "PRJNA1175674_FCX_smoking", "main", "pregnancy+flowcell", ",".join(OUT_SM_SMK), "QC decision a"),
    ("FCX_smoking_all", "PRJNA1175674_FCX_smoking", "sensitivity", "pregnancy+flowcell", "", "all samples"),
    ("PFC_WT", "PRJNA873087_PFC_WT", "main", "", "", "sex equals group (4 F treated, 4 M control): no sex adjustment possible"),
    ("PFC_DKO", "PRJNA873087_PFC_DKO", "apart: nicotine within an AD model", "sex", "", "PS1/PS2 cDKO"),
    ("HIP_APPPS1", "PRJNA342656_HIP_APPPS1", "apart: nicotine within an AD model", "age", "", "QC decision b: nicotine within each age"),
    ("HIP_APPPS1_7mo", "PRJNA342656_HIP_APPPS1", "apart: per age", "", "18M+Nic-1,18M+Nic-2,18M+Nic-3,18M-1,18M-2,18M-3", "7 months only (3 v 3)"),
    ("HIP_APPPS1_18mo", "PRJNA342656_HIP_APPPS1", "apart: per age", "", "7M+Nic-1,7M+Nic-2,7M+Nic-3,7M-1,7M-2,7M-3", "18 months only (3 v 3)"),
    ("HIP_APPPS1_no7M2", "PRJNA342656_HIP_APPPS1", "apart: sensitivity", "age", "7M-2", "without 7M-2"),
]
D = pd.DataFrame(A, columns=["Analysis", "Comparison", "Set", "Covariates", "Leave_out", "Note"])
D["Tissue"] = D.Comparison.map(lambda c: "HIP" if "_HIP_" in c else "PFC")
D.to_csv(NIC + "de/de_analyses.tsv", sep="\t", index=False)
for _, r in D.iterrows():
    s = S[(S.Comparison == r.Comparison) & ~S.Sample.isin(r.Leave_out.split(","))]
    print(f"{r.Analysis:<18} {r.Set:<38} {(s.group == 'treated').sum():>2} v {(s.group == 'control').sum():<2}  ~ {r.Covariates or '-'} + group")
print(S[S.Comparison.str.startswith("PRJNA1175674")].groupby(["Comparison", "group", "pregnancy", "flowcell"]).size().to_string())
