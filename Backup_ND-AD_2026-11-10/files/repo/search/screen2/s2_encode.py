# Screen 2 — ENCODE4 MODEL-AD experiments (5xFAD). Each GEO record is one ENCODE experiment (one sex, 1–2 animals);
# WT counterparts are separate ENCODE records found by a targeted GEO/ENCODE search (2026-10-29; Search_Log).
# One representative record carries the cell; the other records of the same set are LINK (counted there).
WOLD = "cohort=ENCODE-Wold-5xFAD/CAST"
MORT = "cohort=ENCODE-Mortazavi-5xFAD"
L = lambda rep: ("LINK", "X10", "", [], f"Same ENCODE 5xFAD set (other sex/replicate pair) — counted under {rep}.")
D = {
"GSE219384": ("ELIG", "", "P", [f"P:HIP|Amyloid:5xFAD × CAST F1|B6CASTF1/J (ENCODE GSE219551, GSE219765)|4|4|total RNA-seq 8–10 mo; 2M+2F; {WOLD}"],
              "With GSE219881 (females). Age-, sex- and background-matched WT from the same ENCODE lab."),
"GSE219881": L("GSE219384"),
"GSE220012": ("ELIG", "", "P", [f"P:CTX|Amyloid:5xFAD × CAST F1|B6CASTF1/J (ENCODE GSE219462, GSE219873)|4|4|total RNA-seq 8–10 mo; left cortex; 2M+2F; {WOLD}"],
              "With GSE220011 (females)."),
"GSE220011": L("GSE220012"),
"GSE219330": ("EXCL", "X6", "", [], "miRNA-seq 5xFAD/CAST 8–10 mo: no age-matched B6CASTF1/J miRNA-seq (WT only 4 d–2 mo and 18–20 mo; ENCODE portal checked 2026-10-29)."),
"GSE219754": ("EXCL", "X6", "", [], "As GSE219330 (cortex, female)."),
"GSE219429": ("EXCL", "X6", "", [], "As GSE219330 (hippocampus, male)."),
"GSE219612": ("EXCL", "X6", "", [], "As GSE219330 (hippocampus, female)."),
"GSE219799": ("UNC", "", "S", [f"S:HIP|Amyloid:5xFAD (B6.Cg-Tg 6799Vas)|C57BL/6NCrl (ENCODE GSE219589, GSE219918, GSE219803)|6|4|long-read RNA-seq; WT males 6 mo vs 5xFAD males 8 mo; {MORT}"],
              "WT are not littermates (B6NCrl donor) and male ages differ; long-read assay. With GSE219407."),
"GSE219407": L("GSE219799"),
"GSE219628": ("UNC", "", "S", [f"S:CTX|Amyloid:5xFAD (B6.Cg-Tg 6799Vas)|C57BL/6NCrl (ENCODE GSE219576, GSE219715, GSE219489)|6|4|long-read RNA-seq; age/substrain mismatch; {MORT}"],
              "With GSE219991."),
"GSE219991": L("GSE219628"),
"GSE177619": ("UNC", "", "M", [f"M:HIP|Amyloid:5xFAD (B6.Cg-Tg 6799Vas)|C57BL/6NCrl (ENCODE GSE177652, GSE177221)|4|4|miRNA-seq; age/substrain mismatch; {MORT}"],
              "With GSE177698 (females)."),
"GSE177698": L("GSE177619"),
"GSE176725": ("UNC", "", "M", [f"M:CTX|Amyloid:5xFAD (B6.Cg-Tg 6799Vas)|C57BL/6NCrl (ENCODE GSE176824)|2|2|miRNA-seq; females; age not recorded; {MORT}"], ""),
"GSE323083": ("ELIG", "", "S", [f"S:CTX|Amyloid:5xFAD × CAST F1|B6CASTF1/J (ENCODE GSE322978, GSE323011, GSE323012, GSE323071)|4|4|snRNA-seq 8 mo; 2M+2F; verify 1 animal per experiment; {MORT}"],
              "With GSE323092, GSE323139, GSE323165."),
"GSE323092": L("GSE323083"), "GSE323139": L("GSE323083"), "GSE323165": L("GSE323083"),
"GSE323102": ("ELIG", "", "S", [f"S:HIP|Amyloid:5xFAD × CAST F1|B6CASTF1/J (ENCODE GSE323093, GSE323144, GSE323162, GSE323177)|4|4|snRNA-seq 8 mo; 2M+2F; verify 1 animal per experiment; {MORT}"],
              "With GSE323111, GSE323132, GSE323298."),
"GSE323111": L("GSE323102"), "GSE323132": L("GSE323102"), "GSE323298": L("GSE323102"),
}
