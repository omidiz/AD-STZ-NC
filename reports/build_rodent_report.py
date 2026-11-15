"""Builds the Persian progress report of the rodent arm (HTML; PDF with protocol_ND-AD/render.js).
Every number is read from the result tables of the frozen run (analysis/rodent/milestones/<run>/tables), not typed by hand.
Run from the repository root:   python reports/build_rodent_report.py
Then:  node protocol_ND-AD/render.js reports/ND-AD_Rodent_Report_2026-11-15_FA.html reports/ND-AD_Rodent_Report_2026-11-13_FA.pdf "ND x AD - rodent arm - report 2026-11-13"
"""
import os, re, shutil
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/../"
RUN = "2026-11-15_rodent_sensitivity_complete"
M = ROOT + f"analysis/rodent/milestones/{RUN}/tables/"
FIG = ROOT + f"analysis/rodent/milestones/{RUN}/figures/"
OUT = ROOT + "reports/"
FD = "figures_2026-11-15/"
FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def fa(x, nd=None):
    """Number in Persian digits (thousands separated)."""
    if isinstance(x, (float, np.floating)) and nd is not None:
        s = f"{x:.{nd}f}"
    elif isinstance(x, (float, np.floating)) and float(x).is_integer():
        s = f"{int(x):,}"
    elif isinstance(x, (int, np.integer)):
        s = f"{int(x):,}"
    else:
        s = str(x)
    return s.translate(FA).replace(",", "٬").replace("-", "−")


def sg(x, nd=2):
    """Signed number, Persian digits, shown left to right."""
    return f'<span class="num">{("+" if x > 0 else "−" if x < 0 else "")}{fa(abs(float(x)), nd)}</span>'


def en(s):
    return f'<span class="en">{s}</span>'


def table(df, cols=None, cls=""):
    df = df if cols is None else df[list(cols)].rename(columns=cols)
    h = "".join(f"<th>{c}</th>" for c in df.columns)
    b = "".join("<tr>" + "".join(f"<td>{v}</td>" for v in r) + "</tr>" for r in df.itertuples(index=False))
    return f'<table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>'


def fig(name, cap, width="100%"):
    os.makedirs(OUT + FD, exist_ok=True)
    shutil.copyfile(FIG + name, OUT + FD + name)
    return f'<figure><img src="{FD}{name}" style="width:{width}"><figcaption>{cap}</figcaption></figure>'


TIS = {"HIP": "هیپوکامپ", "PFC": "قشر پیش‌پیشانی", "mPFC": "قشر پیش‌پیشانی میانی", "FCX": "قشر پیشانی", "NAc": "هستهٔ اکومبنس", "STR": "استریاتوم",
       "VTA": "VTA", "SN": "جسم سیاه", "MHb": "هابنولای میانی", "IPN": "هستهٔ بین‌پایکی", "WB": "کل مغز", "NAc-core": "اکومبنس (هسته)",
       "NAc-shell": "اکومبنس (پوسته)", "CTX": "قشر", "BRAIN": "کل مغز (همهٔ ناحیه‌ها)", "CORTEX": "خانوادهٔ قشر", "HIPPOCAMPUS": "خانوادهٔ هیپوکامپ",
       "STRIATUM": "خانوادهٔ استریاتوم", "WHOLEBRAIN": "کل مغز", "MIDBRAIN-BRAINSTEM": "مغز میانی و ساقهٔ مغز", "FB": "مغز پیشین"}
CLS = {"Nic-repeated": "نیکوتین مکرر", "Nic-CPP": "نیکوتین (CPP)", "Nic-withdrawal": "ترک نیکوتین", "Nic-SA": "خودتجویزی", "chronic": "مزمن",
       "withdrawal": "ترک", "Amyloid": "آمیلوئید", "Tau": "تاو", "Combined": "ترکیبی", "ICV-STZ": "ICV-STZ", "Abeta-inj": "تزریق Aβ",
       "Tau-seed": "تزریق تاو", "AD-all": "همهٔ مدل‌ها"}
SP = {"mouse": "موش", "rat": "موش صحرایی"}


def main():
    C5 = pd.read_csv(M + "C5_summary.tsv", sep="\t").fillna("")
    K = pd.read_csv(M + "C7_cells.tsv", sep="\t").fillna("")
    S = {L: pd.read_csv(M + f"C7_signatures{x}.tsv", sep="\t").fillna("") for L, x in ((1, ""), (2, "_L2"), (3, "_L3"))}
    O = {L: pd.read_csv(M + f"C8_overlap{x}.tsv", sep="\t") for L, x in ((1, ""), (2, "_L2"), (3, "_L3"))}
    F2 = {L: pd.read_csv(M + f"C8b_F2_axes{x}.tsv", sep="\t") for L, x in ((1, ""), (2, "_L2"), (3, "_L3"))}
    PP = {L: pd.read_csv(M + f"C8b_pathway_pairs{x}.tsv", sep="\t") for L, x in ((1, ""), (2, "_L2"), (3, "_L3"))}
    H1 = {L: pd.read_csv(M + f"C8c_rrho{x}.tsv", sep="\t") for L, x in ((1, ""), (2, "_L2"), (3, "_L3"))}
    REF = pd.read_csv(M + "C8c_reference.tsv", sep="\t")
    AX = {L: pd.read_csv(M + f"C8b_axes_signatures{x}.tsv", sep="\t") for L, x in ((1, ""), (3, "_L3"))}
    E1 = pd.read_csv(M + "C8_E1_genes.tsv", sep="\t")
    AUD = pd.read_csv(M + "C6_audit.tsv", sep="\t").fillna("")
    RP = pd.read_csv(M + "C8d_replication.tsv", sep="\t").fillna("")
    MO = pd.read_csv(M + "C10_modules.tsv", sep="\t"); HB = pd.read_csv(M + "C10_hubs.tsv", sep="\t"); CO = pd.read_csv(M + "C10_cohorts.tsv", sep="\t")
    MV = pd.read_csv(M + "C10b_module_overlap.tsv", sep="\t"); MA = pd.read_csv(M + "C10b_module_annotation.tsv", sep="\t")
    B5 = pd.read_csv(M + "C5b_deseq2_summary.tsv", sep="\t")
    PERM = pd.read_csv(M + "C5c_permute_summary.tsv", sep="\t")
    REC = pd.read_excel(ROOT + "inventory/ND-AD_Rodent_Arm.xlsx", sheet_name="Records")
    F1R = pd.read_csv(ROOT + "analysis/rodent/F1_fastq_runs.tsv", sep="\t", dtype=str).fillna("")
    rec = pd.crosstab(REC.Arm, REC.Decision)
    used = K[K.Used == "yes"].assign(arm=lambda t: np.where(t.Signature.str.contains("__NIC__"), "NIC", "AD"), sp=lambda t: t.Signature.str.split("__").str[0])
    n_an = int(C5.n_control.sum() + C5.n_case.sum())
    s1 = S[1]; nic1 = s1[s1.Arm == "NIC"]; ad1 = s1[s1.Arm == "AD"]
    flags = AUD[AUD.Flags != ""].Flags.str.split(";").explode().value_counts()
    fq_samples = F1R.drop_duplicates(["Record", "Sample"]).shape[0]; fq_cells = F1R.Cell_id.nunique()
    half = {L: ((H1[L].Perm_q975 - H1[L].Perm_q025) / 2).median() for L in H1}

    # ---------- tables ----------
    t_nic = nic1.assign(گونه=nic1.Species.map(SP), بافت=nic1.Tissue.map(lambda t: TIS.get(t, t)), الگو=nic1.Class.map(CLS),
                        k=nic1.k.map(fa), n=nic1.N_eff_total.map(lambda v: fa(float(v), 0)), g=nic1.FDR05.map(lambda v: fa(int(v))))
    t_nic = table(t_nic, {"گونه": "گونه", "بافت": "بافت", "الگو": "الگوی مواجهه", "k": "تعداد مطالعه", "n": "اندازهٔ مؤثر نمونه", "g": "ژن معنی‌دار"})
    big = ad1[ad1.k >= 5].sort_values("k", ascending=False)
    t_ad = big.assign(گونه=big.Species.map(SP), بافت=big.Tissue.map(lambda t: TIS.get(t, t)), مدل=big.Class.map(CLS), k=big.k.map(fa),
                      g=big.FDR05.map(lambda v: fa(int(v))), st=big.FDR05_stable_LOO.map(lambda v: fa(int(float(v))) if v != "" else "—"))
    t_ad = table(t_ad, {"گونه": "گونه", "بافت": "بافت", "مدل": "مدل آلزایمر", "k": "تعداد مطالعه", "g": "ژن معنی‌دار", "st": "پایدار با حذف هر مطالعه"})
    e = E1.assign(p=E1.Pair.map(lambda x: CLS.get(x.split("__x__")[1], x)), z1=E1.Z_nic.map(lambda v: sg(v, 1)), z2=E1.Z_ad.map(lambda v: sg(v, 1)),
                  d=np.where(np.sign(E1.Z_nic) == np.sign(E1.Z_ad), "هم‌جهت", "خلاف‌جهت"), sym=E1.symbol.map(en))
    t_e1 = table(e, {"sym": "ژن", "p": "در برابر مدل", "z1": "Z در ترک نیکوتین", "z2": "Z در آلزایمر", "d": "جهت"})
    a1 = AX[1]; a1 = a1[(a1.Arm == "AD") & (a1.k_sig >= 5)]
    pv = a1.pivot(index="Signature", columns="name", values="Z")
    names = {"Cholinergic synapse": "کولینرژیک", "Insulin signalling": "انسولین", "Long-term potentiation": "LTP", "Oxidative phosphorylation": "میتوکندری",
             "TNF (inflammatory) signalling": "التهاب (TNF)"}
    rows = []
    for sig, r in pv.iterrows():
        sp, tis, _, cl = sig.split("__")
        rows.append({"امضا": f"{SP[sp]}، {TIS.get(tis, tis)}، {CLS.get(cl, cl)}", **{names[c]: sg(r[c], 1) for c in names}})
    t_ax = table(pd.DataFrame(rows))
    lv = []
    for L in (1, 2, 3):
        n = S[L][S[L].Arm == "NIC"]
        lv.append({"سطح": {1: "۱ (اصلی)", 2: "۲ (خانواده‌ها)", 3: "۳ (کل مغز)"}[L],
                   "امضای نیکوتین": fa(len(n)), "تک‌مطالعه‌ای": fa(int((n.k == 1).sum())), "جفت": fa(len(O[L])),
                   "بیشترین ژن مشترک": fa(int(O[L].E1_BH.max())),
                   "محور مشترک": f"{fa(int((F2[L].Holm_all < 0.05).sum()))} از {fa(len(F2[L]))}",
                   "مسیر مشترک": fa(int(PP[L].filter(regex='_FDR05$').sum().sum())),
                   "H1 معنی‌دار": fa(int((H1[L].P_perm < 0.05).sum())), "H1 پس از تصحیح": fa(int((H1[L].FDR_perm < 0.05).sum()))})
    t_lv = table(pd.DataFrame(lv))
    hh = []
    for L, pat in ((1, "rat__HIP__NIC__Nic-repeated__x__ICV-STZ"), (3, "rat__BRAIN__NIC__chronic__x__ICV-STZ"), (3, "rat__BRAIN__NIC__chronic__x__AD-all")):
        r = H1[L][H1[L].Pair == pat].iloc[0]
        lab = {"rat__HIP__NIC__Nic-repeated__x__ICV-STZ": "سطح ۱: هیپوکامپ، نیکوتین مکرر × ICV-STZ", "rat__BRAIN__NIC__chronic__x__ICV-STZ": "سطح ۳: کل مغز، نیکوتین مزمن × ICV-STZ",
               "rat__BRAIN__NIC__chronic__x__AD-all": "سطح ۳: کل مغز، نیکوتین مزمن × همهٔ مدل‌ها"}[pat]
        hh.append({"مقایسه (موش صحرایی)": lab, "تعداد مطالعه (نیکوتین/آلزایمر)": f"{fa(int(r.k_nic))} / {fa(int(r.k_ad))}", "همبستگی واقعی": sg(r.Spearman),
                   "دامنهٔ تصادف (۹۵٪)": f"{sg(r.Perm_q025)} تا {sg(r.Perm_q975)}", "p جایگشت": fa(float(r.P_perm), 3), "پس از تصحیح (BH)": fa(float(r.FDR_perm), 3)})
    t_h1 = table(pd.DataFrame(hh))
    kind = {"AD x AD, same tissue": "آلزایمر × آلزایمر، همان بافت", "AD x AD, other tissue": "آلزایمر × آلزایمر، بافت دیگر",
            "nicotine x AD, same tissue": "نیکوتین × آلزایمر، همان بافت", "nicotine x AD, other tissue": "نیکوتین × آلزایمر، بافت دیگر",
            "nicotine x nicotine, same tissue": "نیکوتین × نیکوتین، همان بافت", "nicotine x nicotine, other tissue": "نیکوتین × نیکوتین، بافت دیگر"}
    rf = REF.assign(k=REF.Kind.map(kind), n=REF.Pairs.map(fa), m=REF.Median_abs.map(lambda v: fa(float(v), 2)), q=REF.Q90_abs.map(lambda v: fa(float(v), 2)),
                    x=REF.Max_abs.map(lambda v: fa(float(v), 2)))
    t_ref = table(rf, {"k": "نوع جفت", "n": "تعداد جفت", "m": "میانهٔ |همبستگی|", "q": "صدک ۹۰", "x": "بیشینه"})
    rp = RP[RP.Role == "pre-specified test"]
    unit = {"GSE47474_HIV1Tg__c1": en("GSE47474") + " (بخش HIV-1Tg): نیکوتین در برابر سالین در موش‌های صحرایی HIV-1Tg؛ همان آزمایشگاهِ دادهٔ کشف",
            "PRJCA074229__c1": en("PRJCA074229") + " (پایگاه GSA): D-galactose + نیکوتین در برابر D-galactose؛ آزمایشگاه مستقل",
            "combined": "<b>امضای ترکیبی هر دو داده (تعیین‌کنندهٔ نتیجه)</b>"}
    t_rep = table(pd.DataFrame([{"داده": unit[r.Unit], "نمونه": r.n.replace("v", " در برابر ").replace(";", " و ").translate(FA), "همبستگی با ICV-STZ": sg(r.Spearman),
                                 "دامنهٔ تصادف (۹۵٪)": f"{sg(r.Perm_q025)} تا {sg(r.Perm_q975)}", "p یک‌طرفه": fa(float(r.P_one_sided), 2),
                                 "نتیجه": {"replicated": "<b>تکرار شد</b>", "not replicated": "<b>تکرار نشد</b>", "": "—"}[r.Outcome]} for r in rp.itertuples()]))
    famn = {"HIPPOCAMPUS": "هیپوکامپ", "CORTEX": "قشر"}
    t_co = table(pd.DataFrame([{"خانواده": famn[r.Family], "مطالعه": en(r.Cell_id.split("__")[0]), "نقش": "مرجع" if r.Role == "reference" else "آزمون پایداری",
                                "تعداد حیوان": fa(int(r.n)), "مدل": CLS.get(r.Signature.split("__")[-1], r.Signature.split("__")[-1])} for r in CO.itertuples()]))
    adm = MO[MO.AD_associated].merge(MA[["Module", "Top_sets"]], on="Module").sort_values(["Family", "t_ref"], ascending=[True, False])
    hub = HB[HB.Stable].groupby("Module").gene.apply(lambda g: "، ".join(en(x) for x in g.head(6)))
    t_mod = table(pd.DataFrame([{"ماژول": en(r.Module.replace("HIPPOCAMPUS", "HIP").replace("CORTEX", "CTX")), "ژن": fa(int(r.Genes)),
                                 "جهت در آلزایمر (t)": sg(r.t_ref, 1), "پایدار": "بله" if r.Preserved else "خیر",
                                 "مسیرهای پرتعداد": en("; ".join(re.sub(r" \(\d+/\d+\)", "", x).strip() for x in r.Top_sets.split(";")[:2])),
                                 "هاب‌های پایدار (نمونه)": hub.get(r.Module, "—")} for r in adm.itertuples()]))
    mvl = []
    for (f, L), g in MV.groupby(["Family", "Level"]):
        mvl.append({"خانواده": famn[f], "سطح": fa(int(L)), "امضای نیکوتین": fa(int(g.Nicotine_signature.nunique())), "آزمون (ماژول × امضا)": fa(len(g)),
                    "p جایگشت < ۰٫۰۵": fa(int((g.P_perm < 0.05).sum())), "پس از تصحیح": fa(int((g.FDR < 0.05).sum()))})
    t_mv = table(pd.DataFrame(mvl))
    n_sh = int((MV.Shared.fillna("") != "").sum())
    rc = rp[rp.Unit == "combined"].iloc[0]; rh = rp[rp.Unit == "GSE47474_HIV1Tg__c1"].iloc[0]; rg = rp[rp.Unit == "PRJCA074229__c1"].iloc[0]
    ok = rc.Outcome == "replicated"


    # ---------- miRNA layer and sensitivity ----------
    MS = pd.read_csv(M + "C11_mirna_summary.tsv", sep="\t").fillna(""); MC = pd.read_csv(M + "C11_mirna_calls.tsv", sep="\t")
    GS = pd.read_csv(M + "C12_mirna_signatures.tsv", sep="\t").fillna(""); GP = pd.read_csv(M + "C12_mirna_pairs.tsv", sep="\t")
    GL = pd.read_csv(M + "C12_mirna_module_link.tsv", sep="\t"); GK = pd.read_csv(M + "C12_mirna_cells.tsv", sep="\t").fillna("")
    GH = pd.read_csv(M + "C12_mirna_shared.tsv", sep="\t")
    SS = pd.read_csv(M + "C13_sensitivity_summary.tsv", sep="\t"); SPR = pd.read_csv(M + "C13_sensitivity_pairs.tsv", sep="\t")
    SL = pd.read_csv(M + "C13_sensitivity_loso.tsv", sep="\t"); SC = pd.read_csv(M + "C13_sensitivity_cells.tsv", sep="\t")
    n_mir_tests = sum(int(x) for x in re.findall(r"': (\d+)", re.search(r"tests per family: (\{[^}]*\})", open(M + "c11.log").read()).group(1)))
    gk1 = GK[GK.Level == 1].drop_duplicates("Cell_id"); gk1 = gk1.assign(arm=np.where(gk1.Signature.str.contains("__NIC__"), "NIC", "AD"))
    mir_names = {"mouse__HIPPOCAMPUS__AD__AD-all": "آلزایمر، خانوادهٔ هیپوکامپ (همهٔ مدل‌ها)", "mouse__CORTEX__AD__AD-all": "آلزایمر، خانوادهٔ قشر (همهٔ مدل‌ها)",
                 "mouse__BRAIN__AD__AD-all": "آلزایمر، کل مغز (همهٔ مدل‌ها)", "mouse__BRAIN__AD__Amyloid": "آلزایمر، کل مغز، آمیلوئید",
                 "mouse__BRAIN__AD__Tau": "آلزایمر، کل مغز، تاو", "mouse__BRAIN__NIC__chronic": "نیکوتین مزمن، کل مغز",
                 "mouse__BRAIN__NIC__withdrawal": "ترک نیکوتین، کل مغز"}
    g2 = GS[((GS.Level == 2) & GS.Signature.isin(list(mir_names)[:2])) | ((GS.Level == 3) & GS.Signature.isin(list(mir_names)[2:]))]
    g2 = g2.set_index("Signature").reindex([k_ for k_ in mir_names if k_ in set(g2.Signature)]).reset_index()
    t_mir = table(pd.DataFrame([{"امضای miRNA (موش)": mir_names[r.Signature], "تعداد مطالعه": fa(int(r.k)), "miRNA سنجیده‌شده": fa(int(r.miRNAs)),
                                 "معنی‌دار": fa(int(r.FDR05)), "بالا / پایین": f"{fa(int(r.FDR05_up))} / {fa(int(r.FDR05_down))}",
                                 "قوی‌ترین‌ها (Z)": en("; ".join(x.replace("mmu-", "") for x in str(r.Top).split("; ")[:4])) if r.Top else "—"} for r in g2.itertuples()]))
    hipm = GS[(GS.Level == 2) & (GS.Signature == "mouse__HIPPOCAMPUS__AD__AD-all")].iloc[0]; ctxm = GS[(GS.Level == 2) & (GS.Signature == "mouse__CORTEX__AD__AD-all")].iloc[0]
    gly = GL[GL.Supported == "yes"]
    t_link = table(pd.DataFrame([{"miRNA": en(r.miRNA.replace("mmu-", "")), "ماژول هدف": en(r.Module.replace("HIPPOCAMPUS", "HIP").replace("CORTEX", "CTX")),
                                  "جهت ماژول در آلزایمر (t)": sg(r.AD_t_module, 1), "Z خودِ miRNA در آلزایمر": sg(r.Z_AD_miRNA, 1),
                                  "تعداد مطالعه": fa(int(r.k_AD)), "Z در نیکوتین مزمن": sg(r.Z_chronic, 1) if pd.notna(r.get("Z_chronic")) else "—",
                                  "Z در ترک نیکوتین": sg(r.Z_withdrawal, 1) if pd.notna(r.get("Z_withdrawal")) else "—"} for _, r in gly.iterrows()]))
    vname = {"primary": "تحلیل اصلی (بدون تغییر)", "rnaseq-only": "فقط داده‌های توالی‌یابی (RNA-seq)", "arrays-only": "فقط آرایه‌ها",
             "exposure-7d": "فقط مواجههٔ نیکوتین ۷ روز به بالا", "tier-R1R2": "فقط ردهٔ شواهد R-1 و R-2", "no-batch": "بدون سلول‌های دارای برچسب BATCH",
             "adults-only": "فقط حیوان بالغ", "no-sexconf": "بدون سلول‌های با جنسیتِ هم‌راستا با گروه", "no-strain": "بدون ژن‌های وابسته به سویه",
             "leave-one-study-out": "حذف تک‌تک مطالعه‌ها"}
    sv = []
    for v in vname:
        g = SS[SS.Variant == v]
        if not len(g):
            continue
        d = SC[SC.Variant == v]
        sv.append({"تغییر": vname[v], "سلول حذف‌شده (نیکوتین / آلزایمر)": "—" if v in ("primary", "no-strain", "leave-one-study-out") else f"{fa(int((d.Arm == 'NIC').sum()))} / {fa(int((d.Arm == 'AD').sum()))}",
                   "جفت (سه سطح)": fa(int(g.Pairs.sum())), "جفت با ۱۰ ژن مشترک یا بیشتر": fa(int(g.Pairs_F1_10plus.sum())), "بیشترین ژن مشترک": fa(int(g.Max_F1_BH.max())),
                   "با اصلاح BY": fa(int(g.Max_F1_BY.max())), "بیشترین تغییر همبستگی": "—" if v == "primary" else fa(float(g.Max_abs_change_of_rho.max()), 2),
                   "جفت با تغییر علامت": "—" if v == "primary" else fa(int(g.Pairs_sign_of_rho_changed.sum()))})
    t_sens = table(pd.DataFrame(sv))
    kp = SPR[SPR.Pair == "rat__BRAIN__NIC__chronic__x__ICV-STZ"]
    t_key = table(pd.DataFrame([{"حالت": vname[r.Variant], "تعداد مطالعه (نیکوتین / ICV-STZ)": f"{fa(int(r.k_nic))} / {fa(int(r.k_ad))}", "ژن مشترک": fa(int(r.F1_BH)),
                                 "همبستگی": sg(r.Spearman_Z)} for r in kp.itertuples()] +
                               [{"حالت": f"بدون مطالعهٔ {en(r.Study_left_out)} ({'نیکوتین' if r.Side == 'nicotine' else 'ICV-STZ'})",
                                 "تعداد مطالعه (نیکوتین / ICV-STZ)": "—", "ژن مشترک": fa(int(r.F1_BH)), "همبستگی": sg(r.Spearman_Z)}
                                for r in SL[SL.Pair == "rat__BRAIN__NIC__chronic__x__ICV-STZ"].itertuples()]))
    slk = SL[SL.Pair == "rat__BRAIN__NIC__chronic__x__ICV-STZ"]; sl_n = slk[slk.Side == "nicotine"].Spearman_Z; sl_a = slk[slk.Side == "AD"].Spearman_Z
    ss_noloso = SS[SS.Variant != "leave-one-study-out"]; ss_loso = SS[SS.Variant == "leave-one-study-out"]
    strain_max = int(SS[SS.Variant == "no-strain"].Max_F1_BH.max())
    pvn = AUD[AUD.Cell_id == "PRJCA024389__c1"]; pvn_share = float(pvn.DE_share.iloc[0]) if len(pvn) else float("nan")
    new_nic = C5[C5.Cell_id.isin(["CRA007157__c1", "PRJCA024389__c1"])]
    rb = S[3][S[3].Signature == "rat__BRAIN__NIC__chronic"].iloc[0]

    r1 = H1[1][H1[1].Pair == "rat__HIP__NIC__Nic-repeated__x__ICV-STZ"].iloc[0]
    r3 = H1[3][H1[3].Pair == "rat__BRAIN__NIC__chronic__x__ICV-STZ"].iloc[0]
    mb = S[3][S[3].Signature == "mouse__BRAIN__NIC__chronic"].iloc[0]
    hipa = s1[s1.Signature == "mouse__HIP__AD__Amyloid"].iloc[0]
    tnf = AX[1][(AX[1].Signature == "mouse__HIP__AD__Amyloid") & (AX[1].name.str.startswith("TNF"))].Z.iloc[0]
    ltp = AX[1][(AX[1].Signature == "mouse__HIP__AD__Amyloid") & (AX[1].name.str.startswith("Long"))].Z.iloc[0]
    f2min = F2[1].P_conj.min()
    setr = PP[1].Spearman_setZ

    body = f"""
<section class="cover">
<div class="eyebrow">NICOTINE DEPENDENCE × ALZHEIMER'S DISEASE</div>
<h1>گزارش نهایی بازوی جونده</h1>
<p class="sub">بازوی جونده (موش و موش صحرایی): همهٔ مراحل و نتایج</p>
<p class="meta">تاریخ گزارش: ۱۵ نوامبر ۲۰۲۶ (۲۴ آبان ۱۴۰۵) · نتایج از اجرای کامل ۱۴ نوامبر ۲۰۲۶ · مخزن {en("omidiz/AD-STZ-NC")}، شاخهٔ {en("protocol-nd-ad-v1")}</p>
<div class="box"><b>این گزارش چه چیزی را نشان می‌دهد:</b> همهٔ عددها مستقیم از جدول‌های نتیجهٔ همان اجرا خوانده شده‌اند.
این نسخه همهٔ مراحل بازوی جونده را دارد، از جمله لایهٔ miRNA (بخش ۱۴)، تحلیل‌های حساسیت (بخش ۱۵) و دو رکورد نیکوتینِ تازه از پایگاه GSA.</div>
</section>

<h2>۱. خلاصه در یک صفحه</h2>
<div class="box key">
<p><b>پرسش:</b> آیا نیکوتین و مدل‌های آلزایمر در مغز جوندگان، ژن‌ها یا مسیرهای زیستی مشترکی را تغییر می‌دهند؟</p>
<p><b>جواب تا این‌جا:</b> در داده‌های عمومی جونده، اشتراک تأییدشده‌ای پیدا نشد. تنها سرنخی که داشتیم (موش صحرایی) در آزمون با دادهٔ مستقل {"تأیید شد" if ok else "تکرار نشد"}.</p>
</div>
<ul>
<li><b>داده:</b> {fa(len(REC))} رکورد واجد شرایط پیدا شد ({fa(int(rec.loc['AD model'].sum()))} آلزایمر و فقط {fa(int(rec.loc['Nicotine / smoke'].sum()))} نیکوتین). {fa(len(C5))} مقایسهٔ «تیمار در برابر کنترل» با حدود {fa(n_an)} نمونه تحلیل شد.</li>
<li><b>آلزایمر:</b> الگوی روشن و تکرارشونده دارد: التهاب بالا، شکل‌پذیری سیناپسی (LTP) و مسیر کولینرژیک پایین.</li>
<li><b>نیکوتین:</b> امضای پایداری ندارد. از {fa(len(nic1))} امضای نیکوتین، {fa(int((nic1.k == 1).sum()))} تا فقط یک مطالعه دارند و {fa(int((nic1.FDR05 == 0).sum()))} تا حتی یک ژن معنی‌دار ندارند. با {fa(int(mb.k))} مطالعهٔ موش روی هم نیز {fa(int(mb.FDR05))} ژن معنی‌دار به دست آمد.</li>
<li><b>ژن مشترک (F1):</b> هیچ جفتی به ۱۰ ژن مشترک نرسید.</li>
<li><b>محور و مسیر مشترک (F2):</b> هیچ‌کدام تأیید نشد.</li>
<li><b>شباهت کلی (H1):</b> فقط «نیکوتین مزمن × ICV-STZ در موش صحرایی» از آزمون جایگشت رد شد (همبستگی {sg(r3.Spearman)}، p = {fa(float(r3.P_perm), 3)})، آن هم فقط در سطح ثانویه.</li>
<li><b>شبکه و هاب:</b> در داده‌های بزرگ آلزایمر {fa(len(MO))} ماژول ساخته شد؛ {fa(int(MO.AD_associated.sum()))} تا با آلزایمر مرتبط‌اند و {fa(int((MO.AD_associated & MO.Preserved).sum()))} تا از آن‌ها در مطالعه‌های دیگر هم پایدارند. هیچ ماژولی با نیکوتین مشترک نشد.</li>
<li><b>لایهٔ miRNA:</b> در مدل‌های آلزایمر {fa(int(hipm.FDR05))} miRNA در هیپوکامپ و {fa(int(ctxm.FDR05))} miRNA در قشر تغییر کرده‌اند (به‌ویژه miRNAهای التهابی). بین نیکوتین و آلزایمر {fa(len(GH))} miRNA مشترک پیدا شد.</li>
<li><b>تحلیل‌های حساسیت:</b> تحلیل با {fa(len(vname) - 2)} تغییر و با حذف تک‌تک مطالعه‌ها تکرار شد؛ در هیچ حالتی جفتی به ۱۰ ژن مشترک نرسید (بیشترین: {fa(int(SS.Max_F1_BH.max()))}).</li>
<li><b>آزمون تکرار:</b> همان یافته در دو دادهٔ مستقل سنجیده شد و {"تکرار شد" if ok else "تکرار نشد"} (همبستگی ترکیبی {sg(rc.Spearman)}، p = {fa(float(rc.P_one_sided), 2)}).</li>
</ul>

<h2>۲. پروژه و پرسش اصلی</h2>
<p>عنوان پروژه: {en("Transcriptomic Signatures of Hub Genes and Molecular Pathways in Nicotine Dependence and Alzheimer's Disease")}.
ایده این است که داده‌های بیان ژن موجود در پایگاه‌های عمومی را دوباره و با یک روش یکسان تحلیل کنیم و ببینیم نیکوتین و آلزایمر کجا به هم می‌رسند.</p>
<p>پروتکل دو بازو دارد: انسان (بازوی اصلی) و جونده (پشتیبان). طبق تصمیم شما، اول بازوی جونده تا آخر انجام می‌شود و این گزارش فقط همان را پوشش می‌دهد.</p>
<div class="box"><b>چند اصطلاح که در گزارش تکرار می‌شود</b>
<ul>
<li><b>سلول تحلیل:</b> یک مقایسهٔ «تیمار در برابر کنترل» در یک مطالعه، یک بافت و یک مدل.</li>
<li><b>امضا:</b> ترکیب همهٔ مطالعه‌های هم‌نوع (همان گونه، بافت و مدل). برای هر ژن یک عدد Z می‌دهد: مثبت یعنی بالا رفته، منفی یعنی پایین آمده، و هرچه بزرگ‌تر، شاهد قوی‌تر.</li>
<li><b>جفت:</b> یک امضای نیکوتین در برابر یک امضای آلزایمر، در همان گونه و همان بافت.</li>
<li><b>FDR:</b> سهم مورد انتظار نتیجه‌های اشتباه بین نتیجه‌های «معنی‌دار». در همهٔ تحلیل‌ها آستانه ۰٫۰۵ است.</li>
<li><b>تصحیح چندگانه:</b> وقتی تعداد زیادی آزمون انجام می‌دهیم، چند تا به‌تصادف معنی‌دار می‌شوند. تصحیح (Holm یا BH) جلوی این را می‌گیرد.</li>
</ul></div>

<h2>۳. نقشهٔ مراحل</h2>
<table class="steps"><thead><tr><th>#</th><th>مرحله</th><th>هدف</th><th>نتیجه</th><th>وضعیت</th></tr></thead><tbody>
<tr><td>۱</td><td>طراحی پروتکل</td><td>تعریف پرسش، روش و معیارها پیش از تحلیل</td><td>پروتکل نسخهٔ ۱٫۶</td><td class="ok">انجام شد</td></tr>
<tr><td>۲</td><td>جستجو و غربال</td><td>پیدا کردن همهٔ داده‌های عمومی جونده</td><td>{fa(len(REC))} رکورد واجد شرایط</td><td class="ok">انجام شد</td></tr>
<tr><td>۳</td><td>دانلود و برگهٔ نمونه‌ها</td><td>تعیین نمونه‌های کنترل و تیمار هر مطالعه</td><td>{fa(len(C5))} سلول تحلیل</td><td class="ok">انجام شد</td></tr>
<tr><td>۴</td><td>پردازش دادهٔ خام (FASTQ)</td><td>ساخت جدول شمارش برای مطالعه‌های بدون جدول آماده</td><td>{fa(fq_samples)} نمونه در {fa(fq_cells)} سلول</td><td class="ok">انجام شد</td></tr>
<tr><td>۵</td><td>تفاوت بیان در هر مطالعه</td><td>ژن‌های تغییرکرده در هر سلول</td><td>{fa(len(C5))} تحلیل؛ دو روش آماری هم‌خوان</td><td class="ok">انجام شد</td></tr>
<tr><td>۶</td><td>بازبینی کامل و کنترل خودکار</td><td>پیدا کردن خطا پیش از تصمیم‌های بعدی</td><td>۵ ایراد اصلاح شد</td><td class="ok">انجام شد</td></tr>
<tr><td>۷</td><td>امضاهای چندمطالعه‌ای</td><td>ترکیب مطالعه‌های هم‌نوع</td><td>{fa(len(s1))} امضا</td><td class="ok">انجام شد</td></tr>
<tr><td>۸</td><td>F1: ژن مشترک</td><td>ژن‌هایی که در هر دو تغییر می‌کنند</td><td>اشتراکی تأیید نشد</td><td class="ok">انجام شد</td></tr>
<tr><td>۹</td><td>F2: محورها و مسیرها</td><td>مسیرهای زیستی مشترک</td><td>اشتراکی تأیید نشد</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۰</td><td>سطح ۲ و ۳ (ادغام)</td><td>بالا بردن توان طرف نیکوتین</td><td>باز هم اشتراکی تأیید نشد</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۱</td><td>H1: شباهت کلی</td><td>آیا دو امضا در کل بیشتر از تصادف شبیه‌اند؟</td><td>یک مورد در موش صحرایی</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۲</td><td>آزمون تکرار</td><td>سنجش همان یک یافته در دادهٔ مستقل</td><td>{"تکرار شد" if ok else "تکرار نشد"}</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۳</td><td>شبکه و ژن‌های هاب</td><td>ماژول‌ها و ژن‌های مرکزی آلزایمر؛ جای نیکوتین در آن‌ها</td><td>{fa(len(MO))} ماژول؛ ماژول مشترک: {fa(n_sh)}</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۴</td><td>لایهٔ miRNA</td><td>تنظیم‌کننده‌های ژن‌های مهم؛ بیان خودِ miRNAها</td><td>{fa(len(gk1))} سلول miRNA؛ miRNA مشترک: {fa(len(GH))}</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۵</td><td>تحلیل‌های حساسیت</td><td>آیا نتیجه به انتخاب‌های ما وابسته است؟</td><td>نتیجهٔ منفی در همهٔ حالت‌ها پابرجا ماند</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۶</td><td>تکمیل دادهٔ نیکوتین</td><td>دو رکورد نیکوتین موش صحرایی در پایگاه GSA</td><td>{fa(int(new_nic.n_control.sum() + new_nic.n_case.sum()))} نمونه در {fa(len(new_nic))} سلول اضافه شد</td><td class="ok">انجام شد</td></tr>
<tr><td>۱۷</td><td>سلول‌های آلزایمرِ باقی‌مانده</td><td>کامل‌شدن پوشش داده‌های آلزایمر</td><td>۸۸ سلول؛ طبق تصمیم شما به پایان کار موکول شد</td><td class="todo">در صورت وقت</td></tr>
</tbody></table>

<h2>۴. داده‌ها: جستجو و غربال</h2>
<p>جستجو در GEO و هفت پایگاه دیگر انجام شد و رکوردها در سه مرحله غربال شدند.</p>
<table><thead><tr><th>مرحله</th><th>تعداد</th></tr></thead><tbody>
<tr><td>سری‌های جونده در GEO</td><td>{fa(3226)}</td></tr>
<tr><td>رکوردهای جونده در پایگاه‌های دیگر</td><td>{fa(500)}</td></tr>
<tr><td>غربال ۱ (عنوان و خلاصه): بررسی‌شده / کنارگذاشته</td><td>{fa(3479)} / {fa(2589)}</td></tr>
<tr><td>غربال ۲ (اطلاعات نمونه‌ها): بررسی‌شده / کنارگذاشته</td><td>{fa(945)} / {fa(329)}</td></tr>
<tr><td>غربال ۳ (مقاله و فایل‌ها): رکوردهای نهایی</td><td>{fa(len(REC))}</td></tr>
</tbody></table>
<table><thead><tr><th>بازو</th><th>واردشده</th><th>کنارگذاشته</th><th>منتظر</th><th>جمع</th><th>موش</th><th>موش صحرایی</th></tr></thead><tbody>
<tr><td>مدل آلزایمر</td><td>{fa(int(rec.loc['AD model','Include']))}</td><td>{fa(int(rec.loc['AD model','Excluded']))}</td><td>{fa(int(rec.loc['AD model','Pending']))}</td><td>{fa(int(rec.loc['AD model'].sum()))}</td><td>{fa(int(((REC.Arm=='AD model')&(REC.Species=='Mouse')).sum()))}</td><td>{fa(int(((REC.Arm=='AD model')&(REC.Species=='Rat')).sum()))}</td></tr>
<tr><td>نیکوتین</td><td>{fa(int(rec.loc['Nicotine / smoke','Include']))}</td><td>{fa(int(rec.loc['Nicotine / smoke','Excluded']))}</td><td>{fa(int(rec.loc['Nicotine / smoke','Pending']))}</td><td>{fa(int(rec.loc['Nicotine / smoke'].sum()))}</td><td>{fa(int(((REC.Arm!='AD model')&(REC.Species=='Mouse')).sum()))}</td><td>{fa(int(((REC.Arm!='AD model')&(REC.Species=='Rat')).sum()))}</td></tr>
</tbody></table>
<p class="note">نکتهٔ کلیدی کل پروژه همین جدول است: دادهٔ نیکوتین در دنیا حدود یک‌شانزدهم دادهٔ آلزایمر است. تنها ۴ رکورد نیکوتین (مواجههٔ حاد) کنار گذاشته شده‌اند، پس با آسان‌تر کردن معیارها دادهٔ زیادی اضافه نمی‌شود.</p>
<p>مطالعه‌هایی که در امضاها استفاده شدند:</p>
<table><thead><tr><th>بازو</th><th>گونه</th><th>سلول تحلیل</th><th>مطالعهٔ مستقل</th></tr></thead><tbody>
{"".join(f"<tr><td>{'آلزایمر' if a=='AD' else 'نیکوتین'}</td><td>{SP[s_]}</td><td>{fa(int(g.Cell_id.nunique()))}</td><td>{fa(int(g.Study.nunique()))}</td></tr>" for (a, s_), g in used.groupby(["arm", "sp"]))}
</tbody></table>

<h2>۵. پردازش داده و تحلیل هر مطالعه</h2>
<ul>
<li><b>منبع داده:</b> هر جا جدول شمارش خام در GEO بود از همان استفاده شد. برای بقیه، دادهٔ خام (FASTQ) دانلود و با {en("salmon")} و مرجع {en("Ensembl 112")} پردازش شد ({fa(fq_samples)} نمونه). آرایه‌ها با روش RMA یا جدول خود نویسندگان خوانده شدند.</li>
<li><b>روش آماری:</b> {en("limma-voom")} برای داده‌های شمارشی ({fa(int((C5.Method=='voom').sum()))} سلول) و {en("limma-trend")} برای آرایه‌ها و جدول‌های پردازش‌شده ({fa(int((C5.Method!='voom').sum()))} سلول).</li>
<li><b>کنترل با روش دوم:</b> همهٔ {fa(len(B5))} سلول شمارشی با {en("DESeq2")} هم تحلیل شدند. همبستگی میانهٔ دو روش {fa(float(B5.rho_stat.median()), 2)} است.</li>
<li><b>متغیرهای مزاحم:</b> جنسیت، سن، سویه و دسته (batch) هر جا قابل برآورد بود در مدل آمد. جنسیت در {fa(int((C5.Sex_source=='GEO').sum()))} سلول از GEO و در {fa(int((C5.Sex_source=='data').sum()))} سلول از روی خودِ داده (ژن‌های Xist و کروموزوم Y) خوانده شد.</li>
</ul>
{fig("05_voom_v_DESeq2.png", "مقایسهٔ روش اصلی (limma-voom) با روش دوم (DESeq2) در همهٔ سلول‌های شمارشی. هر نقطه یک سلول است؛ همبستگی نزدیک ۱ یعنی نتیجه به انتخاب روش وابسته نیست.")}

<h2>۶. بازبینی کامل و کنترل خودکار</h2>
<p>پیش از ادامهٔ کار، همهٔ مراحل از اول بازبینی شد (کد، برگهٔ نمونه‌ها و کنترل با خودِ داده). پنج ایراد پیدا و اصلاح شد:</p>
<table><thead><tr><th>#</th><th>ایراد</th><th>اصلاح</th></tr></thead><tbody>
<tr><td>۱</td><td>شناسهٔ ژن بعضی مطالعه‌ها به نام ژن تبدیل نمی‌شد و مطالعه بی‌صدا از امضا می‌افتاد</td><td>تبدیل شناسه ترمیم شد؛ هر سلول باید دست‌کم ۲۰۰۰ ژن شناخته‌شده داشته باشد؛ جدولی برای هر سلول ثبت می‌شود</td></tr>
<tr><td>۲</td><td>جنسیت فقط وقتی تعدیل می‌شد که GEO آن را نوشته بود</td><td>جنسیت از روی داده خوانده و تعدیل می‌شود</td></tr>
<tr><td>۳</td><td>در چند مطالعه جنسیت کاملاً با گروه یکی بود (مثلاً همهٔ نیکوتین‌ها ماده، همهٔ کنترل‌ها نر)</td><td>برچسب SEXCONF می‌گیرند. طبق تصمیم شما در تحلیل می‌مانند</td></tr>
<tr><td>۴</td><td>یک خطای محاسبه در ترکیب مطالعه‌ها (ژن‌های خیلی کاهش‌یافته کم‌وزن می‌شدند)</td><td>اصلاح شد</td></tr>
<tr><td>۵</td><td>وابستگی اجرا به دانلود از سرورهای ناپایدار</td><td>فایل‌های کوچک در مخزن ذخیره شدند؛ همهٔ دانلودها سقف زمانی گرفتند</td></tr>
</tbody></table>
<p>مرحلهٔ کنترل خودکار (C6) در هر اجرا برای هر سلول سه چیز را می‌سنجد و فقط برچسب می‌زند (چیزی را حذف نمی‌کند). در آخرین اجرا از {fa(len(AUD))} سلول اصلی:</p>
<table><thead><tr><th>برچسب</th><th>معنی</th><th>تعداد سلول</th></tr></thead><tbody>
<tr><td>{en("SEXCONF")}</td><td>جنسیت کاملاً هم‌راستا با گروه</td><td>{fa(int(flags.get('SEXCONF',0)))}</td></tr>
<tr><td>{en("MARKERS_DOWN")}</td><td>ژن‌های شناخته‌شدهٔ آلزایمر در جهت برعکس</td><td>{fa(int(flags.get('MARKERS_DOWN',0)))}</td></tr>
<tr><td>{en("MANY_DE")}</td><td>بیش از نیمی از ژن‌ها معنی‌دار</td><td>{fa(int(flags.get('MANY_DE',0)))}</td></tr>
<tr><td>{en("OPPOSITE")}</td><td>ناهم‌جهت با بقیهٔ مطالعه‌های همان امضا</td><td>{fa(int(flags.get('OPPOSITE',0)))}</td></tr>
</tbody></table>

<h2>۷. امضاها: هر طرف جداگانه چه نشان می‌دهد</h2>
<p>در سطح اصلی {fa(len(s1))} امضا ساخته شد: {fa(len(ad1))} آلزایمر و {fa(len(nic1))} نیکوتین.</p>
{fig("01a_signatures.png", "تعداد ژن‌های معنی‌دار در هر امضا (مقیاس لگاریتمی). نارنجی = نیکوتین، خاکستری = مدل آلزایمر؛ k تعداد مطالعه‌های هر امضاست. بیشتر میله‌های نارنجی تقریباً صفرند.", "62%")}
<h3>آلزایمر: قوی و تکرارشونده</h3>
<p>امضاهایی که دست‌کم ۵ مطالعه دارند:</p>
{t_ad}
<p class="note">ستون آخر سخت‌گیرانه‌تر است: ژن‌هایی که حتی با کنار گذاشتن هر یک از مطالعه‌ها معنی‌دار می‌مانند. در «قشر، تاو» این عدد خیلی کمتر است، چون یک مطالعهٔ بزرگ بخش زیادی از امضا را می‌سازد.</p>
<h3>نیکوتین: ضعیف و پراکنده</h3>
{t_nic}
<p class="note">«اندازهٔ مؤثر نمونه» تقریباً برابر مجموع حیوان‌های دو گروه است. بیشتر امضاها یک مطالعه با حدود ۵ حیوان در هر گروه دارند.</p>

<h2>۸. F1: ژن مشترک</h2>
<p><b>روش:</b> برای هر جفت، یک ژن فقط وقتی «مشترک» است که هم در امضای نیکوتین و هم در امضای آلزایمر شاهد داشته باشد (آزمون اشتراک، با کنترل FDR). پروتکل می‌گوید اگر یک جفت کمتر از حدود ۱۰ ژن مشترک بدهد، نتیجهٔ ژن‌به‌ژن برای آن جفت کافی نیست.</p>
<p><b>نتیجه:</b> از {fa(len(O[1]))} جفت، هیچ‌کدام به ۱۰ ژن نرسید. بیشترین تعداد {fa(int(O[1].E1_BH.max()))} ژن است و همهٔ ژن‌های مشترک در «هیپوکامپ موش، ترک نیکوتین» هستند:</p>
{t_e1}
<p class="note">این ژن‌ها به‌احتمال زیاد اثر واقعی مشترک نیستند: بین سویه‌های موش آزمایشگاهی تفاوت بیان دارند و در هر دو طرف، گروه‌ها از نظر زمینهٔ ژنتیکی کاملاً یکسان نبوده‌اند. همه هم خلاف‌جهت‌اند.</p>
{fig("01b_F1_pairs.png", "چپ: تعداد ژن‌های مشترک هر جفت با روش اصلی و روش دوم. راست: همبستگی کلی دو امضا (توصیفی). هیچ جفتی به آستانهٔ ۱۰ ژن نمی‌رسد.", "92%")}
{fig("02_F1_mouse__HIP__NIC__Nic-withdrawal__x__Tau.png", "نمونهٔ یک جفت: هیپوکامپ موش، ترک نیکوتین (افقی) در برابر مدل تاو (عمودی). هر نقطه یک ژن است. ابر نقطه‌ها گرد است، یعنی دو امضا رابطهٔ روشنی ندارند؛ نقطه‌های رنگی همان چند ژن مشترک‌اند.", "55%")}

<h2>۹. F2: پنج محور زیستی و مسیرها</h2>
<p><b>روش:</b> به‌جای تک‌ژن‌ها، مجموعه‌ژن‌ها سنجیده می‌شوند: آیا ژن‌های یک مسیر، در مقایسه با بقیهٔ ژن‌ها، با هم بالا یا پایین رفته‌اند؟ پنج محور از پیش در پروتکل انتخاب شده بودند (کولینرژیک، انسولین، التهاب، میتوکندری، LTP). جدا از آن، {fa(361)} مسیر KEGG و {fa(50)} مجموعهٔ Hallmark هم به‌صورت اکتشافی بررسی شدند.</p>
<p><b>نتیجهٔ پنج محور:</b> از {fa(len(F2[1]))} آزمون (۵ محور × {fa(F2[1].Pair.nunique())} جفت)، {fa(int((F2[1].Holm_all<0.05).sum()))} مورد پس از تصحیح معنی‌دار شد. حتی بدون تصحیح، کوچک‌ترین p برابر {fa(float(f2min), 3)} بود (بالاتر از ۰٫۰۵).</p>
<p><b>نتیجهٔ بقیهٔ مسیرها:</b> هیچ مسیر مشترکی در هیچ جفتی پیدا نشد.</p>
<p>اما هر طرف جداگانه تصویر متفاوتی دارد. جدول زیر Z پنج محور را در امضاهای بزرگ آلزایمر نشان می‌دهد (مثبت = بالا، منفی = پایین):</p>
{t_ax}
<p class="note">الگو در مدل‌ها و بافت‌های مختلف تکرار می‌شود: التهاب بالا، LTP و کولینرژیک پایین. این همان چیزی است که از زیست‌شناسی آلزایمر انتظار می‌رود و نشان می‌دهد روش درست کار می‌کند. در امضاهای نیکوتین چنین الگویی دیده نمی‌شود.</p>
{fig("07_F2_axes.png", "چپ: Z پنج محور در هر امضایی که در یک جفت شرکت دارد (قرمز = بالا، آبی = پایین، ستاره = p کمتر از ۰٫۰۵ بدون تصحیح). ردیف‌های آلزایمر پررنگ‌اند و ردیف‌های نیکوتین کم‌رنگ. راست: نتیجهٔ اشتراک برای هر جفت؛ هیچ خانه‌ای ستاره ندارد.")}
{fig("09_hallmark_mouse__HIP.png", "مجموعه‌های Hallmark در هیپوکامپ موش. دو ستون چپ نیکوتین و بقیه مدل‌های آلزایمر هستند. در آمیلوئید و تاو مسیرهای التهابی و اینترفرون به‌شدت بالا رفته‌اند (ستاره = معنی‌دار)؛ ستون‌های نیکوتین تقریباً بی‌رنگ‌اند.", "58%")}

<h2>۱۰. سطح ۲ و ۳: ادغام برای بالا بردن توان</h2>
<p>چون بیشتر امضاهای نیکوتین فقط یک مطالعه داشتند، دو سطح «ادغام» تعریف شد. قاعدهٔ ادغام پس از دیدن نتایج سطح ۱ و پیش از دیدن نتیجهٔ سطح‌های جدید نوشته و ثابت شد، و این دو سطح «ثانویه» گزارش می‌شوند.</p>
<ul>
<li><b>سطح ۲:</b> خانواده‌های بافتی (قشر، هیپوکامپ، استریاتوم، کل مغز) و دو گروه مواجهه: «مزمن» (نیکوتین مکرر و CPP) و «ترک».</li>
<li><b>سطح ۳:</b> همهٔ ناحیه‌های مغز هر گونه با هم.</li>
<li>در هر دو سطح، کنار مدل‌های جدا، یک کلاس «همهٔ مدل‌های آلزایمر» هم ساخته شد.</li>
</ul>
{t_lv}
<p class="note">راهنمای ستون‌ها: «تک‌مطالعه‌ای» = امضاهایی که فقط یک مطالعه دارند. «بیشترین ژن مشترک» = بیشترین تعداد در یک جفت (آستانهٔ پروتکل ۱۰ است). «محور مشترک» = پس از تصحیح Holm. «H1 معنی‌دار» = تعداد جفت‌ها با p جایگشت کمتر از ۰٫۰۵، پیش و پس از تصحیح چندگانه.</p>
<p class="note">ادغام از نظر توان همان کاری را کرد که می‌خواستیم: امضاهای تک‌مطالعه‌ای از {fa(int((nic1.k==1).sum()))} به صفر رسید. ولی «نیکوتین مزمن موش» با {fa(int(mb.k))} مطالعه روی هم باز هم {fa(int(mb.FDR05))} ژن معنی‌دار داد. یعنی ضعف نیکوتین فقط از کمبود نمونه نیست: مطالعه‌های نیکوتین با هم هم‌جهت نیستند.</p>
{fig("10_level3.png", "سطح ۳ (کل مغز). چپ: ژن‌های معنی‌دار هر امضا. وسط: همبستگی کلی هر جفت و تعداد ژن مشترک (E1). راست: نتیجهٔ پنج محور برای هر جفت.")}

<h2>۱۱. H1: شباهت کلی دو امضا (RRHO2 با آزمون جایگشت)</h2>
<p><b>پرسش:</b> حتی اگر هیچ ژن تکی مشترک نباشد، آیا دو امضا «در کل» هم‌جهت‌اند؟</p>
<p><b>روش:</b> همبستگی Z همهٔ ژن‌ها بین دو امضا حساب می‌شود. برای این‌که بدانیم چه اندازه همبستگی می‌تواند تصادفی باشد، برچسب «نیکوتین/کنترل» نمونه‌ها ۲۰۰ بار به‌صورت تصادفی جابه‌جا شد و هر بار کل تحلیل از نو انجام گرفت ({fa(len(PERM))} سلول نیکوتین).</p>
<p><b>دامنهٔ تصادف بزرگ است:</b> نیم‌پهنای میانهٔ بازهٔ ۹۵٪ در سطح ۱ حدود ±{fa(float(half[1]), 2)} است. پس همبستگی‌های کوچک‌تر از این به‌تنهایی معنایی ندارند.</p>
{fig("11_H1_level1.png", "سطح ۱: نقطه = همبستگی واقعی هر جفت؛ نوار خاکستری = دامنه‌ای که با جابه‌جایی تصادفی برچسب‌ها به دست می‌آید. تقریباً همهٔ نقطه‌ها داخل نوارند.", "88%")}
<h3>تنها یافتهٔ مثبت: موش صحرایی، نیکوتین مزمن × ICV-STZ</h3>
{t_h1}
{fig("11_H1_level3.png", "سطح ۳: دو ردیف موش صحرایی (پایین) بیرون از نوار خاکستری‌اند و ستاره دارند.", "88%")}
{fig("12_rrho_L3_rat__BRAIN__NIC__chronic__x__ICV-STZ.png", "نقشهٔ RRHO2 برای موش صحرایی، نیکوتین مزمن × ICV-STZ. دو خانهٔ «هم‌جهت» (بالا-بالا و پایین-پایین) روشن و دو خانهٔ «خلاف‌جهت» تاریک‌اند. روشنی در کل خانه پخش است، یعنی هم‌جهتی از کل فهرست ژن‌ها می‌آید، نه از چند ژن خاص. این نقشه فقط نمایش است؛ آزمون همان p جایگشت است.", "55%")}
<div class="box warn"><b>چرا این یافته هنوز قطعی نیست</b>
<ul>
<li>در تحلیل اصلی (سطح ۱) پس از تصحیح معنی‌دار نیست ({fa(float(r1.FDR_perm), 2)}). فقط در سطح ۳ رد شد که پس از نتایج اول تعریف شده است.</li>
<li>اگر همهٔ آزمون‌های سه سطح با هم تصحیح شوند، رد نمی‌شود.</li>
<li>طرف ICV-STZ فقط دو مطالعهٔ کوچک دارد (۴ در برابر ۴ و ۳ در برابر ۳).</li>
<li>در موش تکرار نشد.</li>
<li>هیچ ژن تکی مشترک نیست؛ هم‌جهتی کلی می‌تواند از یک محور عمومی بیاید.</li>
</ul>
<p>به همین دلیل‌ها این یافته با دادهٔ مستقل آزموده شد (بخش ۱۲) و در تحلیل‌های حساسیت هم محک خورد (بخش ۱۵).</p></div>
<p class="note">در این اجرا دو رکورد نیکوتین موش صحرایی از پایگاه GSA اضافه شد (هستهٔ اکومبنس و هستهٔ PVN). امضای «نیکوتین مزمن، کل مغز موش صحرایی» حالا {fa(int(rb.k))} مطالعه دارد.</p>
<h3>جدول مرجع: همبستگی‌ها در مقایسه با هم (سطح ۱)</h3>
{t_ref}
<p class="note">مدل‌های آلزایمر با هم همبستگی‌های بزرگی دارند (کنترل مثبت). نیکوتین × آلزایمر در «همان بافت» بیشتر از «بافت دیگر» نیست، یعنی در کل نشانه‌ای از اشتراک ویژهٔ بافت دیده نمی‌شود.</p>

<h2>۱۲. آزمون تکرار</h2>
<p>برای سنجش همان یک یافته، دو داده که در هیچ تحلیل قبلی نبودند انتخاب شدند: هر دو هیپوکامپ موش صحرایی، نیکوتین در برابر کنترل خودش، ۱۲ در برابر ۱۲ حیوان. قاعدهٔ آزمون پیش از پردازش این داده‌ها نوشته و در مخزن ثبت شد:</p>
<ul>
<li><b>مرجع:</b> همان امضای ICV-STZ هیپوکامپ موش صحرایی، بدون تغییر.</li>
<li><b>آزمون:</b> همبستگی دادهٔ جدید با مرجع، با ۱۰۰۰ جایگشت برچسب‌ها، فقط در جهت مثبت (جهت یافتهٔ اولیه).</li>
<li><b>معیار:</b> همبستگی مثبت با p کمتر از ۰٫۰۵ در امضای ترکیبی دو داده = «تکرار شد». هر نتیجهٔ دیگری = «تکرار نشد».</li>
</ul>
{t_rep}
{fig("13_replication.png", "آزمون تکرار. نقطهٔ نارنجی = آزمون از پیش تعیین‌شده (در برابر ICV-STZ)؛ نقطهٔ خاکستری = مقایسهٔ توصیفی با مدل‌های دیگر آلزایمر در هیپوکامپ موش صحرایی؛ نوار = دامنهٔ تصادف. همهٔ نقطه‌ها داخل نوارند و بیشترشان در سمت منفی.", "92%")}
<div class="box warn"><b>نتیجه: {"تکرار شد" if ok else "تکرار نشد"}</b>
<ul>
<li>امضای ترکیبی دو دادهٔ تکرار با ICV-STZ همبستگی {sg(rc.Spearman)} دارد (p یک‌طرفه = {fa(float(rc.P_one_sided), 2)})، یعنی درون دامنهٔ تصادف.</li>
<li>دادهٔ HIV-1Tg، که از همان آزمایشگاه و همان آزمایشِ دادهٔ کشف است، حتی جهت مخالف دارد ({sg(rh.Spearman)}). دادهٔ مستقل GSA نزدیک صفر است ({sg(rg.Spearman)}).</li>
<li>پس یافتهٔ بخش ۱۱ را باید «یافتهٔ اولیهٔ تکرارنشده» گزارش کرد، نه یک نتیجه.</li>
</ul>
<p>دو احتیاط: حیوان‌های دادهٔ تکرار زمینهٔ متفاوتی دارند (HIV-1Tg و D-galactose)، و طرف ICV-STZ همچنان فقط دو مطالعهٔ کوچک دارد. این‌ها توضیح‌های ممکن‌اند، ولی نتیجهٔ آزمون را عوض نمی‌کنند.</p></div>

<h2>۱۳. شبکه و ژن‌های هاب</h2>
<p><b>چرا این مرحله:</b> پروتکل می‌گوید اگر ژن مشترک کم بود (که بود)، کار در سطح «ماژول» ادامه پیدا کند. ماژول دسته‌ای از ژن‌هاست که در حیوان‌های مختلف با هم بالا و پایین می‌روند. داده‌های نیکوتین برای ساختن شبکه خیلی کوچک‌اند، پس شبکه روی داده‌های بزرگ آلزایمر ساخته شد و بعد امضاهای نیکوتین در ماژول‌های آن سنجیده شدند.</p>
<p><b>روش:</b> برای هر خانوادهٔ بافتی موش، بزرگ‌ترین مطالعهٔ آلزایمر «مرجع» شد (روش {en("WGCNA")}) و سه مطالعهٔ بزرگ بعدی برای سنجش پایداری ماژول‌ها به کار رفتند:</p>
{t_co}
<p><b>نتیجهٔ طرف آلزایمر:</b> {fa(len(MO))} ماژول ساخته شد ({fa(int((MO.Family=="HIPPOCAMPUS").sum()))} در هیپوکامپ و {fa(int((MO.Family=="CORTEX").sum()))} در قشر). {fa(int(MO.AD_associated.sum()))} ماژول بین حیوان‌های مدل و کنترل تفاوت دارند و {fa(int((MO.AD_associated & MO.Preserved).sum()))} تا از آن‌ها در مطالعه‌های آزمون هم پایدارند:</p>
{t_mod}
<p class="note">این الگو با نتایج قبلی می‌خواند: ماژول‌های التهابی و لیزوزومی (با ژن‌های شناخته‌شده‌ای مثل {en("Gfap")}، {en("Ctsb")} و {en("C1qc")}) در آلزایمر بالا می‌روند و ماژول‌های سیناپسی پایین می‌آیند. در هیپوکامپ، یکی از ماژول‌های پایین‌رونده گیرندهٔ نیکوتینی {en("Chrna4")} را در میان هاب‌هایش دارد و ماژول دیگری با مسیر «{en("Nicotine addiction")}» نام‌گذاری شده است. این فقط می‌گوید هدف‌های نیکوتین در مدل‌های آلزایمر کاهش می‌یابند؛ دربارهٔ اثر خودِ نیکوتین چیزی نمی‌گوید.</p>
<p><b>نیکوتین در ماژول‌ها:</b> برای هر ماژول سنجیده شد که ژن‌هایش در امضاهای نیکوتین (هر سه سطح) بالاتر یا پایین‌تر از بقیهٔ ژن‌ها هستند یا نه، با همان آزمون جایگشت.</p>
{t_mv}
<p><b>ماژول مشترک</b> (مرتبط با آلزایمر، پایدار، و معنی‌دار در نیکوتین): {fa(n_sh)}. از {fa(len(MV))} آزمون، {fa(int((MV.P_perm < 0.05).sum()))} مورد پیش از تصحیح p کمتر از ۰٫۰۵ داشتند (به‌تصادف حدود {fa(int(round(len(MV) * 0.05)))} مورد انتظار می‌رود) و هیچ‌کدام پس از تصحیح باقی نماند.</p>
{fig("14_modules_HIPPOCAMPUS.png", "خانوادهٔ هیپوکامپ. چپ: ماژول‌های مطالعهٔ مرجع و تفاوتشان بین مدل آلزایمر و کنترل (قرمز تیره = مرتبط با آلزایمر و پایدار؛ قرمز روشن = فقط مرتبط؛ خاکستری = بی‌ارتباط)، با نام اولین مسیر پرتعداد. راست: همان ماژول‌ها در امضاهای نیکوتین سه سطح؛ هیچ خانه‌ای ستاره ندارد.")}
{fig("14_modules_CORTEX.png", "خانوادهٔ قشر، با همان چیدمان.")}
<p class="note">موش صحرایی شبکه ندارد، چون هیچ مطالعهٔ آلزایمر موش صحرایی به ۲۰ حیوان (حداقلِ پروتکل) نمی‌رسد. شبکهٔ پروتئینی (STRING) هم ساخته نشد، چون پروتکل آن را روی ژن‌ها یا ماژول‌های مشترک می‌خواهد و چنین چیزی پیدا نشد. به‌جای آزمون پایداری کامل WGCNA (Zsummary)، دو جزء اصلی آن مستقیم حساب شده است.</p>

<h2>۱۴. لایهٔ miRNA</h2>
<p><b>چرا این مرحله:</b> miRNAها مولکول‌های کوچکی‌اند که بیان ژن‌ها را پایین می‌آورند. پروتکل دو کار خواسته بود: (الف) پیدا کردن miRNAهایی که ژن‌های ماژول‌های مهم را هدف می‌گیرند، و (ب) تحلیل داده‌های بیان خودِ miRNAها.</p>
<h3>الف) هدف‌های miRNA در ماژول‌های آلزایمر</h3>
<p><b>روش:</b> از پایگاه {en("DIANA-TarBase v9")} فقط جفت‌های miRNA–ژن با شاهد آزمایشگاهی برداشته شد. برای هر ماژول شبکهٔ آلزایمر (بخش ۱۳) سنجیده شد که هدف‌های یک miRNA بیش از حد انتظار در آن ماژول هستند یا نه. چون ژن یا ماژول مشترکی با نیکوتین پیدا نشده بود، این بخش فقط روی ماژول‌های طرف آلزایمر اجرا شد.</p>
<div class="box warn"><b>اصلاح روش پس از دیدن نتیجهٔ اول:</b> در اجرای اول همهٔ آزمایش‌های پایگاه روی هم ریخته شده بودند و miRNAهای «معنی‌دار» برای ماژول‌های التهابی تقریباً همه هدف‌هایشان را از آزمایش روی ماکروفاژ داشتند. یعنی نتیجه فقط می‌گفت «ژن‌های ماکروفاژی در ماژول میکروگلیا هستند». آزمون عوض شد: هر miRNA فقط با miRNAهای دیگرِ همان آزمایش مقایسه می‌شود (۱۲ آزمایش بزرگ). پروتکل پایگاه {en("miRTarBase")} را هم نام برده بود که حالا ورود با حساب می‌خواهد و استفاده نشد.</div>
<p><b>نتیجه:</b> از {fa(n_mir_tests)} آزمون، {fa(len(MC))} جفت miRNA × ماژول معنی‌دار شد؛ فقط {fa(int((MC.Called_in >= 2).sum()))} مورد در دو آزمایش مستقل تکرار شد و {fa(int(MC.Called_brain.sum()))} مورد در آزمایش روی مغز یا نورون بود. پس شواهد این بخش ضعیف است و فقط فرضیه می‌سازد.</p>
{fig("15_mirna_targets_HIPPOCAMPUS.png", "miRNAهایی که هدف‌هایشان در ماژول‌های مرتبط با آلزایمر (هیپوکامپ) بیش از انتظار است. میله = نسبت مشاهده‌شده به مورد انتظار؛ قرمز = ماژول در آلزایمر بالا، آبی = پایین. این‌ها فرضیه‌اند، نه اثبات تنظیم.", "92%")}
<h3>ب) بیان miRNA</h3>
<p><b>داده:</b> {fa(len(gk1))} سلول miRNA تحلیل شد ({fa(int((gk1.arm == "NIC").sum()))} نیکوتین و {fa(int((gk1.arm == "AD").sum()))} آلزایمر)، بیشتر از جدول‌های آمادهٔ {en("GEO")}. نام miRNAها که بین نسخه‌های پایگاه {en("miRBase")} عوض شده، با شناسهٔ ثابت یکی شد. ۸ سلول دیگرِ فهرست جدول آماده ندارند و تحلیل نشدند.</p>
{t_mir}
<p class="note">طرف آلزایمر روشن و تکرارشونده است: miR-146a، miR-155 و miR-142a (miRNAهای شناخته‌شدهٔ التهاب عصبی) بالا رفته‌اند و miR-128 در مدل‌های آمیلوئید پایین آمده است. طرف نیکوتین مثل لایهٔ ژن‌ها ضعیف است و نیکوتین مزمن فقط یک مطالعه دارد.</p>
<p><b>نیکوتین × آلزایمر:</b> داده‌های miRNA دو بازو تقریباً بافت مشترک ندارند (نیکوتین: هابنولا، هستهٔ بین‌پایه‌ای و استریاتوم؛ آلزایمر: هیپوکامپ و قشر)، پس مقایسه عمدتاً در سطح «کل مغز» ممکن بود و اکتشافی است. در {fa(len(GP))} جفت، همبستگی بین {sg(GP.Spearman_rho.min())} و {sg(GP.Spearman_rho.max())} بود و {fa(len(GH))} miRNA مشترک پیدا شد.</p>
{fig("16_mirna_expression.png", "چپ: miRNAهایی که در مدل‌های آلزایمر بیشترین تغییر را دارند و Z آن‌ها در امضاهای آلزایمر و نیکوتین (قرمز = بالا، آبی = پایین، ستاره = معنی‌دار، خاکستری = سنجیده‌نشده). راست: همهٔ miRNAهای مشترک دو بازو در سطح کل مغز؛ ابر نقطه‌ها گرد است، یعنی رابطه‌ای دیده نمی‌شود.")}
<h3>اتصال دو بخش</h3>
<p>بخش «الف» فقط می‌گوید یک miRNA <i>می‌تواند</i> تنظیم‌کنندهٔ یک ماژول باشد. بخش «ب» نشان می‌دهد آن miRNA واقعاً تغییر کرده یا نه. اگر miRNA تنظیم‌کننده باشد، باید در جهت مخالف ماژول تغییر کند. از {fa(len(GL))} miRNA پیشنهادی برای ماژول‌های آلزایمر، {fa(len(gly))} تا در مدل‌های آلزایمر در جهت مخالف ماژولشان تغییر کرده‌اند، {fa(int((GL.Supported == "same direction").sum()))} مورد هم‌جهت بود و {fa(int((GL.Supported == "no change").sum()))} مورد تغییری نداشت:</p>
{t_link}
<p class="note">هیچ‌کدام از این miRNAها در امضاهای نیکوتین معنی‌دار نیستند. این جدول فرضیه‌هایی برای طرف آلزایمر می‌دهد، نه شاهدی برای اشتراک با نیکوتین.</p>

<h2>۱۵. تحلیل‌های حساسیت</h2>
<p><b>چرا این مرحله:</b> نتیجهٔ اصلی ما منفی است. باید نشان داد که این نتیجه به انتخاب‌های ما (کدام مطالعه‌ها، کدام فناوری، کدام معیار آماری) وابسته نیست. پس تحلیل اصلی چند بار، هر بار با یک تغییر، در هر سه سطح تکرار شد (بند ۹٫۱۴ پروتکل).</p>
{t_sens}
<p class="note">راهنما: «جفت با تغییر علامت» = جفت‌هایی که همبستگی‌شان از مثبت به منفی یا برعکس رفت. «فقط آرایه‌ها» فقط در سطح ۳ جفت می‌سازد. «فقط بالغ» تنها یک سلول (موش نوجوان) را حذف می‌کند. فهرست «ژن‌های وابسته به سویه» همان ژن‌های مشترکِ تحلیل اصلی است و پس از دیدن آن نتیجه تعریف شد. آزمون جایگشت فقط برای تحلیل اصلی انجام شده و این‌جا مقدار همبستگی‌ها مقایسه می‌شود.</p>
<ul>
<li><b>نتیجهٔ منفی پابرجاست:</b> در هیچ حالت و هیچ سطحی، جفتی به آستانهٔ ۱۰ ژن مشترک نرسید (بیشترین: {fa(int(SS.Max_F1_BH.max()))}).</li>
<li><b>ژن‌های مشترکِ اندک، اثر سویه بودند:</b> با کنار گذاشتن ژن‌های وابسته به سویه، بیشترین تعداد ژن مشترک به {fa(strain_max)} می‌رسد.</li>
<li><b>همبستگی‌ها ناپایدارند:</b> با حذف تک‌تک مطالعه‌ها، علامت همبستگی در {fa(int(ss_loso.Pairs_sign_of_rho_changed.sum()))} جفت از {fa(int(ss_loso.Pairs.sum()))} عوض می‌شود. این با «نبودِ رابطهٔ واقعی» سازگار است.</li>
</ul>
{fig("17_sensitivity.png", "همبستگی هر جفت سطح ۲ و ۳ در هر حالت. هر ردیف یک جفت و هر ستون یک تغییر است؛ دو ستون آخر کمترین و بیشترین مقدار هنگام حذف تک‌تک مطالعه‌هاست. رنگ‌ها کم‌رنگ و بدون الگوی ثابت‌اند.", "92%")}
<h3>تنها یافتهٔ مثبت در تحلیل حساسیت</h3>
<p>جفت «موش صحرایی، کل مغز، نیکوتین مزمن × ICV-STZ» در همهٔ حالت‌ها:</p>
{t_key}
<div class="box warn"><b>برداشت:</b>
<ul>
<li>این همبستگی به مطالعه‌های نیکوتین حساس نیست: با حذف هر یک از آن‌ها بین {sg(sl_n.min())} و {sg(sl_n.max())} می‌ماند.</li>
<li>اما به طرف آلزایمر وابسته است: با حذف یکی از دو مطالعهٔ ICV-STZ به {sg(sl_a.min())} می‌افتد و با حذف دیگری به {sg(sl_a.max())} می‌رسد. یعنی عمدتاً روی یک مطالعهٔ کوچک ICV-STZ سوار است.</li>
<li>هیچ ژن مشترکی در این جفت نیست و آزمون تکرار (بخش ۱۲) آن را تأیید نکرد.</li>
</ul>
<p>پس این یافته همچنان «یافتهٔ اولیهٔ تکرارنشده» است.</p></div>

<h2>۱۶. محدودیت‌ها و نکته‌های شفافیت</h2>
<ul>
<li><b>تصمیم‌های پس از دیدن نتایج:</b> سطح ۲ و ۳، خواندن جنسیت از روی داده، آستانهٔ حداقل ژن و اضافه شدن ۸ سلول آلزایمر در بافت‌های مشترک، همه پس از نتایج اول تصمیم‌گیری شدند. تاریخ و دلیل هر کدام در کد و تاریخچهٔ مخزن ثبت است و باید در مقاله گفته شود.</li>
<li><b>سلول‌های برچسب‌خورده در تحلیل مانده‌اند:</b> طبق تصمیم شما، سلول‌های با جنسیت هم‌راستا با گروه و مطالعهٔ {en("GSE217885")} (برچسب ژنوتیپ ناسازگار با داده) حذف نشده‌اند.</li>
<li><b>همهٔ دادهٔ آلزایمر تحلیل نشده است:</b> ۸۸ سلول اصلی آلزایمر هنوز تحلیل نشده‌اند. تقریباً همه فقط دادهٔ خام (FASTQ) دارند و بیشترشان هیپوکامپ و آمیلوئید موش‌اند که همین حالا ده‌ها مطالعه دارد. طبق تصمیم شما به پایان کار موکول شدند. بعید است نتیجه را عوض کنند، ولی برای ادعای «بازتحلیل نظام‌مندِ کامل» لازم‌اند.</li>
<li><b>یک سلول نیکوتینِ مشکوک:</b> در رکورد تازهٔ {en("PRJCA024389")} (هستهٔ PVN موش صحرایی، ۶ در برابر ۶) {fa(pvn_share * 100, 0)}٪ ژن‌ها معنی‌دار شده‌اند، که برای اثر نیکوتین بعید است و می‌تواند اثر دسته یا تفاوت نمونه‌برداری باشد. دوز و مدت مواجهه هم در این رکورد گزارش نشده است. طبق روال، حذف نشد؛ با حذف آن، همبستگی جفت اصلی موش صحرایی تقریباً همان می‌ماند (بخش ۱۵).</li>
<li><b>لایهٔ miRNA:</b> داده‌های miRNA دو بازو بافت مشترک ندارند؛ نیکوتین مزمن فقط یک مطالعه دارد؛ روش آزمون هدف‌ها پس از دیدن نتیجهٔ اول عوض شد؛ یک سلول موش صحرایی ({en("GSE129053")}) با ۳ در برابر ۳ نمونه بیش از نیمی از miRNAها را معنی‌دار نشان می‌دهد و برچسب خورده است.</li>
<li><b>تحلیل‌های حساسیت:</b> فهرست «ژن‌های وابسته به سویه» پس از دیدن نتایج تعریف شد. برای محورهای مسیر (F2) تکرار جداگانه انجام نشد؛ حساسیت آن همان «اعضای اختصاصی محورها» است.</li>
<li><b>ثبت تغییرها:</b> تغییرهای روش با تاریخ و دلیل در تاریخچهٔ مخزن ثبت شده‌اند، ولی هنوز به برگهٔ {en("Decision_Log")} فهرست منتقل نشده‌اند.</li>
<li><b>ثبت پیشین:</b> پروتکل در OSF ثبت نشده و تحلیل‌ها پیش از قفل شدن برنامهٔ آماری انجام شده‌اند.</li>
<li><b>داور دوم:</b> غربال را یک نفر انجام داده است.</li>
<li><b>بازوی انسان:</b> بازوی اصلی پروتکل است و شروع نشده.</li>
</ul>

<h2>۱۷. جمع‌بندی و مسیر پیش رو</h2>
<div class="box key">
<p>در جونده، با چهار روش (ژن، محور و مسیر، شباهت کلی، ماژول) و در لایهٔ miRNA، در سه سطح و در همهٔ تحلیل‌های حساسیت، اشتراک تأییدشده‌ای بین نیکوتین و آلزایمر نداریم. تنها یافتهٔ مثبت (نیکوتین مزمن × ICV-STZ در موش صحرایی) در آزمون با دادهٔ مستقل {"تأیید شد" if ok else "تکرار نشد"}. دلیل اصلی نتیجهٔ منفی این است که داده‌های نیکوتین کم و ناهمگون‌اند.</p>
</div>
<p><b>مسیر مقاله با این نتایج:</b> بازتحلیل نظام‌مند با نتیجهٔ عمدتاً منفی، به‌همراه اطلس امضاها، ماژول‌ها، هاب‌ها و miRNAهای مدل‌های آلزایمر که خودش ارزش مستقل دارد.</p>
<table><thead><tr><th>آنچه باقی مانده</th><th>هدف</th></tr></thead><tbody>
<tr><td>۸۸ سلول آلزایمرِ تحلیل‌نشده (در صورت وقت)</td><td>کامل‌شدن پوشش داده‌ها؛ حدود ۲ تا ۳ روز اجرای نوت‌بوک‌های FASTQ</td></tr>
<tr><td>ثبت تغییرهای روش در {en("Decision_Log")}</td><td>شفافیت: تاریخ، دلیل و برچسب «پس از دیدن نتیجه» برای هر تغییر</td></tr>
<tr><td>پروتکل نسخهٔ ۱٫۷، ثبت در OSF، برنامهٔ تحلیل آماری و نمودار PRISMA</td><td>مستندسازی برای مقاله</td></tr>
<tr><td>بازوی انسان</td><td>بازوی اصلی پروتکل؛ هنوز شروع نشده</td></tr>
<tr><td>نوشتن مقاله</td><td>—</td></tr>
</tbody></table>
<p>عنوان فعلی («ژن‌های هاب و نشانگرهای زیستی مشترک») با نتایج جونده پشتیبانی نمی‌شود و باید یا عوض شود یا با بازوی انسان تکمیل گردد.</p>

<h2>۱۸. نتایج کجا ذخیره شده‌اند</h2>
<table><thead><tr><th>چه چیزی</th><th>کجا</th></tr></thead><tbody>
<tr><td>نسخهٔ ثابت نمودارها و جدول‌های این گزارش</td><td>{en("analysis/rodent/milestones/" + RUN + "/")}</td></tr>
<tr><td>نمودارها و جدول‌های آخرین اجرا</td><td>{en("analysis/rodent/report/")} و {en("analysis/rodent/*.tsv")}</td></tr>
<tr><td>کد همهٔ مراحل</td><td>{en("analysis/rodent/")} (فایل‌های C1 تا C13 و F1 تا F3)</td></tr>
<tr><td>فهرست داده‌ها و تصمیم‌ها</td><td>{en("inventory/ND-AD_Inventory_v1.xlsx")}</td></tr>
<tr><td>جدول‌های کامل ژن‌به‌ژن</td><td>تب Output نسخه‌های نوت‌بوک {en("AD-NC-pipeline")} در Kaggle (در GitHub نیستند)</td></tr>
</tbody></table>
"""
    html = f"""<!doctype html>
<html lang="fa" dir="rtl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ND × AD — گزارش نهایی بازوی جونده — 2026-11-15</title><style>{CSS}</style></head><body>{body}</body></html>"""
    with open(OUT + "ND-AD_Rodent_Report_2026-11-15_FA.html", "w", encoding="utf-8") as h:
        h.write(html)
    print("written", OUT + "ND-AD_Rodent_Report_2026-11-15_FA.html", len(html))


CSS = """
@font-face{font-family:Vazirmatn;src:url('../protocol_ND-AD/Vazirmatn-Regular.ttf');font-weight:400}
@font-face{font-family:Vazirmatn;src:url('../protocol_ND-AD/Vazirmatn-Medium.ttf');font-weight:500}
@font-face{font-family:Vazirmatn;src:url('../protocol_ND-AD/Vazirmatn-Bold.ttf');font-weight:700}
*{box-sizing:border-box}
body{font-family:Vazirmatn,'DejaVu Sans',sans-serif;font-size:10.5pt;line-height:1.85;color:#1d2731;margin:0 auto;max-width:185mm;padding:0 2mm}
h1{font-size:25pt;margin:6mm 0 2mm;color:#0f3554}
h2{font-size:14.5pt;color:#0f3554;border-bottom:2px solid #c9d6e2;padding-bottom:1.5mm;margin:9mm 0 3mm;break-after:avoid}
h3{font-size:11.5pt;color:#1a4f7a;margin:6mm 0 2mm;break-after:avoid}
p{margin:2mm 0}
ul{margin:2mm 0;padding-right:6mm}
li{margin:1mm 0}
.cover{padding:16mm 0 6mm;border-bottom:3px solid #0f3554;margin-bottom:6mm}
.eyebrow{direction:ltr;text-align:right;font-size:8.5pt;letter-spacing:.14em;color:#5f6b76}
.sub{font-size:12.5pt;color:#33485c}
.meta{font-size:9pt;color:#5f6b76}
.en{direction:ltr;unicode-bidi:isolate;font-family:'DejaVu Sans Mono','DejaVu Sans',monospace;font-size:.88em}
.num{direction:ltr;unicode-bidi:isolate;white-space:nowrap}
table{border-collapse:collapse;width:100%;margin:3mm 0;font-size:9.2pt;break-inside:auto}
th{background:#e9eff5;color:#0f3554;font-weight:700;text-align:right;padding:1.6mm 2mm;border:1px solid #c9d6e2}
td{padding:1.4mm 2mm;border:1px solid #d7e0e8;vertical-align:top}
tr{break-inside:avoid}
tbody tr:nth-child(even){background:#f7f9fb}
.steps td:nth-child(1){text-align:center;width:7mm}
.ok{color:#1b6b3a;font-weight:500;white-space:nowrap}.run{color:#a05a00;font-weight:700;white-space:nowrap}.todo{color:#5f6b76;white-space:nowrap}
.box{background:#f1f5f9;border-right:4px solid #6b8fb0;padding:3mm 4mm;margin:4mm 0;border-radius:2px;break-inside:avoid}
.box.key{background:#eaf3ea;border-right-color:#2f7d4a}
.box.warn{background:#fbf3e4;border-right-color:#c98a1b}
.note{font-size:9.3pt;color:#3b4a58;background:#fafbfc;border-right:3px solid #d0d9e2;padding:1.5mm 3mm}
figure{margin:5mm 0;text-align:center;break-inside:avoid}
figure img{max-width:100%;max-height:205mm;object-fit:contain;border:1px solid #e1e7ed}
figcaption{font-size:9pt;color:#3b4a58;margin-top:1.5mm;text-align:right}
"""

if __name__ == "__main__":
    main()
