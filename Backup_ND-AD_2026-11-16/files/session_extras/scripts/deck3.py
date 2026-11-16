import json, re, datetime
SC = "/tmp/claude-0/-home-user-AD-STZ-NC/16b29330-9dd7-531b-be64-f75859571416/scratchpad/"
T = json.load(open(SC + "tables.json"))
g = {}; exec(open(SC + "scripts/deck2_a.py").read().split("S = []")[0], g); B = g["B"]
def img(k, w, h, alt): return f'<img class="fig" src="/_blob/{B[k]}" alt="{alt}" style="width:{w}px; height:{h}px; object-fit:contain">'
def fig(k, w, h, alt): return f'<div class="center">{img(k, w, h, alt)}</div>'
def table(head, rows, cls="", widths=None, pad=None):
    ps = f"padding:{pad};" if pad else ""
    h = "".join(f'<th style="{ps}' + (f'width:{widths[i]}' if widths else "") + f'">{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join((f'<td style="{ps}">' if pad else "<td>") + f"{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<table class="{cls}"><tr>{h}</tr>{b}</table>'
def H(t, lite=None): return f"<h2>{t}" + (f' <span class="lite">· {lite}</span>' if lite else "") + "</h2>"
S = []
S.append(("search", "", H("Data search and screening") + """
<div class="row">
<div class="card grow"><p class="big">3,226</p><p class="cap">rodent series in GEO</p></div>
<div class="card grow"><p class="big">500</p><p class="cap">records in 7 other repositories</p></div>
<div class="card grow"><p class="big">3,479</p><p class="cap">Screen 1: title and summary<br>2,589 excluded</p></div>
<div class="card grow"><p class="big">945</p><p class="cap">Screen 2: sample metadata<br>329 excluded</p></div>
<div class="card mint grow"><p class="big">570</p><p class="cap">Screen 3: papers and files<br>final records</p></div>
</div>""" + table(["Arm", "Included", "Excluded", "Pending", "Total", "Mouse", "Rat"],
    [["AD model", "503", "31", "1", "537", "525", "12"], ["Nicotine", "27", "4", "2", "33", "24", "9"]]).replace("<table", '<table style="margin-top:56px"') + """
<p class="key" style="margin-top:44px">Nicotine data are about 1/16 of AD-model data</p>"""))
S.append(("data", "alt", H("Data analysed") + """
<div class="row">
<div class="grow">""" + table(["Arm", "Species", "Analysis cells", "Independent studies"],
    [["AD model", "Mouse", "209", "168"], ["AD model", "Rat", "5", "5"], ["Nicotine", "Mouse", "27", "10"], ["Nicotine", "Rat", "9", "5"]]) + """</div>
<div class="col" style="width:620px">
<div class="card mint"><p class="big">306</p><p class="cap">differential-expression analyses (treated v control)</p></div>
<div class="card"><p class="big">~5,430</p><p class="cap">samples (animals or pools)</p></div>
<div class="card"><p class="big">870</p><p class="cap">FASTQ samples re-quantified, in 63 cells</p></div>
</div></div>"""))
S.append(("voom", "", H("limma-voom v DESeq2", "210 count cells, median correlation 0.99") + fig("voom", 1776, 612, "limma-voom compared with DESeq2")))
S.append(("qc", "alt", H("Quality control of the cells", "263 primary cells; flagged, not removed") + table(
    ["Flag", "Meaning", "Cells"],
    [["SEXCONF", "Sex fully aligned with group", "6"], ["MARKERS_DOWN", "Known AD-model marker genes in the opposite direction", "1"],
     ["MANY_DE", "More than half of the genes significant", "5"], ["OPPOSITE", "Opposite in direction to the other studies of its signature", "15"]],
    "", ["24%", "64%", "12%"]).replace("<table", '<table style="margin-top:24px"')))
S.append(("signatures", "", H("Multi-study signatures: 71") + """
<div class="row">
<div class="col" style="width:520px">
<div class="card mint"><p class="big">41</p><p class="cap">AD-model signatures</p></div>
<div class="card sand"><p class="big rust">30</p><p class="cap">nicotine signatures</p></div>
<p class="cap">Genes at FDR &lt; 0.05 per signature (log scale); grey AD model, orange nicotine; k = number of studies</p>
</div>
<div class="grow center">""" + img("sig", 545, 875, "Significant genes per signature") + "</div></div>"))
S.append(("ad", "alt", H("AD-model signatures: strong and replicated", "signatures with ≥5 studies") + table(
    ["Species", "Tissue", "Model", "Studies", "Genes FDR < 0.05", "Stable when any study is left out"],
    [["Mouse", "Hippocampus", "Amyloid", "65", "9,627", "8,349"], ["Mouse", "Cortex", "Amyloid", "31", "5,440", "4,442"],
     ["Mouse", "Hippocampus", "Tau", "23", "9,753", "8,033"], ["Mouse", "Hippocampus", "Combined", "11", "4,972", "2,772"],
     ["Mouse", "Whole brain", "Amyloid", "11", "1,253", "1,124"], ["Mouse", "Cortex", "Tau", "9", "10,153", "3,410"],
     ["Mouse", "Frontal cortex", "Amyloid", "6", "5,306", "2,939"], ["Mouse", "Forebrain", "Amyloid", "5", "282", "272"]],
    "", ["11%", "17%", "13%", "11%", "20%", "28%"]).replace("<table", '<table style="margin-top:20px"')))
tis = {"قشر پیشانی": "Frontal cortex", "هیپوکامپ": "Hippocampus", "هستهٔ بین‌پایکی": "Interpeduncular n.", "هابنولای میانی": "Medial habenula",
       "هستهٔ اکومبنس": "Nucleus accumbens", "قشر پیش‌پیشانی": "Prefrontal cortex", "جسم سیاه": "Substantia nigra", "استریاتوم": "Striatum", "VTA": "VTA",
       "کل مغز": "Whole brain", "قشر پیش‌پیشانی میانی": "Medial PFC", "اکومبنس (هسته)": "NAc core", "اکومبنس (پوسته)": "NAc shell", "PVN": "PVN"}
pat = {"نیکوتین مکرر": "Repeated", "نیکوتین (CPP)": "CPP", "ترک نیکوتین": "Withdrawal", "خودتجویزی": "Self-admin."}
nic = [[("Rat" if r[0] == "موش صحرایی" else "Mouse") + ", " + tis[r[1]], pat[r[2]], r[3], r[4], r[5]] for r in T["nic"][1:]]
hd = ["Signature", "Exposure", "k", "N_eff", "Genes"]; w = ["44%", "22%", "9%", "12%", "13%"]
S.append(("nicotine", "", H("Nicotine signatures: weak and scattered", "26 of 30 single-study; 20 with no gene") +
    f'<div class="row"><div class="grow">{table(hd, nic[:15], "t24", w, "5px 10px")}</div><div class="grow">{table(hd, nic[15:], "t24", w, "5px 10px")}</div></div>'))
S.append(("f1pairs", "alt", H("F1 · shared genes per pair", "no pair reaches 10 genes (33 pairs)") + fig("f1pairs", 1095, 882, "Shared genes and correlation per pair")))
S.append(("f1genes", "", H("The only shared genes: mouse hippocampus, nicotine withdrawal") + """
<div class="row"><div class="grow">""" + table(["Gene", "AD model", "Z withdrawal", "Z AD model", "Direction"],
    [["Atxn7l1", "Amyloid", "+4.5", "−4.6", "opposite"], ["Rnaset2b", "Amyloid", "−6.1", "+9.0", "opposite"], ["Syne1", "Amyloid", "+5.6", "−4.9", "opposite"],
     ["4933409K07Rik", "Combined", "+9.6", "−12.0", "opposite"], ["Atxn7l1", "Tau", "+4.5", "−6.7", "opposite"], ["Rnaset2b", "Tau", "−6.1", "+7.8", "opposite"],
     ["Syne1", "Tau", "+5.6", "−8.0", "opposite"]], "t26", ["28%", "18%", "19%", "18%", "17%"]) + """
<p class="key" style="margin-top:28px">All opposite in direction; all strain-dependent mouse genes</p></div>""" + img("f1sc", 860, 792, "Gene scatter of one pair") + "</div>"))
S.append(("f2", "alt", H("F2 · five biological axes", "0 of 165 tests after correction; smallest raw p 0.053") + fig("f2", 1218, 882, "Axis Z scores per signature")))
S.append(("f2ad", "", H("Five axes in the AD-model signatures (Z)") + table(
    ["Signature (mouse)", "Cholinergic", "Insulin", "LTP", "Mitochondria", "Inflammation"],
    [["Hippocampus, amyloid", "−2.6", "−1.5", "−4.4", "−1.4", "+7.1"], ["Hippocampus, tau", "−2.1", "−0.5", "−4.1", "−2.3", "+5.7"],
     ["Hippocampus, combined", "−3.5", "−1.5", "−2.3", "+0.1", "+1.5"], ["Cortex, amyloid", "−3.0", "−1.1", "−2.8", "−1.9", "+3.8"],
     ["Cortex, tau", "−1.5", "−1.7", "−1.8", "−1.4", "+1.5"], ["Frontal cortex, amyloid", "−1.6", "+1.0", "−1.3", "−0.2", "+3.1"],
     ["Forebrain, amyloid", "−0.9", "−1.2", "+0.0", "−1.4", "−0.9"], ["Whole brain, amyloid", "+0.0", "−0.9", "−0.3", "−0.4", "+1.5"]],
    "", ["30%", "14%", "14%", "14%", "14%", "14%"]) + '<p class="key" style="margin-top:28px">Inflammation up; LTP and cholinergic down, across models and tissues</p>'))
S.append(("hallmark", "alt", H("Other pathways (exploratory)", "361 KEGG + 50 Hallmark sets: no shared pathway") + fig("hall", 660, 882, "Hallmark sets, mouse hippocampus")))
S.append(("levels", "", H("Pooling: levels 2 and 3") + table(
    ["Level", "Nicotine signatures", "Single-study", "Pairs", "Max shared genes", "Shared axes", "Shared pathways", "H1 significant", "H1 after correction"],
    [["1 (primary)", "30", "26", "33", "3", "0 of 165", "0", "1", "0"], ["2 (tissue families)", "14", "8", "42", "5", "0 of 210", "0", "3", "0"],
     ["3 (whole brain)", "3", "0", "18", "3", "0 of 90", "0", "2", "2"]], "t26") + """
<p class="key" style="margin-top:48px">Single-study nicotine signatures went from 26 to 0, and still no shared gene, axis or pathway</p>"""))
S.append(("level3", "alt", H("Level 3 · whole brain") + fig("l3", 1776, 701, "Level 3 results")))
S.append(("h1l1", "", H("H1 · genome-wide agreement, level 1", "dot = observed ρ; grey = permutation range") + fig("h1l1", 975, 882, "Observed correlation and permutation range, level 1")))
S.append(("h1rat", "alt", H("The only positive H1 result: rat, chronic nicotine × ICV-STZ") + table(
    ["Comparison", "Studies (nic / ICV-STZ)", "ρ", "Permutation 95% range", "Permutation p", "BH"],
    [["Level 1: hippocampus", "1 / 2", "+0.23", "−0.17 to +0.18", "0.010", "0.328"],
     ["Level 3: whole brain", "5 / 2", "+0.35", "−0.24 to +0.22", "0.005", "0.045"],
     ["Level 3: whole brain × all models", "5 / 5", "+0.32", "−0.20 to +0.22", "0.005", "0.045"]], "t26", ["30%", "18%", "9%", "19%", "13%", "11%"]) +
    '<div class="center" style="margin-top:24px">' + img("h1l3", 1000, 604, "Observed correlation and permutation range, level 3") + "</div>"))
S.append(("rrho", "", H("RRHO2 · rat whole brain, chronic nicotine × ICV-STZ") + fig("rrho", 864, 882, "RRHO2 map")))
S.append(("h1ref", "alt", H("Correlations compared (level 1)") + table(
    ["Pair type", "Pairs", "Median |ρ|", "90th percentile", "Maximum"],
    [["AD × AD, other tissue", "670", "0.10", "0.34", "0.82"], ["AD × AD, same tissue", "36", "0.11", "0.47", "0.74"],
     ["Nicotine × AD, other tissue", "792", "0.07", "0.20", "0.40"], ["Nicotine × AD, same tissue", "33", "0.07", "0.20", "0.29"],
     ["Nicotine × nicotine, other tissue", "234", "0.10", "0.26", "0.47"], ["Nicotine × nicotine, same tissue", "12", "0.07", "0.22", "0.39"]],
    "", ["40%", "14%", "15%", "17%", "14%"]) + '<p class="key" style="margin-top:36px">Nicotine × AD is no higher in the same tissue than in other tissues</p>'))
S.append(("replication", "", H("Replication test: not replicated") + table(
    ["Replication data (rat hippocampus)", "n", "ρ with ICV-STZ", "95% range", "One-sided p"],
    [["GSE47474 (HIV-1Tg arm): nicotine v saline", "12 / 12", "−0.16", "−0.21 to +0.22", "0.88"],
     ["PRJCA074229 (GSA): D-galactose + nicotine", "12 / 12", "+0.04", "−0.17 to +0.17", "0.36"],
     ["Combined signature (decisive)", "24 / 24", "−0.08", "−0.20 to +0.20", "0.76"]], "t26", ["44%", "11%", "15%", "18%", "12%"]) +
    '<div class="center" style="margin-top:24px">' + img("rep", 1500, 615, "Replication test") + "</div>"))
S.append(("modhip", "alt", H("Co-expression modules · hippocampus", "GSE119215, 159 animals") + fig("modhip", 1776, 802, "Hippocampus modules")))
S.append(("modctx", "", H("Co-expression modules · cortex", "GSE168137, 96 animals") + fig("modctx", 1517, 882, "Cortex modules")))
mod = [[r[0], r[1], r[2], {"بله": "Yes", "خیر": "No"}[r[3]], ", ".join(r[5].split("، ")[:5])] for r in T["mod"][1:]]
S.append(("modtable", "alt", H("13 AD-associated modules", "37 modules; 9 preserved") + table(
    ["Module", "Genes", "t in AD model", "Preserved", "Stable hub genes (examples)"], mod, "t24", ["14%", "10%", "16%", "13%", "47%"], "5px 10px")))
S.append(("modnic", "", H("Nicotine in the AD-model modules: 0 shared modules") + table(
    ["Family", "Level", "Nicotine signatures", "Tests", "p < 0.05 before correction", "After correction"],
    [["Cortex", "1", "5", "109", "13", "0"], ["Cortex", "2", "2", "44", "3", "0"], ["Cortex", "3", "2", "44", "4", "0"],
     ["Hippocampus", "1", "2", "30", "0", "0"], ["Hippocampus", "2", "2", "30", "0", "0"], ["Hippocampus", "3", "2", "30", "2", "0"]],
    "", ["20%", "10%", "18%", "12%", "24%", "16%"]) + '<p class="key" style="margin-top:40px">287 tests; 22 nominal (about 14 expected by chance); 0 after correction</p>'))
S.append(("mirt", "alt", H("miRNA targets in the AD-model modules", "54 calls of 32,420 tests") + fig("mirt", 1776, 557, "miRNA targets in hippocampus modules") +
    '<p class="key" style="margin-top:28px">Only 1 call in two independent experiments, 1 in a brain or neuron experiment</p>'))
S.append(("mire", "", H("miRNA expression", "34 cells: 11 nicotine, 23 AD model") + fig("mire", 1553, 882, "miRNA expression signatures")))
S.append(("mirtable", "alt", H("miRNA signatures: AD clear, nicotine weak", "0 shared miRNAs") + table(
    ["miRNA signature (mouse)", "Studies", "FDR < 0.05", "Up / down", "Strongest (Z)"],
    [["AD, hippocampus (all models)", "10", "71", "35 / 36", "miR-155-5p +8.3, miR-146a-5p +7.8, miR-142a-5p +6.9"],
     ["AD, cortex (all models)", "7", "27", "16 / 11", "miR-146a-5p +7.3, miR-155-5p +5.9, miR-142a-5p +5.5"],
     ["AD, whole brain (all models)", "16", "17", "7 / 10", "miR-146a-5p +6.7, miR-142a-5p +5.3, miR-155-5p +5.0"],
     ["AD, whole brain, amyloid", "10", "30", "11 / 19", "miR-128-3p −7.9, miR-146a-5p +7.3, miR-211-5p +6.4"],
     ["AD, whole brain, tau", "7", "20", "9 / 11", "miR-142a-5p +6.1, miR-146a-5p +6.1, miR-375-3p +5.1"],
     ["Chronic nicotine, whole brain", "1", "0", "0 / 0", "—"], ["Nicotine withdrawal, whole brain", "2", "11", "3 / 8", "miR-5121 −4.2, miR-598-3p +4.1"]],
    "t24", ["29%", "10%", "11%", "11%", "39%"]) + '<p class="key" style="margin-top:28px">Nicotine × AD: 7 pairs, ρ from −0.02 to +0.07</p>'))
S.append(("mirlink", "", H("miRNAs that move against their target module", "5 of 18") + table(
    ["miRNA", "Target module", "Module t (AD)", "miRNA Z (AD)", "Studies", "Z chronic nicotine", "Z withdrawal"],
    [["miR-23a-3p", "HIP_M13", "−7.3", "+4.2", "8", "+2.4", "+1.6"], ["miR-19b-3p", "HIP_M2", "−4.6", "+4.1", "8", "+2.6", "+2.4"],
     ["miR-26b-5p", "HIP_M2", "−4.6", "+4.2", "9", "+1.8", "−0.2"], ["miR-151-3p", "HIP_M5", "−2.2", "+3.1", "8", "−1.7", "−0.8"],
     ["miR-142a-5p", "HIP_M5", "−2.2", "+6.9", "9", "+0.1", "−1.0"]], "t26") + '<p class="key" style="margin-top:36px">None is significant in a nicotine signature</p>'))
S.append(("sens", "alt", H("Sensitivity analyses") + """<div class="row"><div class="grow">""" + table(
    ["Change", "Pairs (3 levels)", "Pairs ≥10 genes", "Max shared genes", "Pairs with ρ sign change"],
    [["Main analysis", "93", "0", "5", "—"], ["RNA-seq only", "79", "0", "5", "2"], ["Arrays only", "12", "0", "0", "3"],
     ["Nicotine ≥7 days", "89", "0", "0", "5"], ["Tiers R-1 and R-2 only", "61", "0", "5", "4"], ["Without BATCH cells", "93", "0", "5", "0"],
     ["Adults only", "93", "0", "5", "3"], ["Without SEXCONF cells", "90", "0", "5", "1"], ["Without strain-dependent genes", "93", "0", "1", "0"],
     ["Leave one study out", "79", "0", "5", "33"]], "t24", ["34%", "15%", "16%", "16%", "19%"], "8px 10px") + "</div>" +
    img("sens", 540, 886, "Sensitivity analyses") + "</div>"))
S.append(("ratsens", "", H("The rat result in the sensitivity analyses", "depends on one ICV-STZ study") + table(
    ["Variant", "Studies (nicotine / ICV-STZ)", "ρ"],
    [["Main analysis", "5 / 2", "+0.35"], ["RNA-seq only", "4 / 2", "+0.36"], ["Nicotine ≥7 days", "3 / 2", "+0.31"], ["Tiers R-1 and R-2 only", "4 / 2", "+0.34"],
     ["Without any one nicotine study", "4 / 2", "+0.31 to +0.36"], ["Without ICV-STZ study PMID:39545064", "5 / 1", "+0.47"],
     ["Without ICV-STZ study GSE281803", "5 / 1", "+0.12"]], "", ["52%", "28%", "20%"]).replace("<table", '<table style="margin-top:20px"')))
S.append(("summary", "alt", H("Summary of results") + table(
    ["Level", "AD model", "Nicotine", "Shared"],
    [["Genes (F1)", "Thousands of genes, replicated", "26 of 30 signatures single-study", "Max 3–5 genes; strain effect"],
     ["Axes and pathways (F2)", "Inflammation ↑; LTP, cholinergic ↓", "No stable pattern", "0"],
     ["Genome-wide (H1)", "Models agree with each other", "—", "Only rat × ICV-STZ; not replicated"],
     ["Network", "37 modules; 9 preserved and AD-associated", "—", "0 modules"],
     ["miRNA", "miR-146a, -155, -142a ↑; miR-128 ↓", "Chronic 0; withdrawal 11", "0 miRNAs"],
     ["Sensitivity", "—", "—", "No variant reaches 10 genes"]], "t26", ["20%", "30%", "24%", "26%"]).replace("<table", '<table style="margin-top:16px"')))
ROOT = SC + "deck3/project/"
order = []
for i, (sid, cls, body) in enumerate(S):
    c = f' class="{cls}"' if cls else ""
    open(ROOT + f"slides/{sid}.html", "w").write(f'<section id="{sid}"{c}>\n{body.strip()}\n<p class="pageno">{i + 1}</p>\n</section>\n')
    order.append(sid)
secs = {"s1": {"description": "Data and processing", "start": "search"}, "s2": {"description": "Signatures, shared genes and pathways", "start": "signatures"},
        "s3": {"description": "Genome-wide agreement and replication", "start": "levels"}, "s4": {"description": "Network and miRNA", "start": "modhip"},
        "s5": {"description": "Sensitivity and summary", "start": "sens"}}
deck = {"v": 5, "createdOnFiles": {"v": 1, "at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}, "lists": "css",
        "format": {"v": 1, "shared": ["project/deck.css"]}, "title": "ND × AD · Rodent arm: results", "order": order, "cover": order[0], "sections": secs,
        "faces": {"space-grotesk": {"family": "Space Grotesk", "href": "https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@300..700&display=swap"},
                  "inter": {"family": "Inter", "href": "https://fonts.googleapis.com/css2?family=Inter:wght@400;600&display=swap"}}, "designSystems": []}
json.dump(deck, open(ROOT + "deck.json", "w"), ensure_ascii=False, indent=1)
print(len(order))
