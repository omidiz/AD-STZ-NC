"""Run GEO (db=gds) search strings and record result counts (scoping; no screening)."""
import csv, sys, time, datetime, urllib.parse, urllib.request, re

TYPE = '("expression profiling by array"[DataSet Type] OR "expression profiling by high throughput sequencing"[DataSet Type])'
NCRNA = '("non coding rna profiling by array"[DataSet Type] OR "non coding rna profiling by high throughput sequencing"[DataSet Type])'
HS, RODENT = '"Homo sapiens"[Organism]', '("Mus musculus"[Organism] OR "Rattus norvegicus"[Organism])'

Q = {
 "A_human_AD_brain": f'(Alzheimer* OR "Alzheimer disease" OR dementia) AND (brain OR postmortem OR hippocamp* OR entorhinal OR cortex OR prefrontal OR accumbens OR temporal) AND {HS} AND gse[ETYP] AND {TYPE}',
 "B_human_smoking_brain": f'("nicotine dependence" OR "tobacco use disorder" OR FTND OR smok* OR tobacco OR nicotine OR cigarette*) AND (brain OR postmortem OR cortex OR prefrontal OR hippocamp* OR accumbens OR striatum) AND {HS} AND gse[ETYP] AND {TYPE}',
 "C1_human_AD_blood": f'(Alzheimer* OR "mild cognitive impairment") AND (blood OR PBMC OR leukocyte*) AND {HS} AND gse[ETYP] AND {TYPE}',
 "C2_human_smoking_blood": f'(smok* OR tobacco OR "nicotine dependence") AND (blood OR PBMC OR leukocyte* OR monocyte*) AND {HS} AND gse[ETYP] AND {TYPE}',
 "D_human_other_SUD_brain": f'("alcohol use disorder" OR alcoholi* OR opioid OR cocaine) AND (brain OR postmortem) AND {HS} AND gse[ETYP] AND {TYPE}',
 "E_rodent_AD_models": f'(Alzheimer* OR "ICV-STZ" OR "intracerebroventricular streptozotocin" OR "APP/PS1" OR 5xFAD OR 3xTg OR Tg2576 OR tau OR P301S OR P301L) AND (brain OR hippocamp* OR cortex OR accumbens) AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "F_rodent_nicotine": f'(nicotine OR "nicotine withdrawal" OR "nicotine self-administration" OR "conditioned place preference") AND (brain OR hippocamp* OR cortex OR accumbens OR striatum OR "ventral tegmental" OR habenula) AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "H1_miRNA_human": f'(miRNA OR microRNA OR "small RNA") AND (Alzheimer* OR smok* OR tobacco OR nicotine) AND {HS} AND gse[ETYP] AND {NCRNA}',
 "H2_miRNA_rodent": f'(miRNA OR microRNA OR "small RNA") AND (Alzheimer* OR "APP/PS1" OR 5xFAD OR 3xTg OR "ICV-STZ" OR streptozotocin OR nicotine) AND {RODENT} AND gse[ETYP] AND {NCRNA}',
 "E2_rodent_ICV_STZ_broad": f'streptozotocin AND (intracerebroventricular OR icv OR "i.c.v." OR intracerebral OR "sporadic Alzheimer") AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "E3_rodent_Abeta_injection": f'("amyloid beta" OR "amyloid-beta" OR "beta-amyloid" OR Abeta) AND (intracerebroventricular OR intrahippocampal OR icv OR "i.c.v." OR infusion OR injection OR injected OR oligomer*) AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "F2_rodent_smoke_vapour": f'("cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vape OR vaping OR aerosol) AND (brain OR hippocamp* OR cortex OR accumbens OR striatum OR "ventral tegmental" OR habenula) AND {RODENT} AND gse[ETYP] AND {TYPE}',
}

def count(term):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "gds", "term": term, "retmax": 0})
    for i in range(4):
        try:
            x = urllib.request.urlopen(url, timeout=60).read().decode()
            return int(re.search(r"<Count>(\d+)</Count>", x).group(1))
        except Exception as e:
            time.sleep(2 ** (i + 1))
    return None

if __name__ == "__main__":
    out = sys.argv[1]
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["stream", "database", "date_run", "filters", "count", "query"])
        for k, q in Q.items():
            n = count(q); time.sleep(0.5)
            w.writerow([k, "GEO (gds)", now, "gse + DataSet Type", n, q]); print(f"{k:28s} {n}")
