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
# Recall supplements (2026-10-28): the Expression Atlas cross-check found GSE75431 (sorted cells, PS2APP) missing —
# its summary names the model but not "Alzheimer", and says "brains", which the brain clause does not match.
# These strings drop the brain clause and list model names / exposures explicitly; tissue is judged at screening.
MODELS = ('(PS2APP OR APP23 OR J20 OR PDAPP OR APPPS1 OR "APP-PS1" OR APPswe OR "APP/PS1dE9" OR "NL-G-F" OR "NL-F" OR AppNL OR "App knock-in" '
          'OR TgCRND8 OR "Tg-SwDI" OR ArcSwe OR "Tg4-42" OR "5XFAD" OR "5xFAD" OR 3xTg OR "3xTg-AD" OR rTg4510 OR PS19 OR "THY-Tau22" OR "Thy-Tau22" '
          'OR hTau OR TauPS2APP OR "MAPT P301S" OR "P301S" OR "P301L" OR tauopathy OR amyloidosis OR "amyloid plaque" OR "amyloid plaques" '
          'OR "beta-amyloid" OR "amyloid-beta" OR "amyloid beta")')
Q_SUPP = {
 "E4_rodent_AD_model_names": f'{MODELS} AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "H3_ncRNA_rodent_AD_model_names": f'{MODELS} AND {RODENT} AND gse[ETYP] AND {NCRNA}',
 "F3_rodent_nicotine_any_tissue": f'(nicotine OR "nicotine withdrawal" OR "nicotine self-administration" OR nicotinic) AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "H4_ncRNA_rodent_nicotine_any_tissue": f'(nicotine OR nicotinic) AND {RODENT} AND gse[ETYP] AND {NCRNA}',
 "F4_rodent_smoke_any_tissue": f'("cigarette smoke" OR "tobacco smoke" OR "e-cigarette" OR "electronic cigarette" OR vape OR vaping OR "smoke exposure") AND {RODENT} AND gse[ETYP] AND {TYPE}',
}
# D-23 (2026-10-28): tau-seeding injection became its own AD-model class; recall check for that class (no brain clause).
TAUSEED = ('(tau OR "AD-tau" OR "paired helical filament" OR "paired helical filaments" OR tauopathy) AND (seed OR seeds OR seeding OR seeded '
           'OR fibril* OR inject* OR inocul* OR "brain extract" OR "brain extracts" OR "brain homogenate" OR "brain lysate" OR sarkosyl '
           'OR propagation OR spreading OR spread)')
Q_SUPP.update({
 "E5_rodent_tau_seeding": f'{TAUSEED} AND {RODENT} AND gse[ETYP] AND {TYPE}',
 "H5_ncRNA_rodent_tau_seeding": f'{TAUSEED} AND {RODENT} AND gse[ETYP] AND {NCRNA}',
})
Q.update(Q_SUPP)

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
