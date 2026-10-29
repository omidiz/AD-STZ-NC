# Screen 3 — group 3 (remaining Screen 2-eligible and unclear records), batch 01. Read 2026-10-29 from compact fact sheets
# (Screen 2 cells, repository labels, linked-paper sentences on RNA tissue, controls, age/sex; tools in search/screen3/tools).
# Routine fields (paper, what was read, design, units, files, RNA quality, funding, COI, tobacco) left as None are filled from g3_auto.tsv.
FLAGS = {"PROC": "Processed scale only (no counts or raw reads)"}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

D3 = {
"PRJEB58851": G("UNC", ["LABEL", "NOPAPER"], "oAβ / PBS labels absent in ENA; libraries may be paired hemispheres of pooled homogenates. Check the ArrayExpress SDRF (E-MTAB-12515)."),
"GSE129053": G("INCL", ["OVERLAP"], "Same hippocampi as GSE129051 (miRNA layer); count as one study with GSE129051."),
"GSE169686": G("INCL", ["AGE"], "Human AD-brain extract into WT C57BL/6 hippocampus at 3 or 12 mo, 1-5 months post-injection (D-23 class). Paper confirms hippocampus."),
"GSE283155": G("INCL", ["NOPAPER", "FPKM"], "Locus coeruleus punches. Screen 2 said TPM only; GEO lists SRA runs, so raw reads exist."),
"GSE294331": G("INCL", [], "Dorsal hippocampus slices (paper). Same paper as GSE294261, different experiment (diet). One author co-founded EpiVario."),
"GSE294261": G("INCL", [], "Dorsal hippocampus; WT males, AD-tau vs PBS; ACSS2-KO arms not used."),
"E-MTAB-1937": G("INCL", ["AGE", "LABEL"], "One mouse per genotype at 1, 4, 6, 9 mo (age as block). ArrayExpress type says 'CGH', the paper (PMID 25213090) describes expression arrays of cortex and hippocampus."),
"E-MTAB-2121": G("INCL", ["AGE", "NOPAPER"], "Cortex of APP/PS1 and WT littermates (3, 6, 12 mo). The linked paper PMID 28934252 is a re-analysis; no primary paper found.",
                 paper="None found (PMID 28934252 is a re-analysis)", source="ArrayExpress metadata + re-analysis paper"),
"PRJEB37858": G("INCL", ["NOPAPER", "SEX"], "Dentate gyrus; J20 vs NTG littermates; 3 M + 1 F per group."),
"PRJEB77867": G("INCL", ["NOPAPER", "SEX"], "Cortex; APP/PS1 vs Csf1r-FIRE WT; both sexes; ΔFIRE arms not used."),
"PRJNA604404": G("UNC", ["LABEL", "NOPAPER"], "All 9 runs under one BioSample; control / APP / DSS labels missing. Needs the paper or the authors."),
"GSE101144": G("INCL", ["AGE", "SEX", "BEHAV"], "AD-BXD panel: 5XFAD x BXD F1 vs non-transgenic littermates; hippocampus taken right after fear conditioning. Background as covariate."),
"GSE103835": G("INCL", [], "Olfactory bulb; Tg2576 vs WT littermates; aged females."),
"GSE104424": G("INCL", [], "Hippocampus; placebo arms at 10 mo. Two authors co-founded MODAG (anle138b developer)."),
"GSE104775": G("INCL", ["AGE", "SEX", "ABS"], "Cortex confirmed in GEO design; (C57BL/6J x FVB/NJ) F1; BAC-TREM2 arms not used."),
"GSE106643": G("INCL", ["AGE"], "Olfactory bulb; Tg2576 vs WT littermates at 2 and 6 mo; females."),
"GSE111737": G("INCL", ["ABS"], "Hippocampus; vehicle arms; 8 mo; urolithin A arm not used."),
"GSE113141": G("INCL", [], "Cortex and hippocampus; male APP/PS1 vs littermates; water arms; 9-10 mo."),
"GSE115437": G("INCL", [], "Hippocampus; 5XFAD vs Hdac1 floxed Cre-negative controls (WT-equivalent). Nestin-Cre arms and ChIP-seq not used."),
"GSE116199": G("INCL", ["AGE", "SEX"], "Hippocampus; humanised non-mutant Aβ knock-in (late-onset model, no FAD mutation): flag for sensitivity analysis."),
"GSE119215": G("INCL", ["AGE", "SEX", "BEHAV"], "AD-BXD dataset 2; controls deposited as GSE119408; hippocampus after fear conditioning."),
"GSE119756": G("INCL", ["ABS"], "Cortex; untreated arms; 9.5 mo; DO1 arms not used."),
"GSE125957": G("INCL", ["AGE", "INDUSTRY"], "Entorhinal cortex; J20 and rTg4510 vs WT littermates; females. Several authors were Eli Lilly employees."),
"GSE134151": G("INCL", ["FPKM", "INDUSTRY"], "Cortex, hippocampus and thalamus microdissected; vehicle arms; several authors from Plexxikon (PLX5622)."),
"GSE137313": G("INCL", ["AGE", "LABEL"], "Hippocampus (TASTPM, TAS10 and TAU lines with shared WT; cohort with GSE64398). TAU line identity still to verify."),
"GSE145907": G("INCL", ["NONLIT"], "Hippocampus; male APP/PS1 and C57BL/6 bought separately (age-matched, not littermates)."),
"GSE152539": G("INCL", [], "Hippocampus; App NL-F KI vs WT; control diet; 18 mo; males."),
"GSE1556": G("INCL", ["SMALLN", "PROC", "ABS"], "Left hippocampus; 2 v 2; only MAS5 values deposited (no CEL files)."),
"GSE157161": G("INCL", [], "Hippocampus; App NL-G-F KI vs WT from the same cross; 3 females per group; 6 mo."),
"GSE158995": G("INCL", ["ABS"], "Hippocampus; APP/PS1 vs WT; 6 mo; probable paper PMID 34504314 (circCwc27)."),
"GSE163878": G("INCL", [], "Left hippocampus; male APP/PS1 vs WT littermates; 15 mo; B6C3."),
"GSE166393": G("INCL", [], "Hippocampus; APP/PS1 (from NBRI) vs WT; 4 mo males; mRNA and miRNA libraries."),
"GSE168137": G("INCL", ["AGE", "SEX"], "MODEL-AD 5xFAD vs C57BL/6J littermates; cortex and hippocampus; 4-18 mo; both sexes."),
"GSE168429": G("INCL", ["FPKM"], "Hippocampus; female App NL-G-F vs WT, vehicle arms; RPKM table + SRA. Check animal overlap with GSE168430 at P3."),
"GSE168430": G("INCL", ["AGE", "FPKM"], "Hippocampus; App NL-G-F and App NL-F with age-matched WT, 4 per genotype and age; females."),
"GSE194137": G("INCL", ["AGE", "SEX"], "Cortex (paper; GEO says 'brain'); miRNA-seq; 2 F + 1 M per group; mRNA part not deposited."),
"GSE198226": G("INCL", ["AGE"], "Cortex and hippocampus; 5xFAD vs WT littermates at 2, 5, 8 mo. One author reports fees from Roche and others."),
"GSE206562": G("INCL", ["SEX"], "Screen 2 doubt resolved: GEO lists SRA runs for total (rRNA-depleted) RNA-seq, so mRNA genes can be quantified. Cortex and hippocampus; 2 F + 1 M."),
"GSE216081": G("INCL", [], "Cortex; female APP/PS1 vs WT; 8 mo; Sirt3-KO arms not used; SRA runs exist."),
"GSE217430": G("INCL", ["BEHAV"], "Hippocampus; Tg2576 vs WT littermates; vehicle arms; behaviour tested before tissue."),
}

# Researcher decisions on the unclear records, 2026-10-29 (all proposals accepted; see PROGRESS.md).
D3['PRJEB58851'].update(dec='EXCL', code='X11')
D3['PRJEB58851']["note"] += " Researcher 2026-10-29: the E-MTAB-12515 SDRF gives the labels, but oAβ arms are all male and PBS ('none') arms all female (PVM and microglia RiboTag), so treatment is fully confounded with sex (protocol 6.1): excluded."
D3['PRJNA604404'].update(dec='EXCL', code='X8')
D3['PRJNA604404']["note"] += ' Researcher 2026-10-29: excluded: group labels not recoverable.'
