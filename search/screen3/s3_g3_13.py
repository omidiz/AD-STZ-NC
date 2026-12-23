# Screen 3 — group 3, batch 13 (2026-10-29): the five records added by the search completion (SuperSeries expansion check and Europe
# PMC accession mining). Read: GEO sample records (targ=gsm), the ArrayExpress SDRF, series design text and PubMed abstracts.
FLAGS = {}

def G(dec="INCL", flags=(), note="", cells=None, role=None, code="", **kw):
    d = dict(dec=dec, code=code, role=role, tier="", cells=cells, paper=None, source=None, design=None, units=None, files=None,
             quality=None, funding=None, coi=None, tobacco=None, flags=list(flags), note=note)
    d.update(kw)
    return d

AB = "PubMed abstract + repository metadata"
D3 = {
"E-MTAB-2067": G("INCL", ["ABS", "BEHAV"], "Hippocampus arrays, APPSw,Ind (J20) vs WT, 6 mo: naive 4 v 4 (primary) and after Morris water maze training 3 v 3 (behaviour-exposed secondary cell). Found through Europe PMC; not in the GEO search because the study is ArrayExpress-only.",
                 paper="PMID 24760838 (Brain 2014; Crtc1 transcriptional program)", source=AB, files="ArrayExpress raw array files", tobacco="N"),
"GSE121729": G("INCL", ["ABS"], "FACS CD31+ (CD11b−) endothelial cells of cortex, App/Psen1 vs WT, 18 mo, 3 v 3.",
               paper="PMID 34035282 (Nat Commun 2021; non-productive angiogenesis at Aβ plaques)", source=AB, tobacco="N"),
"GSE174321": G("INCL", ["ABS", "AGE", "SMALLN"], "Visium coronal sections, male 5XFAD vs littermate WT at 3 and 7 mo, one section per genotype and age (age as block; one section presumed one mouse).",
               paper="PMID 38036733 (Exp Mol Med 2023; spatial transcriptomics of 5XFAD)", source=AB, tobacco="N"),
"GSE224398": G("INCL", ["ABS", "AGE", "SMALLN", "NONLIT"], "10x scRNA of hippocampus, male App NL-G-F vs C57BL/6 at 1, 3 and 6 mo, one library per genotype and age, same isolation batch (age as block). Library = one mouse or a pool: not stated.",
               paper="PMID 36781874 (Exp Mol Med 2023; disease-associated oligodendrocytes)", source=AB, tobacco="N"),
"GSE278067": G("INCL", ["ABS", "REGION"], "GeoMx (Mouse Whole Transcriptome Atlas) segments of coronal sections, PS19 vs WT, 9 mo, 3 v 3 animals with 3 ROIs each (titles); GFAP+, Iba1+ and NeuN+ segments as three cells; brain region of the ROIs not stated in GEO. SORLA-KO arms = D-22. SubSeries of GSE278216 (LINK).",
               paper="PMID 42467771 (SORLA up-regulation in aged tauopathy mouse brain, 2026)", source=AB, tobacco="N"),
}
