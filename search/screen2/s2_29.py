# Screen 2 (sample metadata) — batch s2_29: the five candidates added by the search completion of 2026-10-29
# (SuperSeries expansion check and Europe PMC accession mining). Labels from GEO sample records (targ=gsm) and the ArrayExpress SDRF.
D = {
"E-MTAB-2067": ("ELIG", "", "P", ["P:HIP|Amyloid:APPSw,Ind (J20)|WT|4|4|arrays; sex not stated; C57BL/6; 6 mo; naive arms",
                                  "S:HIP|Amyloid:APPSw,Ind (J20)|WT|3|3|arrays; 6 mo; after Morris water maze training (behaviour-exposed)"],
                "SDRF: naive WT 4 v APPSw,Ind 4 and trained 3 v 3 (one array per mouse); trained arms kept as a separate secondary cell."),
"GSE121729": ("ELIG", "", "S", ["S:CTX-endothelial cells|Amyloid:App/Psen1|WT|3|3|FACS CD31+ CD11b− endothelial cells of cortex; 18 mo; arrays"],
              "Sample labels: WT 3 v App/Psen1 3 at 18 months."),
"GSE174321": ("ELIG", "", "S", ["S:WB-spatial|Amyloid:5xFAD (Tg6799)|WT littermates|2|2|Visium coronal sections, male; 3 and 7 mo, one section per genotype and age (age as block)"],
              "One section per genotype at each age; each section presumed one mouse."),
"GSE224398": ("ELIG", "", "S", ["S:HIP|Amyloid:App NL-G-F|C57BL/6|3|3|10x scRNA, male; 1, 3 and 6 mo, one library per genotype and age (age as block); same isolation batch"],
              "One library per genotype at each age; whether a library is one mouse or a pool is not stated."),
"GSE278067": ("ELIG", "", "S", ["S:WB-spatial GFAP+ segments|Tau:PS19|WT|3|3|GeoMx WTA, 9 mo; 3 ROIs per animal (titles)",
                                "S:WB-spatial Iba1+ segments|Tau:PS19|WT|3|3|GeoMx WTA, 9 mo; 3 ROIs per animal (titles)",
                                "S:WB-spatial NeuN+ segments|Tau:PS19|WT|3|3|GeoMx WTA, 9 mo; ROIs per animal (titles)"],
              "Titles name the animal (e.g. GFAP_PS19_1_rep1-3): PS19 3 v WT 3 at 9 months; SORLA-KO and SORLA-KO;PS19 arms = D-22. Mouse Whole Transcriptome Atlas probes."),
}
