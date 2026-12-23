# Screen 1 — SuperSeries expansion check (2026-10-29). GEO headers of all 1,933 GSE in the rodent inventory were read; 205 SubSeries of
# inventory SuperSeries (children, or siblings via a parent outside the inventory) had never been screened. Decisions from title and
# summary; nine ambiguous series were checked against their sample labels (targ=gsm). Human SubSeries are left for the human streams.
X = lambda code, tis, note, cls="": ("EXCL", code, cls, tis, "", note)
HUM = lambda t: ("EXCL", "X1", "", t, "", "Human SubSeries of a rodent-inventory SuperSeries -> human streams (check in the human search).")
CHIP = lambda t: ("EXCL", "X12", "", t, "", "ChIP/ATAC/Hi-C/methylation SubSeries (no expression data).")
IMM = X("X2", "T cells (spleen, lymph nodes, gut, lung, skin, thymus)", "immgenT T-cell atlas SubSeries; no AD model or nicotine.")
DM = lambda t: X("X9", t, "DrugMatrix non-brain tissue SubSeries (the brain SubSeries GSE59895 is already in the inventory).")
D = {
# --- mouse / rat expression SubSeries ---
"GSE109707": X("X2", "Embryonic mammary gland", "Mammary development."), "GSE109306": X("X2", "Embryonic mammary gland", "Mammary development."),
"GSE110233": X("X5", "Dorsal root ganglia (rat)", "Systemic STZ diabetes (DPN)."),
"GSE121287": X("X2", "CD4+ T cells (gut)", "IL-10 T cells."), "GSE121284": X("X2", "CD4+ T cells (gut)", "IL-10 T cells."),
"GSE128781": X("X2", "Brain border macrophages (normal)", "Atlas of brain macrophages; no AD model."),
"GSE149590": X("X2", "18 organs", "Tabula Muris Senis."), "GSE109774": X("X2", "20 organs", "Tabula Muris."), "GSE193093": X("X2", "Organs", "Heterochronic parabiosis atlas."),
"GSE137347": X("X2", "Thymus (mouse + human)", "MAIT-cell development."),
"GSE138577": X("X9", "Sciatic nerve", "Schwann cells."), "GSE137947": X("X9", "Sciatic nerve", "Schwann cells."), "GSE137868": X("X9", "Peripheral nerve", "Nerve development."),
"GSE14505": X("X2", "Entorhinal cortex, hippocampus (rat)", "BDNF lentivirus in aged rats; no AD model."),
"GSE148917": X("X9", "Olfactory epithelium", "Odorant-receptor assay."), "GSE146417": X("X9", "Olfactory epithelium", "Odorant-receptor assay."),
"GSE146416": X("X9", "Olfactory epithelium", "Odorant-receptor assay."), "GSE146414": X("X9", "Olfactory epithelium", "Odorant-receptor assay."),
"GSE146413": X("X9", "Olfactory epithelium", "Odorant-receptor assay."),
"GSE163524": X("X2", "Brain", "Tert-KO vs WT; no AD model."),
"GSE163523": X("X11", "Cortical / hippocampal neurons", "TERT-AD neurons, tamoxifen vs control only (sample labels): treatment within the model, no WT arm."),
"GSE185376": X("X2", "Macrophages", "TNF and tissue-reparative macrophages."),
"GSE198024": X("X2", "Astrocytes of 13 CNS regions (RiboTag)", "Regional astrocyte atlas; no AD model."),
"GSE174293": X("X2", "Brain nuclei / synapses", "Method paper (MATQ-Drop)."),
"GSE221080": X("X2", "Microglia (phagocytic / non-phagocytic)", "Ifngr1-cKO vs control after dead-neuron challenge (sample labels); no AD model."),
"GSE220304": X("X2", "Microglia (phagocytic / non-phagocytic)", "miR-155 cKO vs WT, IFNγ blocker vs IgG (sample labels); no AD model."),
"GSE210611": X("X9", "Heart", "Diabetic heart."), "GSE210805": X("X3", "Pancreatic organoids", "scNMT method (organoids)."),
"GSE218360": X("X11", "Brain (spatial)", "All APP/PS1: S. aureus vs PBS (sample labels); no WT arm."),
"GSE223018": X("X3", "BV2 cells", "Cell line treated with brain homogenates."),
"GSE226382": X("X2", "Hippocampus (snRNA)", "STING agonist in WT vs Ifnar1-KO; no AD model."),
"GSE230790": X("X2", "Embryonic AGM", "Haematopoiesis."),
"GSE231405": X("X2", "Microglia", "IRF8-KO vs WT; no AD model."), "GSE266423": X("X2", "Microglia (snRNA)", "IRF8-KO vs WT; no AD model."),
"GSE266422": X("X2", "Microglia", "IRF8-KO vs WT; no AD model."),
"GSE234413": X("X2", "Astrocytes", "APOE3-KI / APOE4-KI / APOE4-cKO only (risk-gene knock-ins; D-29)."),
"GSE234380": X("X2", "Microglia (phagocytic)", "Spi1 deletion after dead-neuron challenge; no AD model."),
"GSE234350": X("X2", "Microglia (phagocytic / non-phagocytic)", "APOE KI vs cKO only (D-29)."),
"GSE234348": X("X2", "Microglia (phagocytic / non-phagocytic)", "APOE3-KI vs APOE4-KI only (D-29)."),
"GSE234502": X("X2", "Microglia (phagocytic / non-phagocytic)", "Itgb8 deletion; no AD model."),
"GSE234496": X("X2", "Microglia", "Itgb8 cKO vs control; no AD model."),
"GSE234480": X("X2", "Astrocytes", "APOE4-cKO vs APOE4-KI after dead-neuron injection (D-29)."),
"GSE221806": X("X11", "Cortex (NanoString panel)", "5xFAD vs 5xFAD with Plcg2 M28L or P522R only (sample labels); no WT arm; targeted panel."),
"GSE242362": X("X11", "Brain (NanoString AD panel)", "MAPT P301S;cTFEB;HSACre vs MAPT P301S only; no WT arm; targeted panel."),
"GSE242361": X("X2", "Hippocampus", "Muscle-TFEB transgenic vs WT across lifespan; no AD model."),
"GSE245105": X("X4", "Embryonic superior colliculus", "Development."), "GSE245104": X("X4", "Embryonic superior colliculus", "Development."),
"GSE245103": X("X4", "Embryonic superior colliculus", "Development."),
"GSE246586": X("X12", "Cells / brain (amplicon MiSeq)", "Base-editing amplicon sequencing."),
"GSE246775": X("X2", "Dorsal hippocampus", "Physiological ageing (3 vs 18 mo); no AD model."),
"GSE247391": X("X2", "Microglia", "Spp1 fate mapping after neonatal injury; no AD model."),
"GSE248069": X("X12", "Brain (RIP-seq)", "Z-RNA RIP-seq."), "GSE249858": X("X9", "Liver", "Insulin resistance."),
"GSE263791": X("X6", "Brain (CosMx spatial)", "Two App NL-G-F sections at 18 mo only (sample labels); no control."),
"GSE263882": X("X9", "Lung", "M. tuberculosis."), "GSE263880": X("X9", "Lung", "M. tuberculosis."),
"GSE278067": ("INC", "", "Tau: PS19 (and SORLA-TG arms)", "Brain (GeoMx spatial; GFAP, IBA1 and NeuN segments)", "",
              "SubSeries of GSE278216 (LINK): GeoMx segments of aged PS19 vs WT (plus SORLA-TG and PS19;SORLA-TG arms; sample labels). Secondary cell; check panel (WTA or targeted) and segment-to-animal mapping at Screen 2."),
"GSE212323": X("X2", "Brain (spatial)", "APOE3 vs APOE4 at three ages only (sample labels); risk-gene knock-ins (D-29), no amyloid arm in this SubSeries."),
"GSE71846": X("X2", "Brain", "Blast traumatic brain injury."), "GSE93954": X("X9", "Ganglion", "Atherosclerosis (ApoE-KO)."),
"GSE67886": X("X4", "Lung (miRNA)", "Intrauterine smoke exposure (prenatal)."),
"GSE115206": X("X3", "Primary cortical neurons", "SAHA / miR-203 in culture."), "GSE89580": X("X3", "Primary cortical neurons", "miR-203 in culture."),
"GSE89981": X("X2", "Sorted frontal-cortex neurons", "miR-203 overexpression in WT mice; no AD model."),
"GSE95659": X("X3", "Embryoid bodies", "ES cells exposed to ALS-mouse serum."),
"GSE98822": X("X2", "Microglia", "Hdac1/2 knock-out; no AD model in this SubSeries."),
"GSE121769": X("X2", "Hippocampus (RT-PCR miRNA)", "SAMR1 vs SAMP8 (not a protocol class); RT-PCR."),
"GSE139472": X("X3", "N1E115 cells", "Cell line."), "GSE153580": X("X5", "Blood, liver", "Systemic STZ diabetes."),
"GSE162013": X("X5", "Liver (rat, circRNA)", "Diabetic rats."), "GSE168035": X("X3", "Primary microglia (NanoString)", "Culture."),
"GSE169130": X("X5", "Testis (rat)", "Systemic STZ diabetes."), "GSE180490": X("X5", "Cornea", "Diabetic keratopathy."),
"GSE59926": DM("Thigh muscle"), "GSE59925": DM("Spleen"), "GSE59923": DM("Liver"), "GSE59913": DM("Kidney"), "GSE59907": DM("Intestine"),
"GSE59906": DM("Hepatocytes (in vitro)"), "GSE59905": DM("Heart"), "GSE59894": DM("Bone marrow"),
}
for k in ["GSE307876", "GSE307874", "GSE301960", "GSE301961", "GSE301271", "GSE281719", "GSE283941", "GSE347941", "GSE347940", "GSE347939",
          "GSE347938", "GSE347937", "GSE347935", "GSE347796", "GSE347795", "GSE347794", "GSE347793", "GSE347792", "GSE347791", "GSE347703",
          "GSE347618", "GSE347608", "GSE347607", "GSE347606", "GSE347592", "GSE347456", "GSE347450", "GSE347435", "GSE347401", "GSE347307",
          "GSE343913", "GSE337460", "GSE330985", "GSE330911", "GSE330896", "GSE311344"]:
    D[k] = IMM
D["GSE330911"] = X("X2", "Spleen and brain T cells", "immgenT: Toxoplasma infection; no AD model or nicotine.")
for k in ["GSE163525", "GSE121267", "GSE115205", "GSE224258", "GSE227194", "GSE213137", "GSE213136", "GSE213134", "GSE213131", "GSE213127",
          "GSE195455", "GSE228458", "GSE223247", "GSE198144", "GSE190013", "GSE189225", "GSE190187", "GSE190185", "GSE183755", "GSE182761",
          "GSE293037", "GSE286544", "GSE286543", "GSE280913", "GSE252236", "GSE274035", "GSE273575", "GSE269481", "GSE260461", "GSE243745",
          "GSE243744", "GSE243743", "GSE246587", "GSE234488", "GSE68136", "GSE68135", "GSE96976", "GSE95810", "GSE156830"]:
    D[k] = HUM("Human SubSeries")
D["GSE148328"] = X("X1", "C. elegans", "Not rodent."); D["GSE131611"] = X("X1", "C. elegans", "Not rodent.")
for k in ["GSE139481", "GSE139479", "GSE139478", "GSE139477", "GSE139470", "GSE167954", "GSE167953", "GSE162036", "GSE151845", "GSE147558",
          "GSE147557", "GSE145906", "GSE133739", "GSE103358", "GSE110166", "GSE107436", "GSE180188", "GSE217638", "GSE217282", "GSE226043",
          "GSE234358", "GSE231404", "GSE231402", "GSE231401", "GSE211787", "GSE211786", "GSE210804", "GSE185375", "GSE179999", "GSE289366",
          "GSE294751", "GSE249842", "GSE249841", "GSE246773", "GSE246772", "GSE266421", "GSE237884", "GSE244503", "GSE237423", "GSE333847",
          "GSE82168", "GSE83544", "GSE84244", "GSE80788", "GSE63942", "GSE98970", "GSE203364"]:
    D[k] = CHIP("Rodent (non-expression assay)")
