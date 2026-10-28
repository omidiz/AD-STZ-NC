# Screen 1 — GEO series found only through the literature route (PubMed -> BioProject -> GEO; smoke/vapour query)
E = lambda t: ("EXCL", "X2", "", t, "", "Ethanol vapour (CIE) / alcohol — not nicotine.")
D = {
"GSE28515": E("mPFC"), "GSE60676": E("Brain regions"), "GSE72507": E("mPFC"), "GSE72517": E("Five brain regions"),
"GSE72515": E("Central amygdala"), "GSE72516": E("BNST"), "GSE72514": E("Hippocampus"), "GSE72513": E("NAc"),
"GSE90608": E("Brain (miRNA)"),
"GSE100349": ("EXCL", "X2", "", "Brain (rat)", "", "Diet-induced obesity."),
"GSE107962": ("MIR", "", "Smoke (D-20, secondary)", "Brain + 9 organs + body fluids (miRNA arrays)", "", "Mainstream smoke vs sham up to 8 weeks; brain miRNA part only (other organs = X9)."),
"GSE115534": ("EXCL", "X2", "", "Brain (rat)", "", "Vaporised cannabis."),
"GSE117925": E("Brain"), "GSE128561": E("Glia"), "GSE142571": E("mPFC; CeA"), "GSE143419": E("Brain regions"),
"GSE159136": E("Central amygdala (rat)"), "GSE194161": E("Brain-derived EVs"), "GSE194160": E("Brain-derived EVs"),
"GSE194159": E("Brain-derived EVs"), "GSE233763": E("PFC"),
}
