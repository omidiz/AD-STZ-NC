# PRJNA873087 (prefrontal cortex, 11 months): disease, nicotine and reversal genes. Plan of the supervisor (2026-11-28), with the
# additions agreed on the same day (one model of all 15 samples, apeglm log2FC, leave-one-out check of the shared control, sex and
# clock flags, sensitivity analyses, GSEA beside the over-representation tests).
# Groups (from the sample names): WT-B = WT water (4 M), WT-N = WT nicotine (4 F), DKO-B = PS1/PS2 cDKO water (4 M),
#   DKO-N = cDKO nicotine (2 M, 1 F: DKO-N-3). Sex from the data (Xist, Y genes; 03_nicotine QC).
# Steps (numbering of the supervisor's file):
#   1-3  List A  DKO-Water vs WT-Water          (disease)
#        List B  DKO-Nicotine vs DKO-Water      (nicotine in the disease model)
#        List C  WT-Nicotine vs WT-Water        (nicotine in the wild type; sex equals group: exploratory)
#        model ~ group (4 levels, 15 samples); DEG = padj < 0.05 and |log2FC| > 0.5, log2FC shrunk with apeglm (MLE also reported)
#   B    reversal: genes in A and B; cases 1-4 by direction; leave-one-out over the 4 DKO-Water samples (shared control of A and B);
#        direction test: share of opposite directions among disease genes v all other genes (both with B p < 0.05)
#   C    genes of List B by their WT response (not significant / significant same / significant opposite)
#   D    interaction ~ genotype + treatment + genotype:treatment (15 samples), padj < 0.05; sensitivity with sex in the model
#   E    one table of all genes of A, B, C, interaction, lenient reversal
#   F    groups: Strong (A, B opposite, interaction padj < 0.05), Disease-associated reversal (A, B opposite, interaction n.s.),
#        General nicotine-responsive (B and C, same direction)
#   G    over-representation (GO BP, KEGG, Reactome; msigdbr 7.5.1; universe = expressed genes), GSEA (fgsea) on the full ranked
#        lists, pathway-level reversal, the pathways named by the supervisor; STRING network: string_network.py
# Flags: genes on chromosome X or Y (sex), circadian and glucocorticoid-responsive genes (time of day of sampling).
# Sensitivity: List B without DKO-N-3 (the only female of the DKO groups).
# Run (Kaggle, from 03_nicotine/kaggle/run.sh, ROLE=reversal):  Rscript New_start/04_PRJNA873087_reversal/run_reversal.R
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(fgsea); library(msigdbr); library(openxlsx)
  library(BiocParallel); library(ggplot2)})
set.seed(1)
args <- commandArgs(FALSE); me <- sub("--file=", "", args[grep("--file=", args)])
D <- normalizePath(dirname(me)); NIC <- file.path(dirname(D), "03_nicotine")
OUT <- file.path(D, "results"); FIG <- file.path(OUT, "figures"); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
register(MulticoreParam(4))
PADJ <- 0.05; LFC <- 0.5
say <- function(...) message(sprintf(...))

# ---------------------------------------------------------------- data
rd <- function(f) read.delim(gzfile(f), row.names = 1, check.names = FALSE)
cw <- rd(file.path(NIC, "results/counts/PRJNA873087_PFC_WT_featurecounts.tsv.gz"))
cd <- rd(file.path(NIC, "results/counts/PRJNA873087_PFC_DKO_featurecounts.tsv.gz"))
cnt <- as.matrix(cbind(cw, cd[rownames(cw), ]))
s <- rbind(read.delim(file.path(NIC, "results/counts/PRJNA873087_PFC_WT_samples.tsv"), colClasses = "character"),
           read.delim(file.path(NIC, "results/counts/PRJNA873087_PFC_DKO_samples.tsv"), colClasses = "character"))
s$genotype <- factor(ifelse(grepl("^WT", s$Sample), "WT", "DKO"), levels = c("WT", "DKO"))
s$treatment <- factor(ifelse(s$Group == "treated", "Nicotine", "Water"), levels = c("Water", "Nicotine"))
s$sex <- factor(ifelse(s$Sex_from_data == "female", "female", "male"), levels = c("male", "female"))
s$g <- factor(paste(s$genotype, s$treatment, sep = "_"), levels = c("WT_Water", "WT_Nicotine", "DKO_Water", "DKO_Nicotine"))
rownames(s) <- s$Run; cnt <- cnt[, s$Run]; storage.mode(cnt) <- "integer"
print(table(s$g, s$sex))
G <- read.delim(gzfile(file.path(NIC, "results/genes.tsv.gz")), colClasses = "character"); rownames(G) <- G$gene_id
keep <- filterByExpr(DGEList(cnt), group = s$g); cnt <- cnt[keep, ]
say("genes tested: %d of %d", nrow(cnt), length(keep))
sym <- G[rownames(cnt), "gene_name"]; sym[is.na(sym) | sym == ""] <- rownames(cnt)[is.na(sym) | sym == ""]
names(sym) <- rownames(cnt)
chrom <- setNames(G[rownames(cnt), "chrom"], rownames(cnt))
CLOCK <- c("Dbp", "Tef", "Hlf", "Nr1d1", "Nr1d2", "Per1", "Per2", "Per3", "Cry1", "Cry2", "Arntl", "Clock", "Npas2", "Ciart",
           "Bhlhe40", "Bhlhe41", "Nfil3", "Rorc", "Rora", "Tsc22d3", "Fkbp5", "Sgk1", "Sult1a1", "Klf9", "Zbtb16", "Cdkn1a")
flag_sex <- chrom %in% c("X", "Y"); names(flag_sex) <- rownames(cnt)
flag_clock <- sym %in% CLOCK; names(flag_clock) <- rownames(cnt)

# ---------------------------------------------------------------- models
tab <- function(r, sh = NULL) {
  data.frame(gene_id = rownames(r), gene = unname(sym[rownames(r)]), chrom = unname(chrom[rownames(r)]), baseMean = r$baseMean,
             log2FC = if (is.null(sh)) r$log2FoldChange else sh$log2FoldChange, log2FC_MLE = r$log2FoldChange, lfcSE_MLE = r$lfcSE,
             stat = r$stat, pvalue = r$pvalue, padj = r$padj, row.names = rownames(r))
}
dds <- DESeq(DESeqDataSetFromMatrix(cnt, s, ~ g), parallel = TRUE, quiet = TRUE)
A  <- tab(results(dds, name = "g_DKO_Water_vs_WT_Water", alpha = PADJ),
          lfcShrink(dds, coef = "g_DKO_Water_vs_WT_Water", type = "apeglm", quiet = TRUE))
Cc <- tab(results(dds, name = "g_WT_Nicotine_vs_WT_Water", alpha = PADJ),
          lfcShrink(dds, coef = "g_WT_Nicotine_vs_WT_Water", type = "apeglm", quiet = TRUE))
d2 <- dds; d2$g <- relevel(d2$g, "DKO_Water"); d2 <- nbinomWaldTest(d2, quiet = TRUE)
B  <- tab(results(d2, name = "g_DKO_Nicotine_vs_DKO_Water", alpha = PADJ),
          lfcShrink(d2, coef = "g_DKO_Nicotine_vs_DKO_Water", type = "apeglm", quiet = TRUE))
# DKO-Nicotine v WT-Water (does the nicotine-treated model end near the healthy control?), MLE only
R  <- tab(results(dds, contrast = c("g", "DKO_Nicotine", "WT_Water"), alpha = PADJ))
di <- DESeq(DESeqDataSetFromMatrix(cnt, s, ~ genotype + treatment + genotype:treatment), parallel = TRUE, quiet = TRUE)
I  <- tab(results(di, name = "genotypeDKO.treatmentNicotine", alpha = PADJ),
          lfcShrink(di, coef = "genotypeDKO.treatmentNicotine", type = "apeglm", quiet = TRUE))
dis <- DESeq(DESeqDataSetFromMatrix(cnt, s, ~ sex + genotype + treatment + genotype:treatment), parallel = TRUE, quiet = TRUE)
Is <- tab(results(dis, name = "genotypeDKO.treatmentNicotine", alpha = PADJ))
s14 <- s[s$Sample != "DKO-N-3", ]
d14 <- DESeq(DESeqDataSetFromMatrix(cnt[, s14$Run], s14, ~ g), parallel = TRUE, quiet = TRUE)
B14 <- tab(results(d14, contrast = c("g", "DKO_Nicotine", "DKO_Water"), alpha = PADJ))
nd <- counts(dds, normalized = TRUE)
gm <- sapply(levels(s$g), function(l) rowMeans(nd[, s$g == l, drop = FALSE]))
say("models fitted")
full <- list("DKO-Water vs WT-Water" = A, "DKO-Nicotine vs DKO-Water" = B, "WT-Nicotine vs WT-Water" = Cc,
             "Interaction genotype x nicotine" = I, "DKO-Nicotine vs WT-Water" = R,
             "Sens Interaction with sex" = Is, "Sens DKO-Nicotine vs DKO-Water without DKO-N-3" = B14)
for (n in names(full)) write.table(full[[n]][order(full[[n]]$pvalue), ], gzfile(file.path(OUT, paste0(gsub(" ", "_", n), ".tsv.gz"))),
                                   sep = "\t", quote = FALSE, row.names = FALSE)

sig <- function(x) !is.na(x$padj) & x$padj < PADJ & abs(x$log2FC) > LFC
sigMLE <- function(x) !is.na(x$padj) & x$padj < PADJ & abs(x$log2FC_MLE) > LFC
inA <- sig(A); inB <- sig(B); inC <- sig(Cc); inI <- !is.na(I$padj) & I$padj < PADJ
names(inA) <- names(inB) <- names(inC) <- names(inI) <- rownames(A)

# ---------------------------------------------------------------- step B: reversal
dirA <- sign(A$log2FC); dirB <- sign(B$log2FC); dirC <- sign(Cc$log2FC)
both <- inA & inB
case <- ifelse(!both, NA, ifelse(dirA > 0 & dirB < 0, "1 up in disease, down with nicotine (reversal)",
               ifelse(dirA < 0 & dirB > 0, "2 down in disease, up with nicotine (reversal)",
               ifelse(dirA > 0, "3 up in disease, up with nicotine", "4 down in disease, down with nicotine"))))
names(case) <- rownames(A)
rev_strict <- both & dirA != dirB
rev_lenient <- inA & !is.na(B$pvalue) & B$pvalue < 0.05 & dirA != dirB
# leave-one-out over the shared control (DKO-Water): a reversal gene must keep both directions and p < 0.05 in A and B
loo_ok <- setNames(rep(TRUE, nrow(A)), rownames(A))
for (out in s$Sample[s$g == "DKO_Water"]) {
  sl <- s[s$Sample != out, ]
  dl <- DESeq(DESeqDataSetFromMatrix(cnt[, sl$Run], sl, ~ g), parallel = TRUE, quiet = TRUE)
  la <- results(dl, contrast = c("g", "DKO_Water", "WT_Water")); lb <- results(dl, contrast = c("g", "DKO_Nicotine", "DKO_Water"))
  ok <- !is.na(la$pvalue) & !is.na(lb$pvalue) & la$pvalue < 0.05 & lb$pvalue < 0.05 &
        sign(la$log2FoldChange) == dirA & sign(lb$log2FoldChange) == dirB
  loo_ok <- loo_ok & ok
  say("leave-one-out without %s done", out)
}
# direction test: among genes with B p < 0.05, share with the opposite direction to A, disease genes v all other genes
bp <- !is.na(B$pvalue) & B$pvalue < 0.05
opp <- dirA != dirB
ft <- fisher.test(table(factor(inA[bp], c(TRUE, FALSE)), factor(opp[bp], c(TRUE, FALSE))))
dir_test <- data.frame(
  Set = c("Disease genes (List A), B p < 0.05", "All other genes, B p < 0.05"),
  n = c(sum(bp & inA), sum(bp & !inA)), opposite = c(sum(bp & inA & opp), sum(bp & !inA & opp)),
  same = c(sum(bp & inA & !opp), sum(bp & !inA & !opp)))
dir_test$share_opposite <- round(dir_test$opposite / pmax(dir_test$n, 1), 3)
dir_test$fisher_p <- c(signif(ft$p.value, 3), NA); dir_test$odds_ratio <- c(signif(unname(ft$estimate), 3), NA)
rho_AB <- cor(A$log2FC_MLE, B$log2FC_MLE, method = "spearman", use = "complete.obs")

# ---------------------------------------------------------------- step C and F
wt_resp <- ifelse(!inB, NA, ifelse(!inC, "WT not significant (candidate disease-dependent response)",
                  ifelse(dirC == dirB, "WT significant, same direction (probably general nicotine response)",
                         "WT significant, opposite direction (different response in the two backgrounds)")))
grpF <- mapply(function(st, rv, gen) paste(c(if (st) "1 Strong candidate", if (rv && !st) "2 Disease-associated reversal candidate",
                                             if (gen) "3 General nicotine-responsive"), collapse = "; "),
               rev_strict & inI, rev_strict, inB & inC & dirB == dirC)

# ---------------------------------------------------------------- step E: one table
genes <- rownames(A)[inA | inB | inC | inI | rev_lenient]
E <- data.frame(Gene = sym[genes], gene_id = genes, chrom = chrom[genes],
  Disease_log2FC = A[genes, "log2FC"], Disease_padj = A[genes, "padj"],
  DKO_nicotine_log2FC = B[genes, "log2FC"], DKO_nicotine_padj = B[genes, "padj"],
  WT_nicotine_log2FC = Cc[genes, "log2FC"], WT_nicotine_padj = Cc[genes, "padj"],
  Interaction_log2FC = I[genes, "log2FC"], Interaction_padj = I[genes, "padj"],
  In_List_A = inA[genes], In_List_B = inB[genes], In_List_C = inC[genes], Interaction_sig = inI[genes],
  Reversal_case = case[genes], Reversal_lenient = rev_lenient[genes], Reversal_robust_leave_one_out = ifelse(rev_lenient[genes], loo_ok[genes], NA),
  WT_response = wt_resp[match(genes, rownames(A))], Group_F = grpF[match(genes, rownames(A))],
  DKOnic_vs_WTwater_log2FC = R[genes, "log2FC_MLE"], DKOnic_vs_WTwater_padj = R[genes, "padj"],
  Flag_sex_chromosome = flag_sex[genes], Flag_circadian_glucocorticoid = flag_clock[genes],
  Sens_B_without_DKO_N3_log2FC = B14[genes, "log2FC_MLE"], Sens_B_without_DKO_N3_padj = B14[genes, "padj"],
  Sens_Interaction_with_sex_padj = Is[genes, "padj"],
  setNames(as.data.frame(round(gm[genes, , drop = FALSE], 1)), paste0("mean_norm_", levels(s$g))), check.names = FALSE)
E <- E[order(!grepl("^1", E$Group_F), !grepl("^2", E$Group_F), !E$Reversal_lenient, E$Disease_padj), ]
num <- sapply(E, is.numeric); E[num] <- lapply(E[num], signif, digits = 4)
rownames(E) <- NULL

# ---------------------------------------------------------------- step G: pathways
ORA <- NULL; GS <- data.frame(Contrast = character(), pvalue = numeric()); PR <- data.frame(note = "pathway step failed")
TG <- PR
tryCatch({
coll <- list(GO_BP = msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP"),
             KEGG = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:KEGG"),
             Reactome = msigdbr(species = "Mus musculus", category = "C2", subcategory = "CP:REACTOME"))
universe <- unique(sym)
sets <- lapply(coll, function(m) { m <- m[m$gene_symbol %in% universe, ]; l <- split(m$gene_symbol, m$gs_name)
  l <- lapply(l, unique); l[lengths(l) >= 10 & lengths(l) <= 500] })
say("gene sets: %s", paste(names(sets), lengths(sets), collapse = ", "))
ora <- function(genes, label) {
  genes <- unique(intersect(genes, universe)); if (length(genes) < 5) return(NULL)
  do.call(rbind, lapply(names(sets), function(cn) {
    S <- sets[[cn]]; k <- vapply(S, function(x) sum(x %in% genes), 1L); M <- lengths(S)
    p <- phyper(k - 1, M, length(universe) - M, length(genes), lower.tail = FALSE)
    d <- data.frame(List = label, Collection = cn, Pathway = names(S), Set_size = M, List_size = length(genes), Overlap = k,
                    Fold = round(k / (M * length(genes) / length(universe)), 2), pvalue = p, padj = p.adjust(p, "BH"),
                    Genes = vapply(S, function(x) paste(sort(intersect(x, genes)), collapse = ","), ""))
    d[d$Overlap >= 2, ]
  }))
}
L <- list("List A (disease) all" = sym[inA], "List A up" = sym[inA & dirA > 0], "List A down" = sym[inA & dirA < 0],
          "List B (nicotine in DKO)" = sym[inB], "List C (nicotine in WT)" = sym[inC & !flag_sex],
          "Reversal (strict)" = sym[rev_strict], "Reversal (lenient)" = sym[rev_lenient],
          "Strong candidates" = sym[rev_strict & inI])
ORA <- do.call(rbind, lapply(names(L), function(n) ora(L[[n]], n)))
if (!is.null(ORA)) { ORA <- ORA[order(ORA$List, ORA$pvalue), ]; ORA <- ORA[ORA$pvalue < 0.05, ] }
ranks <- function(x, drop_sex = FALSE) { x <- x[!is.na(x$stat) & (!drop_sex | !flag_sex[rownames(x)]), ]
  x <- x[order(-abs(x$stat)), ]; x <- x[!duplicated(x$gene), ]; sort(setNames(x$stat, x$gene)) }
RK <- list(A = ranks(A), B = ranks(B), C = ranks(Cc, TRUE), Interaction = ranks(I, TRUE))
GS <- do.call(rbind, lapply(names(RK), function(k) do.call(rbind, lapply(names(sets), function(cn) {
  f <- suppressWarnings(fgsea(sets[[cn]], RK[[k]], minSize = 15, maxSize = 500, BPPARAM = MulticoreParam(4)))
  data.frame(Contrast = k, Collection = cn, Pathway = f$pathway, Size = f$size, NES = round(f$NES, 3), pvalue = f$pval, padj = f$padj,
             Leading_edge = vapply(f$leadingEdge, function(x) paste(head(x, 25), collapse = ","), ""))
}))))
say("GSEA done: %d rows", nrow(GS))
wide <- reshape(GS[, c("Contrast", "Collection", "Pathway", "NES", "pvalue", "padj")], idvar = c("Collection", "Pathway"),
                timevar = "Contrast", direction = "wide")
PR <- wide[!is.na(wide$padj.A) & wide$padj.A < PADJ & !is.na(wide$pvalue.B) & wide$pvalue.B < 0.05, ]
PR$Direction <- ifelse(sign(PR$NES.A) != sign(PR$NES.B), "reversal (opposite in disease and nicotine)", "same direction")
PR <- PR[order(PR$Direction, PR$padj.A), ]
TARGET <- "CHOLINERGIC|ACETYLCHOLINE|NICOTIN|NEUROINFLAM|MICROGLI|CYTOKINE|SYNAPTIC_PLASTICITY|LONG_TERM_POTENTIATION|GLUTAMAT|MAPK|PI3K|CALCIUM_SIGNALING|INFLAMMATORY_RESPONSE"
TG <- wide[grepl(TARGET, wide$Pathway), ]; TG <- TG[order(TG$padj.A), ]

}, error = function(e) message("PATHWAY STEP FAILED: ", conditionMessage(e)))
# ---------------------------------------------------------------- figures
tryCatch({
pca_d <- vst(dds, blind = TRUE); pc <- plotPCA(pca_d, intgroup = c("g", "sex"), returnData = TRUE, ntop = 500)
pc$Sample <- s[as.character(pc$name), "Sample"]; pv <- round(100 * attr(pc, "percentVar"))
ggsave(file.path(FIG, "pca_15_samples.png"), ggplot(pc, aes(PC1, PC2, colour = g, shape = sex, label = Sample)) + geom_point(size = 3) +
  geom_text(size = 2.5, vjust = -1, show.legend = FALSE) + labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
  title = "PRJNA873087, 15 samples (VST, top 500 genes)", colour = "group") + theme_bw(), width = 7, height = 5, dpi = 150)
vol <- function(x, title, f) {
  x <- x[!is.na(x$padj), ]; x$sig <- ifelse(sig(x), ifelse(x$log2FC > 0, "up", "down"), "n.s.")
  top <- x[x$sig != "n.s.", ]; top <- head(top[order(top$padj), ], 15)
  p <- ggplot(x, aes(log2FC, -log10(pvalue), colour = sig)) + geom_point(size = 0.6) +
    scale_colour_manual(values = c(up = "#d62728", down = "#1f77b4", n.s. = "grey75")) +
    geom_vline(xintercept = c(-LFC, LFC), lty = 2, lwd = 0.3) + labs(title = sprintf("%s: %d up, %d down", title, sum(x$sig == "up"), sum(x$sig == "down")),
    x = "log2 fold change (apeglm)", colour = "") + theme_bw()
  if (nrow(top)) p <- p + geom_text(data = top, aes(label = gene), size = 2.3, vjust = -0.6, colour = "black")
  ggsave(file.path(FIG, f), p, width = 6, height = 4.5, dpi = 150)
}
vol(A, "List A: DKO-Water vs WT-Water", "volcano_A_disease.png")
vol(B, "List B: DKO-Nicotine vs DKO-Water", "volcano_B_nicotine_DKO.png")
vol(Cc, "List C: WT-Nicotine vs WT-Water", "volcano_C_nicotine_WT.png")
vol(I, "Interaction (genotype x nicotine)", "volcano_interaction.png")
sc <- data.frame(A = A$log2FC, B = B$log2FC, cls = ifelse(rev_strict, "reversal (strict)", ifelse(rev_lenient, "reversal (lenient)",
                 ifelse(inA, "disease gene", "other"))), gene = A$gene)
sc <- sc[order(sc$cls != "other"), ]
lab <- sc[sc$cls %in% c("reversal (strict)", "reversal (lenient)"), ]; lab <- head(lab[order(-abs(lab$A)), ], 25)
ggsave(file.path(FIG, "reversal_scatter.png"), ggplot(sc, aes(A, B, colour = cls)) + geom_point(size = 0.7) +
  scale_colour_manual(values = c("reversal (strict)" = "#d62728", "reversal (lenient)" = "#ff7f0e", "disease gene" = "#1f77b4", other = "grey80")) +
  geom_hline(yintercept = 0, lwd = 0.3) + geom_vline(xintercept = 0, lwd = 0.3) + geom_text(data = lab, aes(label = gene), size = 2.3, vjust = -0.6, colour = "black") +
  labs(x = "disease log2FC (DKO-Water vs WT-Water)", y = "nicotine log2FC in DKO (DKO-Nicotine vs DKO-Water)", colour = "",
       title = sprintf("Disease v nicotine effect (Spearman rho, all genes = %.2f)", rho_AB)) + theme_bw(), width = 7, height = 5.5, dpi = 150)

}, error = function(e) message("FIGURES FAILED: ", conditionMessage(e)))

# ---------------------------------------------------------------- outputs
lst <- function(x, k) { y <- x[k, ]; y <- y[order(y$padj), ]; y$Flag_sex_chromosome <- flag_sex[rownames(y)]
  y$Flag_circadian_glucocorticoid <- flag_clock[rownames(y)]; y }
SUM <- data.frame(Item = c("Samples (WT-Water, WT-Nicotine, DKO-Water, DKO-Nicotine)", "Genes tested",
  "List A DEG (up/down)", "List A DEG with MLE log2FC", "List B DEG (up/down)", "List B DEG with MLE log2FC",
  "List C DEG (up/down)", "List C DEG, sex-chromosome genes", "List C DEG, circadian/glucocorticoid genes",
  "Interaction padj < 0.05", "Interaction padj < 0.05 with sex in the model",
  "Reversal strict (A and B DEG, opposite)", "  case 1 / case 2", "Same direction (case 3 / case 4)",
  "Reversal strict, robust in leave-one-out", "Reversal lenient (A DEG, B p < 0.05 opposite)", "Reversal lenient, robust in leave-one-out",
  "Strong candidates (group 1)", "Disease-associated reversal (group 2)", "General nicotine-responsive (group 3)",
  "List B DEG without DKO-N-3 (padj < 0.05, |MLE log2FC| > 0.5)", "Spearman rho of disease and DKO-nicotine log2FC, all genes"),
  Value = c(paste(table(s$g), collapse = ", "), nrow(A),
  sprintf("%d (%d/%d)", sum(inA), sum(inA & dirA > 0), sum(inA & dirA < 0)), sum(sigMLE(A)),
  sprintf("%d (%d/%d)", sum(inB), sum(inB & dirB > 0), sum(inB & dirB < 0)), sum(sigMLE(B)),
  sprintf("%d (%d/%d)", sum(inC), sum(inC & dirC > 0), sum(inC & dirC < 0)), sum(inC & flag_sex), sum(inC & flag_clock),
  sum(inI), sum(!is.na(Is$padj) & Is$padj < PADJ),
  sum(rev_strict), sprintf("%d / %d", sum(both & dirA > 0 & dirB < 0), sum(both & dirA < 0 & dirB > 0)),
  sprintf("%d / %d", sum(both & dirA > 0 & dirB > 0), sum(both & dirA < 0 & dirB < 0)),
  sum(rev_strict & loo_ok), sum(rev_lenient), sum(rev_lenient & loo_ok),
  sum(rev_strict & inI), sum(rev_strict & !inI), sum(inB & inC & dirB == dirC),
  sum(sigMLE(B14)), round(rho_AB, 3)))
print(SUM, row.names = FALSE); print(dir_test, row.names = FALSE)
write.table(SUM, file.path(OUT, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dir_test, file.path(OUT, "direction_test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(E, file.path(OUT, "Table_E_all_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (n in c("Reversal (strict)", "Reversal (lenient)", "List A (disease) all", "List B (nicotine in DKO)"))
  writeLines(sort(unique(L[[n]])), file.path(OUT, paste0("genes_", gsub("[^A-Za-z]+", "_", n), ".txt")))
guide <- data.frame(Sheet = c("Summary", "List_A", "List_B", "List_C", "Interaction", "Reversal_A_and_B", "Direction_test", "Step_C",
  "Table_E", "Groups_F", "ORA", "GSEA", "Pathway_reversal", "Target_pathways"),
  Content = c("key numbers", "DKO-Water vs WT-Water: padj < 0.05 and |log2FC| > 0.5 (apeglm)", "DKO-Nicotine vs DKO-Water (same rule)",
  "WT-Nicotine vs WT-Water (same rule; nicotine = 4 females, water = 4 males: sex equals group, exploratory)",
  "interaction genotype x nicotine, padj < 0.05 (15 samples)", "genes in List A and List B with the four cases of step B",
  "share of opposite directions among disease genes v other genes (B p < 0.05): the shared DKO-Water group makes opposite directions likelier for every gene",
  "genes of List B by their response in the wild type", "all genes of A, B, C, interaction, lenient reversal, with every value and flag",
  "genes of Table E in a group of step F", "over-representation (GO BP, KEGG, Reactome; universe = expressed genes), p < 0.05 shown",
  "GSEA (fgsea) on all genes ranked by the Wald statistic: A, B, C and interaction (C and interaction without X/Y genes)",
  "pathways significant in A (padj < 0.05) and changed by nicotine in DKO (p < 0.05): opposite or same direction",
  "pathways named by the supervisor (cholinergic, nicotinic receptors, inflammation, microglia, cytokines, synaptic plasticity, glutamate, MAPK, PI3K-Akt, calcium)"))
wb <- createWorkbook()
for (x in list(list("Guide", guide), list("Summary", SUM), list("List_A", lst(A, inA)), list("List_B", lst(B, inB)), list("List_C", lst(Cc, inC)),
               list("Interaction", lst(I, inI)), list("Reversal_A_and_B", E[!is.na(E$Reversal_case), ]), list("Direction_test", dir_test),
               list("Step_C", E[E$In_List_B, c("Gene", "DKO_nicotine_log2FC", "DKO_nicotine_padj", "WT_nicotine_log2FC", "WT_nicotine_padj", "WT_response", "Interaction_padj", "Flag_sex_chromosome", "Flag_circadian_glucocorticoid")]),
               list("Table_E", E), list("Groups_F", E[E$Group_F != "", ]), list("ORA", if (is.null(ORA)) data.frame(note = "lists < 5 genes") else ORA),
               list("GSEA", GS[GS$pvalue < 0.05, ]), list("Pathway_reversal", PR), list("Target_pathways", TG))) {
  addWorksheet(wb, x[[1]]); writeData(wb, x[[1]], x[[2]]); freezePane(wb, x[[1]], firstRow = TRUE) }
saveWorkbook(wb, file.path(OUT, "PRJNA873087_reversal.xlsx"), overwrite = TRUE)
write.table(GS, gzfile(file.path(OUT, "GSEA_all.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(ORA)) write.table(ORA, file.path(OUT, "ORA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(PR, file.path(OUT, "pathway_reversal.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(TG, file.path(OUT, "target_pathways.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("done")
