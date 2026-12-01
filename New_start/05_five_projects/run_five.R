# Five-project stage (supervisor's final instructions, 2026-12-01), step 2 of the final notebook: DESeq2 for every comparison of the
# instructions and one PCA file. Input: work/counts_<project>.tsv.gz and work/samples_<project>.tsv (assemble_five.py).
# Every comparison: the samples of its two groups only (all replicates, none left out), edgeR filterByExpr, DESeq2 Wald test,
# log2 fold change (MLE) and Benjamini-Hochberg padj; Significant = padj < 0.05 and |log2FC| > 0.5 (criterion of 2026-11-28).
# PRJNA342656 (d): age x nicotine interaction, ~ age + treatment + age:treatment on all 12 samples.
# PCA: variance stabilising transformation (blind), the 500 most variable genes (as DESeq2 plotPCA); colour = group, shape = sex
# read from the data.
# Outputs: results/deg/<project>__<comparison>.tsv.gz, results/deg_summary.tsv, results/PCA_five_projects.pdf (+ one PNG per page).
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(ggplot2); library(BiocParallel)})
args <- commandArgs(FALSE); me <- sub("--file=", "", args[grep("--file=", args)])
D <- normalizePath(dirname(me)); W <- file.path(D, "work"); OUT <- file.path(D, "results")
dir.create(file.path(OUT, "deg"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(OUT, "pca_png"), showWarnings = FALSE)
register(MulticoreParam(4))
G <- read.delim(gzfile(file.path(dirname(D), "03_nicotine/results/genes.tsv.gz")), colClasses = "character")
gname <- setNames(G$gene_name, G$gene_id)
load_p <- function(p) {
  s <- read.delim(file.path(W, paste0("samples_", p, ".tsv")), colClasses = "character"); s <- s[s$Status == "counted", ]
  cnt <- as.matrix(read.delim(gzfile(file.path(W, paste0("counts_", p, ".tsv.gz"))), row.names = 1, check.names = FALSE))
  rownames(s) <- s$Run; list(s = s, cnt = cnt[, s$Run])
}
# comparisons of the instructions: project, name, groups (numerator, denominator), region
CMP <- list(
  list("PRJNA873087", "WT-Nicotine vs WT-Water", "WT-Nicotine", "WT-Water", NA),
  list("PRJNA1177499", "Nicotine vs Saline (NAc)", "Nicotine", "Saline", NA),
  list("PRJNA480998", "Nicotine vs Control (NAc)", "Nicotine", "Control (TA)", NA),
  list("PRJNA1231526", "Nicotine vs Saline (HIP)", "Nicotine", "Saline", "HIP"),
  list("PRJNA1231526", "LPS vs Saline (PFC; not a nicotine comparison)", "LPS", "Saline", "PFC"),
  list("PRJNA342656", "7M-Nicotine vs 7M-Control", "7M-Nicotine", "7M-Control", NA),
  list("PRJNA342656", "18M-Nicotine vs 18M-Control", "18M-Nicotine", "18M-Control", NA),
  list("PRJNA342656", "18M-Control vs 7M-Control", "18M-Control", "7M-Control", NA),
  list("PRJNA342656", "18M-Nicotine vs 7M-Nicotine", "18M-Nicotine", "7M-Nicotine", NA))
fname <- function(p, n) file.path(OUT, "deg", paste0(p, "__", gsub("[^A-Za-z0-9]+", "_", n), ".tsv.gz"))
out_tab <- function(r, dds, num, den) {
  nd <- counts(dds, normalized = TRUE); grp <- as.character(colData(dds)$group)
  d <- data.frame(gene_id = rownames(r), gene_name = unname(gname[rownames(r)]), baseMean = r$baseMean, log2FoldChange = r$log2FoldChange,
                  lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
  if (!is.na(num)) { d[[paste0("mean_norm_", num)]] <- rowMeans(nd[, grp == num, drop = FALSE])
                     d[[paste0("mean_norm_", den)]] <- rowMeans(nd[, grp == den, drop = FALSE]) }
  d$Significant <- !is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) > 0.5
  d <- d[order(d$padj, d$pvalue, na.last = TRUE), ]; num_c <- sapply(d, is.numeric); d[num_c] <- lapply(d[num_c], signif, 5); d
}
S <- list()
for (cm in CMP) {
  p <- cm[[1]]; L <- load_p(p); s <- L$s
  k <- s$Group %in% c(cm[[3]], cm[[4]]) & (is.na(cm[[5]]) | s$Region == cm[[5]])
  s <- s[k, ]; cnt <- L$cnt[, s$Run]; s$group <- factor(s$Group, levels = c(cm[[4]], cm[[3]]))
  cnt <- cnt[filterByExpr(DGEList(cnt), group = s$group), ]
  dds <- DESeq(DESeqDataSetFromMatrix(cnt, s, ~ group), parallel = TRUE, quiet = TRUE)
  r <- results(dds, contrast = c("group", cm[[3]], cm[[4]]), alpha = 0.05)
  d <- out_tab(r, dds, cm[[3]], cm[[4]])
  write.table(d, gzfile(fname(p, cm[[2]])), sep = "\t", quote = FALSE, row.names = FALSE)
  S[[length(S) + 1]] <- data.frame(Project = p, Comparison = cm[[2]], n_numerator = sum(s$group == cm[[3]]), n_denominator = sum(s$group == cm[[4]]),
    Genes_tested = nrow(d), Significant = sum(d$Significant), Up = sum(d$Significant & d$log2FoldChange > 0),
    Down = sum(d$Significant & d$log2FoldChange < 0), padj_below_0.05 = sum(!is.na(d$padj) & d$padj < 0.05))
  message(sprintf("%-13s %-48s %2d v %2d  genes %5d  significant %4d", p, cm[[2]], S[[length(S)]]$n_numerator, S[[length(S)]]$n_denominator, nrow(d), sum(d$Significant)))
}
# PRJNA342656 (d): interaction
L <- load_p("PRJNA342656"); s <- L$s
s$age <- factor(s$Age, levels = c("7M", "18M")); s$treatment <- factor(ifelse(grepl("Nicotine", s$Group), "Nicotine", "Control"), levels = c("Control", "Nicotine"))
s$group <- factor(s$Group)
cnt <- L$cnt[filterByExpr(DGEList(L$cnt), group = s$group), ]
di <- DESeq(DESeqDataSetFromMatrix(cnt, s, ~ age + treatment + age:treatment), parallel = TRUE, quiet = TRUE)
ri <- results(di, name = "age18M.treatmentNicotine", alpha = 0.05)
d <- out_tab(ri, di, NA, NA); n <- "Interaction age x nicotine"
write.table(d, gzfile(fname("PRJNA342656", n)), sep = "\t", quote = FALSE, row.names = FALSE)
S[[length(S) + 1]] <- data.frame(Project = "PRJNA342656", Comparison = n, n_numerator = 12, n_denominator = NA, Genes_tested = nrow(d),
  Significant = sum(d$Significant), Up = sum(d$Significant & d$log2FoldChange > 0), Down = sum(d$Significant & d$log2FoldChange < 0),
  padj_below_0.05 = sum(!is.na(d$padj) & d$padj < 0.05))
SUM <- do.call(rbind, S); print(SUM, row.names = FALSE)
write.table(SUM, file.path(OUT, "deg_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# PCA file
PCA <- list(list("PRJNA873087", NA, NULL, "PFC, WT-Nicotine and WT-Water (all 8 samples)"),
            list("PRJNA1177499", NA, NULL, "NAc, nicotine and saline (all 8 samples)"),
            list("PRJNA480998", NA, NULL, "NAc, all 5 groups (all 24 samples)"),
            list("PRJNA480998", NA, c("Nicotine", "Control (TA)"), "NAc, nicotine and its control (the compared samples)"),
            list("PRJNA1231526", "HIP", NULL, "hippocampus, nicotine and saline (all 12 samples)"),
            list("PRJNA1231526", "PFC", NULL, "PFC, LPS and saline (all 8 samples; not a nicotine comparison)"),
            list("PRJNA342656", NA, NULL, "APP/PS1 hippocampus, 7 and 18 months (all 12 samples)"))
pdf(file.path(OUT, "PCA_five_projects.pdf"), width = 8.5, height = 6)
for (i in seq_along(PCA)) {
  x <- PCA[[i]]; L <- load_p(x[[1]]); s <- L$s
  if (!is.na(x[[2]])) s <- s[s$Region == x[[2]], ]
  if (!is.null(x[[3]])) s <- s[s$Group %in% x[[3]], ]
  cnt <- L$cnt[, s$Run]; cnt <- cnt[rowSums(cnt) > 0, ]
  v <- vst(DESeqDataSetFromMatrix(cnt, s, ~ 1), blind = TRUE)
  m <- assay(v); m <- m[order(-apply(m, 1, var))[1:500], ]
  pc <- prcomp(t(m)); pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Group = s$Group, Sex = s$Sex_from_data, Sample = s$Sample)
  g <- ggplot(df, aes(PC1, PC2, colour = Group, shape = Sex)) + geom_point(size = 3.5) +
    geom_text(aes(label = Sample), size = 2.6, vjust = -1.1, show.legend = FALSE) +
    labs(title = paste0(i, ". ", x[[1]], ": ", x[[4]]), subtitle = "VST, 500 most variable genes; shape = sex read from the data (Xist, Y genes)",
         x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
    scale_shape_manual(values = c(male = 16, female = 17, unclear = 15)) + theme_bw() + theme(plot.title = element_text(size = 11))
  print(g); ggsave(file.path(OUT, "pca_png", sprintf("pca_%d_%s.png", i, x[[1]])), g, width = 8.5, height = 6, dpi = 120)
}
invisible(dev.off())
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
message("done")
