# Five-project stage, revision of 2026-12-13: differential expression of the three microarray series (as GEO2R: the deposited
# normalised values, log2 where they are not yet, limma lmFit + eBayes, Benjamini-Hochberg). Significant = adj.P.Val < 0.05 and
# |logFC| > 0.5 (as the RNA-seq tables). Probe IDs annotated with the Bioconductor annotation packages of the three platforms.
#   GSE181547  C57BL/6J chronic nicotine v C57BL/6J chronic saline (NAc)
#   GSE66451   LHb and MHb nicotine v control: 1 array per group, so only log2 fold changes, no test
#   GSE6388    neocortex and hippocampus: nicotine v saline (each region on its own; the kainate arrays are not used)
# PCA: the samples of each comparison, the 500 most variable probes.
# Input: work/micro_<GSE>_expr.tsv.gz, work/micro_<GSE>_samples.tsv (prep_micro.py).
# Output: results/micro/<GSE>__<comparison>.tsv.gz, results/micro_summary.tsv, results/PCA_microarray.pdf (+ PNGs).
suppressPackageStartupMessages({library(limma); library(ggplot2); library(AnnotationDbi)})
args <- commandArgs(FALSE); me <- sub("--file=", "", args[grep("--file=", args)])
D <- normalizePath(dirname(me)); W <- file.path(D, "work"); OUT <- file.path(D, "results")
dir.create(file.path(OUT, "micro"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(OUT, "pca_png"), showWarnings = FALSE)
DB <- c(GSE181547 = "mta10transcriptcluster.db", GSE66451 = "mogene20sttranscriptcluster.db", GSE6388 = "mgu74av2.db")
ann <- function(gse, ids) {
  out <- data.frame(ID = ids, Gene_symbol = NA_character_, Gene_name = NA_character_)
  tryCatch({
    suppressPackageStartupMessages(library(DB[[gse]], character.only = TRUE)); db <- get(DB[[gse]])
    out$Gene_symbol <- unname(mapIds(db, ids, "SYMBOL", "PROBEID", multiVals = "first"))
    out$Gene_name <- unname(mapIds(db, ids, "GENENAME", "PROBEID", multiVals = "first"))
  }, error = function(e) message("annotation of ", gse, " failed: ", conditionMessage(e)))
  out
}
load_m <- function(gse) {
  X <- as.matrix(read.delim(gzfile(file.path(W, paste0("micro_", gse, "_expr.tsv.gz"))), row.names = 1, check.names = FALSE))
  s <- read.delim(file.path(W, paste0("micro_", gse, "_samples.tsv")), colClasses = "character")
  qx <- quantile(X, c(0, 0.25, 0.5, 0.99), na.rm = TRUE)   # GEO2R rule: log2 when the values are not yet on a log scale
  if (qx[4] > 100 || (qx[4] - qx[1] > 50 && qx[2] > 0)) { X[X < 1] <- 1; X <- log2(X); message(gse, ": log2 applied") }
  list(X = X[, s$GSM], s = s)
}
CMP <- list(list("GSE181547", "C57BL/6J chronic nicotine vs chronic saline (NAc)", "C57BL/6J chronic nicotine", "C57BL/6J chronic saline", NA),
            list("GSE66451", "Nicotine vs Control (LHb; 1 v 1, no test)", "Nicotine", "Control", "LHb"),
            list("GSE66451", "Nicotine vs Control (MHb; 1 v 1, no test)", "Nicotine", "Control", "MHb"),
            list("GSE6388", "Nicotine vs Saline (neocortex)", "Nicotine", "Saline", "neocortex"),
            list("GSE6388", "Nicotine vs Saline (hippocampus)", "Nicotine", "Saline", "hippocampus"))
fname <- function(g, n) file.path(OUT, "micro", paste0(g, "__", gsub("[^A-Za-z0-9]+", "_", n), ".tsv.gz"))
S <- list(); pages <- list()
for (cm in CMP) {
  g <- cm[[1]]; L <- load_m(g); s <- L$s
  k <- s$Group %in% c(cm[[3]], cm[[4]]) & (is.na(cm[[5]]) | s$Region == cm[[5]]); s <- s[k, ]; X <- L$X[, s$GSM, drop = FALSE]
  X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
  grp <- factor(ifelse(s$Group == cm[[3]], "case", "ctrl"), levels = c("ctrl", "case"))
  a <- ann(g, rownames(X))
  if (min(table(grp)) >= 2) {
    fit <- eBayes(lmFit(X, model.matrix(~ grp)))
    t <- topTable(fit, coef = "grpcase", number = Inf, sort.by = "none")
    d <- data.frame(a, AveExpr = t$AveExpr, log2FoldChange = t$logFC, t = t$t, P.Value = t$P.Value, adj.P.Val = t$adj.P.Val)
    d$Significant <- !is.na(d$adj.P.Val) & d$adj.P.Val < 0.05 & abs(d$log2FoldChange) > 0.5
    d <- d[order(d$adj.P.Val, d$P.Value), ]
  } else {
    lfc <- rowMeans(X[, grp == "case", drop = FALSE]) - rowMeans(X[, grp == "ctrl", drop = FALSE])
    d <- data.frame(a, AveExpr = rowMeans(X), log2FoldChange = lfc, t = NA, P.Value = NA, adj.P.Val = NA, Significant = NA)
    d$Changed_2fold_no_test <- abs(lfc) >= 1
    d <- d[order(-abs(d$log2FoldChange)), ]
  }
  d[[paste0("mean_", cm[[3]])]] <- rowMeans(X[d$ID, grp == "case", drop = FALSE])
  d[[paste0("mean_", cm[[4]])]] <- rowMeans(X[d$ID, grp == "ctrl", drop = FALSE])
  num <- sapply(d, is.numeric); d[num] <- lapply(d[num], signif, 5)
  write.table(d, gzfile(fname(g, cm[[2]])), sep = "\t", quote = FALSE, row.names = FALSE)
  S[[length(S) + 1]] <- data.frame(Series = g, Comparison = cm[[2]], n_case = sum(grp == "case"), n_control = sum(grp == "ctrl"),
    Probes = nrow(d), Significant = if (all(is.na(d$Significant))) NA else sum(d$Significant, na.rm = TRUE),
    Up = if (all(is.na(d$Significant))) NA else sum(d$Significant & d$log2FoldChange > 0, na.rm = TRUE),
    Down = if (all(is.na(d$Significant))) NA else sum(d$Significant & d$log2FoldChange < 0, na.rm = TRUE),
    Changed_2fold_no_test = if (is.null(d$Changed_2fold_no_test)) NA else sum(d$Changed_2fold_no_test))
  message(sprintf("%-10s %-52s %d v %d  probes %d  significant %s", g, cm[[2]], sum(grp == "case"), sum(grp == "ctrl"), nrow(d), S[[length(S)]]$Significant))
  if (ncol(X) >= 3) pages[[length(pages) + 1]] <- list(g, cm[[2]], X, s)
}
SUM <- do.call(rbind, S); print(SUM, row.names = FALSE)
write.table(SUM, file.path(OUT, "micro_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pdf(file.path(OUT, "PCA_microarray.pdf"), width = 8.5, height = 6)
for (i in seq_along(pages)) {
  p <- pages[[i]]; X <- p[[3]]; X <- X[order(-apply(X, 1, var))[1:500], ]
  pc <- prcomp(t(X)); pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Group = p[[4]]$Group, Sample = p[[4]]$Sample)
  gg <- ggplot(df, aes(PC1, PC2, colour = Group)) + geom_point(size = 3.5) + geom_text(aes(label = Sample), size = 2.6, vjust = -1.1, show.legend = FALSE) +
    labs(title = paste0("M", i, ". ", p[[1]], ": ", p[[2]]), subtitle = "microarray (deposited normalised values, log2), 500 most variable probes",
         x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) + theme_bw() + theme(plot.title = element_text(size = 11))
  print(gg); ggsave(file.path(OUT, "pca_png", sprintf("pca_M%d_%s.png", i, p[[1]])), gg, width = 8.5, height = 6, dpi = 120)
}
invisible(dev.off()); message("done")
