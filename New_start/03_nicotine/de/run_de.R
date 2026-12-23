# DEG stage of the nicotine side (new start, 2026-11-19). For every analysis of de_analyses.tsv and both count tables
# (STAR + featureCounts, salmon), differential expression treated v control with DESeq2 and with limma-voom.
# Methods (fixed before any result):
#   samples      the comparison's samples minus Leave_out (de_analyses.tsv); covariates from de_samples.tsv
#   design       ~ covariates + group (control = reference). A covariate is dropped only if the design is not of full rank or
#                leaves < 2 residual degrees of freedom; the covariates used are written to the summary
#   genes        edgeR::filterByExpr on the group (the same genes for both methods within one count table)
#   DESeq2       DESeq (Wald test), results(name = "group_treated_vs_control", alpha = 0.05): log2 fold change, its SE, Wald
#                statistic, p value, adjusted p value (Benjamini-Hochberg, DESeq2's independent filtering)
#   limma-voom   TMM normalisation, voom, lmFit, eBayes, topTable(coef = "grouptreated"): logFC, AveExpr, t, p value, BH-adjusted p value
#   DEG          adjusted p value < 0.05 (no fold-change threshold; the fold change is reported)
# Every step on 4 cores (DESeq2 through BiocParallel; the analyses in parallel with mclapply).
# Run (Kaggle, from run.sh):  Rscript New_start/03_nicotine/de/run_de.R
# Outputs: New_start/03_nicotine/de/results/<analysis>/<counts>_<method>.tsv.gz and de/results/de_summary.tsv
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(limma); library(BiocParallel); library(parallel)})
args <- commandArgs(FALSE); me <- sub("--file=", "", args[grep("--file=", args)])
DE <- normalizePath(dirname(me)); NIC <- dirname(DE)
A <- read.delim(file.path(DE, "de_analyses.tsv"), colClasses = "character")
S <- read.delim(file.path(DE, "de_samples.tsv"), colClasses = "character")
G <- read.delim(gzfile(file.path(NIC, "results", "genes.tsv.gz")), colClasses = "character")
gname <- setNames(G$gene_name, G$gene_id)
dir.create(file.path(DE, "results"), showWarnings = FALSE)
cores <- 4

one <- function(i, src) {
  a <- A[i, ]
  cnt <- read.delim(gzfile(file.path(NIC, "results", "counts", paste0(a$Comparison, "_", src, ".tsv.gz"))), row.names = 1, check.names = FALSE)
  s <- S[S$Comparison == a$Comparison, ]
  out <- if (nzchar(a$Leave_out)) strsplit(a$Leave_out, ",")[[1]] else character(0)
  s <- s[!s$Sample %in% out, ]; rownames(s) <- s$Run   # DESeq2 checks colData rows against the count columns
  cnt <- as.matrix(cnt[, s$Run])
  s$group <- factor(s$group, levels = c("control", "treated"))
  covs <- if (nzchar(a$Covariates)) strsplit(a$Covariates, "\\+")[[1]] else character(0)
  for (cv in covs) s[[cv]] <- factor(s[[cv]])
  used <- covs; dropped <- character(0)
  repeat {   # drop covariates (last first) until the design is of full rank with >= 2 residual df
    f <- as.formula(paste("~", paste(c(used, "group"), collapse = " + ")))
    X <- model.matrix(f, s)
    ok <- qr(X)$rank == ncol(X) && nrow(X) - ncol(X) >= 2 && all(vapply(used, function(cv) nlevels(droplevels(s[[cv]])) >= 2, logical(1)))
    if (ok || length(used) == 0) break
    dropped <- c(dropped, tail(used, 1)); used <- head(used, -1)
  }
  for (cv in used) s[[cv]] <- droplevels(s[[cv]])
  keep <- filterByExpr(DGEList(cnt), group = s$group)
  cnt <- cnt[keep, ]
  res <- list()
  # DESeq2
  dds <- DESeqDataSetFromMatrix(cnt, colData = s, design = f)
  dds <- DESeq(dds, quiet = TRUE, parallel = FALSE)
  r <- results(dds, name = "group_treated_vs_control", alpha = 0.05)
  d1 <- data.frame(gene_id = rownames(r), gene_name = unname(gname[rownames(r)]), baseMean = r$baseMean, log2FC = r$log2FoldChange,
                   lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
  # limma-voom
  y <- calcNormFactors(DGEList(cnt))
  v <- voom(y, X)
  fit <- eBayes(lmFit(v, X))
  t <- topTable(fit, coef = "grouptreated", number = Inf, sort.by = "none")
  d2 <- data.frame(gene_id = rownames(t), gene_name = unname(gname[rownames(t)]), AveExpr = t$AveExpr, log2FC = t$logFC,
                   SE = sqrt(fit$s2.post) * fit$stdev.unscaled[, "grouptreated"], stat = t$t, pvalue = t$P.Value, padj = t$adj.P.Val)
  od <- file.path(DE, "results", a$Analysis); dir.create(od, showWarnings = FALSE)
  for (m in list(list("DESeq2", d1), list("limma-voom", d2))) {
    d <- m[[2]][order(m[[2]]$pvalue), ]
    num <- sapply(d, is.numeric); d[num] <- lapply(d[num], signif, digits = 5)   # smaller files
    write.table(d, gzfile(file.path(od, paste0(src, "_", m[[1]], ".tsv.gz"))), sep = "\t", quote = FALSE, row.names = FALSE)
    sig <- !is.na(d$padj) & d$padj < 0.05
    res[[m[[1]]]] <- data.frame(Analysis = a$Analysis, Comparison = a$Comparison, Tissue = a$Tissue, Set = a$Set, Counts = src, Method = m[[1]],
      n_treated = sum(s$group == "treated"), n_control = sum(s$group == "control"), Covariates_used = paste(used, collapse = "+"),
      Covariates_dropped = paste(dropped, collapse = "+"), Genes_tested = nrow(d), DEG_FDR05 = sum(sig),
      Up = sum(sig & d$log2FC > 0), Down = sum(sig & d$log2FC < 0), DEG_FDR10 = sum(!is.na(d$padj) & d$padj < 0.10),
      Min_padj = signif(min(d$padj, na.rm = TRUE), 3), Top_genes = paste(head(d$gene_name[sig], 10), collapse = ", "))
  }
  message(sprintf("%-18s %-14s DESeq2 %5d DEG | limma-voom %5d DEG | ~ %s", a$Analysis, src, res$DESeq2$DEG_FDR05, res[["limma-voom"]]$DEG_FDR05,
                  paste(c(used, "group"), collapse = " + ")))
  do.call(rbind, res)
}

jobs <- expand.grid(i = seq_len(nrow(A)), src = c("featurecounts", "salmon"), stringsAsFactors = FALSE)
R <- mclapply(seq_len(nrow(jobs)), function(k) tryCatch(one(jobs$i[k], jobs$src[k]), error = function(e) {
  message("FAILED ", A$Analysis[jobs$i[k]], " ", jobs$src[k], ": ", conditionMessage(e)); NULL }), mc.cores = cores)
R <- do.call(rbind, R)
R <- R[order(match(R$Analysis, A$Analysis), R$Counts, R$Method), ]
write.table(R, file.path(DE, "results", "de_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(R[, c("Analysis", "Counts", "Method", "n_treated", "n_control", "Covariates_used", "Genes_tested", "DEG_FDR05", "Up", "Down")], row.names = FALSE)
