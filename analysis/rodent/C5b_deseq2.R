# C5b - DESeq2 sensitivity analysis (protocol 9.1: limma-voom primary, DESeq2 as sensitivity) for every RNA-seq count cell that C5 analysed
# with voom. Same samples, same gene filter (filterByExpr) and the same covariates that C5 used for the cell, so only the method differs.
# Per cell: DESeqDataSetFromMatrix(design = ~ covariates + group) -> DESeq (Wald test, case v control) -> unshrunken log2FC.
# Stored per gene, in the column layout of de.tsv.gz (so C7 can read either file):
#   gene, logFC, SE, t (= Wald statistic), df (Inf), P, P_up, P_down (one-sided from the Wald statistic), FDR (BH over all tested genes),
#   AveExpr (log2 of the DESeq2 baseMean + 1), padj_DESeq2 (DESeq2's own independent-filtering FDR).
# Per cell, the agreement with voom: Spearman correlation of the two statistics, genes at FDR < 0.05 by each method and in both,
# and the share of the voom top-500 genes with the same sign in DESeq2.
#
# Run (Kaggle / server), from the repository root, with R + DESeq2 + edgeR available (after C5):
#   Rscript analysis/rodent/C5b_deseq2.R              # all voom cells, all CPU cores
#   Rscript analysis/rodent/C5b_deseq2.R --resume     # skip cells that already have de_deseq2.tsv.gz
#   Rscript analysis/rodent/C5b_deseq2.R --cell GSE107183__c1
# Outputs: ~/ndad_data/cells/<cell>/de_deseq2.tsv.gz ; analysis/rodent/C5b_deseq2_summary.tsv (commit this one).

suppressPackageStartupMessages({ library(DESeq2); library(edgeR); library(parallel) })

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
targs <- commandArgs(trailingOnly = TRUE)
resume <- "--resume" %in% targs
one <- if ("--cell" %in% targs) targs[which(targs == "--cell") + 1] else ""
cells_dir <- path.expand("~/ndad_data/cells")

C5 <- read.delim(file.path(here, "C5_summary.tsv"), colClasses = "character")
if (!"Method" %in% names(C5)) C5$Method <- "voom"
C5 <- C5[C5$Status == "done" & C5$Method == "voom", ]
if (one != "") C5 <- C5[C5$Cell_id == one, ]
PAT <- c(sex = "^(sex|gender)$", pregnancy = "^pregnan", age = "^(age|time)", batch = "batch|cohort|experiment|prep",
         strain = "strain|background")  # the covariate patterns of C5

parse_char <- function(x) {
  parts <- strsplit(x, " \\|\\| ")[[1]]
  parts <- parts[grepl(":", parts)]
  setNames(trimws(sub("^[^:]*:", "", parts)), tolower(trimws(sub(":.*$", "", parts))))
}
covariate <- function(chars, keypat) {  # as in C5
  kv <- lapply(chars, parse_char)
  keys <- unique(unlist(lapply(kv, names)))
  k <- keys[grepl(keypat, keys)]
  if (!length(k)) return(NULL)
  v <- sapply(kv, function(z) if (k[1] %in% names(z)) z[[k[1]]] else NA)
  if (any(is.na(v) | v == "")) return(NULL)
  if (grepl("sex|gender", keypat)) v <- toupper(substr(v, 1, 1))
  factor(v)
}

one_cell <- function(i) {
  cid <- C5$Cell_id[i]
  d <- file.path(cells_dir, cid)
  out <- file.path(d, "de_deseq2.tsv.gz")
  if (resume && file.exists(out) && file.exists(file.path(d, "deseq2_summary.rds"))) return(readRDS(file.path(d, "deseq2_summary.rds")))
  res <- tryCatch({
    X <- read.delim(gzfile(file.path(d, "counts.tsv.gz")), row.names = 1, check.names = FALSE)
    X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
    S <- read.delim(file.path(d, "samples.tsv"), colClasses = "character")
    S <- S[match(colnames(X), S$Sample), ]
    empty <- colSums(X) == 0
    X <- X[, !empty, drop = FALSE]; S <- S[!empty, ]
    group <- factor(S$Group, levels = c("control", "case"))
    cd <- data.frame(group = group, row.names = colnames(X))
    used <- strsplit(C5$Covariates[i], ";")[[1]]; used <- used[used != ""]
    cf <- file.path(d, "covariates.tsv")  # the covariates C5 used (sex may come from the data, not from GEO)
    cv <- if (file.exists(cf)) read.delim(cf, colClasses = "character") else NULL
    for (nm in used) cd[[nm]] <- if (!is.null(cv) && nm %in% names(cv)) factor(cv[[nm]][match(colnames(X), cv$Sample)]) else covariate(S$GEO_char, PAT[[nm]])
    y <- DGEList(as.matrix(X), group = group)
    keep <- filterByExpr(y, group = group)
    M <- round(as.matrix(X[keep, , drop = FALSE]))
    storage.mode(M) <- "integer"
    dds <- DESeqDataSetFromMatrix(M, cd, as.formula(paste("~", paste(c(used, "group"), collapse = " + "))))
    dds <- DESeq(dds, quiet = TRUE)
    r <- results(dds, contrast = c("group", "case", "control"))
    st <- r$stat
    tab <- data.frame(gene = rownames(r), logFC = r$log2FoldChange, SE = r$lfcSE, t = st, df = Inf, P = r$pvalue,
                      P_up = pnorm(st, lower.tail = FALSE), P_down = pnorm(st), FDR = p.adjust(r$pvalue, "BH"),
                      AveExpr = log2(r$baseMean + 1), padj_DESeq2 = r$padj, check.names = FALSE)
    tab <- tab[!is.na(tab$P), ]
    write.table(tab, gzfile(out), sep = "\t", quote = FALSE, row.names = FALSE)
    v <- read.delim(gzfile(file.path(d, "de.tsv.gz")))  # voom result of C5 for the same cell
    m <- merge(v[, c("gene", "t", "P", "FDR")], tab[, c("gene", "t", "FDR")], by = "gene", suffixes = c("_voom", "_deseq2"))
    top <- head(m[order(m$P), ], 500)
    data.frame(Cell_id = cid, n_control = sum(group == "control"), n_case = sum(group == "case"), Covariates = paste(used, collapse = ";"),
               Genes_tested = nrow(tab), FDR05_deseq2 = sum(tab$FDR < 0.05), FDR05_voom = sum(v$FDR < 0.05),
               FDR05_both = sum(m$FDR_voom < 0.05 & m$FDR_deseq2 < 0.05),
               rho_stat = round(cor(m$t_voom, m$t_deseq2, method = "spearman"), 3),
               top500_same_sign = round(mean(sign(top$t_voom) == sign(top$t_deseq2)), 3), Status = "done")
  }, error = function(e) data.frame(Cell_id = cid, n_control = NA, n_case = NA, Covariates = "", Genes_tested = NA, FDR05_deseq2 = NA,
                                    FDR05_voom = NA, FDR05_both = NA, rho_stat = NA, top500_same_sign = NA,
                                    Status = paste("ERROR", conditionMessage(e))))
  if (res$Status == "done") saveRDS(res, file.path(d, "deseq2_summary.rds"))
  res
}

cores <- max(1, detectCores())
cat(nrow(C5), "voom cells;", cores, "cores\n")
R <- do.call(rbind, mclapply(seq_len(nrow(C5)), function(i) { r <- one_cell(i); message(r$Cell_id, "  ", r$Status); r }, mc.cores = cores))
write.table(R, file.path(here, "C5b_deseq2_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", file.path(here, "C5b_deseq2_summary.tsv"), "\n")
print(table(sub(" .*", "", R$Status)))
ok <- R[R$Status == "done", ]
if (nrow(ok)) cat("Median Spearman rho (voom t v DESeq2 Wald):", median(ok$rho_stat), "| median top-500 same sign:", median(ok$top500_same_sign), "\n")
