# C5c - permutation null for the nicotine cells (protocol 9.5: a global test only with valid resampling).
# For every nicotine cell that is used in a signature (C7_cells*.tsv), the group labels are permuted B times inside the blocks of
# the covariates that C5 used (covariates.tsv: e.g. inside each sex, each strain), and the cell is analysed again exactly as in C5
# (same genes, same normalisation; voom weights are estimated again for every permutation). Stored per gene: the z value of the
# moderated t of every permutation. C8c combines them into permuted signatures.
#   Allocations are drawn at random from all allowed ones (with replacement), so the test is a Monte-Carlo permutation test:
#   p = (1 + number of permuted statistics at least as extreme as the observed one) / (B + 1). The number of distinct allowed
#   allocations of the cell is written to the summary (e.g. 4 v 4 without covariates: 70).
#   The observed labels are analysed with the same code, and the correlation of that z with the C5 result is written to the
#   summary as a check (it must be 1).
# Cells of replication_cells.tsv (C8d) are permuted too, with the number of permutations given there.
# Run (Kaggle / server), from the repository root, after C7 (all levels):   Rscript analysis/rodent/C5c_permute.R [--B 200] [--resume]
# Outputs: ~/ndad_data/cells/<cell>/perm_z.tsv.gz (genes x B) ; analysis/rodent/C5c_permute_summary.tsv (commit).
suppressPackageStartupMessages({ library(limma); library(edgeR); library(parallel) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
targs <- commandArgs(trailingOnly = TRUE)
B <- if ("--B" %in% targs) as.integer(targs[which(targs == "--B") + 1]) else 200L
resume <- "--resume" %in% targs
cells_dir <- path.expand("~/ndad_data/cells")

K <- do.call(rbind, lapply(list.files(here, pattern = "^C7_cells(_L[0-9])?\\.tsv$", full.names = TRUE), function(f)
  read.delim(f, colClasses = "character")[, c("Cell_id", "Signature", "Used")]))
cells <- sort(unique(K$Cell_id[K$Used == "yes" & grepl("__NIC__", K$Signature)]))
Bof <- setNames(rep(B, length(cells)), cells)
if (file.exists(file.path(here, "replication_cells.tsv"))) {  # replication cells (C8d): their own number of permutations
  RC <- read.delim(file.path(here, "replication_cells.tsv"), colClasses = "character")
  RC <- RC[file.exists(file.path(cells_dir, RC$Cell_id, "de.tsv.gz")), ]
  Bof[RC$Cell_id] <- as.integer(RC$B); cells <- sort(unique(c(cells, RC$Cell_id)))
}

fit_z <- function(X, counts, y, group, covs) {  # the C5 model for one labelling -> z of the moderated t per gene
  design <- model.matrix(~ group)
  for (nm in names(covs)) design <- cbind(design, model.matrix(~ factor(covs[[nm]]))[, -1, drop = FALSE])
  fit <- if (counts) eBayes(lmFit(voom(y, design), design)) else eBayes(lmFit(X, design), trend = TRUE)
  zscoreT(fit$t[, 2], fit$df.total, approx = TRUE)
}

one_cell <- function(cid) {
  B <- Bof[[cid]]
  d <- file.path(cells_dir, cid); out <- file.path(d, "perm_z.tsv.gz")
  if (resume && file.exists(out) && file.exists(file.path(d, "perm_summary.rds"))) return(readRDS(file.path(d, "perm_summary.rds")))
  res <- tryCatch({
    counts <- file.exists(file.path(d, "counts.tsv.gz"))
    X <- read.delim(gzfile(file.path(d, if (counts) "counts.tsv.gz" else "values.tsv.gz")), row.names = 1, check.names = FALSE)
    X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
    S <- read.delim(file.path(d, "samples.tsv"), colClasses = "character"); S <- S[match(colnames(X), S$Sample), ]
    empty <- if (counts) colSums(X) == 0 else rep(FALSE, ncol(X))
    X <- X[, !empty, drop = FALSE]; S <- S[!empty, ]
    group <- factor(S$Group, levels = c("control", "case"))
    cv <- read.delim(file.path(d, "covariates.tsv"), colClasses = "character"); cv <- cv[match(colnames(X), cv$Sample), , drop = FALSE]
    covs <- as.list(cv[, setdiff(names(cv), "Sample"), drop = FALSE])
    y <- NULL
    if (counts) {  # as in C5: genes and library normalisation are fixed by the observed data
      y <- DGEList(as.matrix(X), group = group); y <- calcNormFactors(y[filterByExpr(y, group = group), , keep.lib.sizes = FALSE])
    } else {
      X <- as.matrix(X)
      if (max(X) > 50) X <- normalizeBetweenArrays(log2(pmax(X, 0) + 1), method = "quantile")
      X <- X[rowSums(X > quantile(X, 0.25)) >= min(table(group)), , drop = FALSE]
    }
    block <- if (length(covs)) interaction(covs, drop = TRUE) else factor(rep("all", length(group)))
    nalloc <- prod(sapply(split(group, block), function(g) choose(length(g), sum(g == "case"))))
    z0 <- fit_z(X, counts, y, group, covs)
    de <- read.delim(gzfile(file.path(d, "de.tsv.gz")))
    chk <- cor(z0, de$t[match(names(z0), de$gene)], method = "spearman", use = "complete.obs")
    set.seed(sum(utf8ToInt(cid)))  # the same permutations in every run
    Z <- sapply(seq_len(B), function(b) {
      g <- group
      for (bl in levels(block)) { i <- which(block == bl); g[i] <- sample(group[i]) }
      tryCatch(fit_z(X, counts, y, g, covs), error = function(e) rep(NA_real_, length(z0)))
    })
    write.table(data.frame(gene = names(z0), round(Z, 3), check.names = FALSE), gzfile(out), sep = "\t", quote = FALSE, row.names = FALSE)
    data.frame(Cell_id = cid, n_control = sum(group == "control"), n_case = sum(group == "case"), Blocks = nlevels(block),
               Covariates = paste(names(covs), collapse = ";"), Allocations = signif(nalloc, 4), B = B, Failed = sum(colSums(is.na(Z)) > 0),
               Check_rho = round(chk, 4), Status = "done")
  }, error = function(e) data.frame(Cell_id = cid, n_control = NA, n_case = NA, Blocks = NA, Covariates = "", Allocations = NA, B = B,
                                    Failed = NA, Check_rho = NA, Status = paste("ERROR", conditionMessage(e))))
  if (res$Status == "done") saveRDS(res, file.path(d, "perm_summary.rds"))
  res
}

cores <- max(1, detectCores())
cat(length(cells), "nicotine cells; B =", B, ";", cores, "cores\n")
R <- do.call(rbind, mclapply(cells, function(cid) { r <- one_cell(cid); message(cid, "  ", r$Status, "  allocations ", r$Allocations); r }, mc.cores = cores))
write.table(R, file.path(here, "C5c_permute_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", file.path(here, "C5c_permute_summary.tsv"), "\n"); print(table(sub(" .*", "", R$Status)))
