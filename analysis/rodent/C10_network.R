# C10 - co-expression modules and hub genes in the large AD-model cohorts (protocol 9.6), and the base of the module-level route
# that protocol 9.3 gives for the case that F1 finds fewer than about 10 shared genes (the case of every pair here).
# Nicotine cohorts are too small for a network (about 10 animals); the network is built where the data allow it and the nicotine
# signatures are tested in its modules afterwards (C10b_module_overlap.py).
#
# Per tissue family of the mouse (HIPPOCAMPUS: HIP, CA1, CA2, DG; CORTEX: CTX, FCX, PFC, mPFC; the families of C7 level 2):
#   Cohorts    AD-model cells used in a level-1 signature with >= 20 animals (protocol guidance for rodents), one cell per study
#              (the largest). Reference = the largest cohort; test cohorts = the next largest of other studies (up to MAXTEST).
#   Values     log2 CPM after TMM (count cells) or the log values of C5 (value cells); one row per gene symbol (C4e; highest mean);
#              sex, age, strain and batch (the covariates C5 used) are removed with the group effect kept (limma removeBatchEffect).
#   Network    WGCNA on all expressed genes of the reference (not only changed genes): signed network, biweight midcorrelation,
#              soft power = the smallest with scale-free fit R2 >= 0.8 (else 12), minimum module size 30, merge height 0.25.
#   AD link    module eigengene ~ group (limma), in the reference and in every test cohort (eigengene of the same genes);
#              BH over the modules of the reference.
#   Preserved  in every test cohort: (a) density Z = mean pairwise correlation of the module genes against 200 random gene sets of
#              the same size (at most 300 genes of a module are drawn for this); (b) Spearman correlation of the genes' module membership (kME) with the reference. A module is
#              called preserved when density Z > 5 and the kME correlation > 0.3 in at least half of the test cohorts.
#              (The full Zsummary of modulePreservation needs hours of permutations here; these are its density and
#              connectivity parts, computed directly. Recorded as a change from the protocol text, 2026-11-13.)
#   Hubs       per module, the 30 genes with the highest module membership among those with kME >= 0.8 in the reference;
#              'stable' when their mean kME in the test cohorts is >= 0.6.
# The rat has no AD-model cohort with 20 animals: no network there.
#
# Run (Kaggle / server), from the repository root, after C7:   Rscript analysis/rodent/C10_network.R
# Outputs: ~/ndad_data/network/<family>_genes.tsv.gz (gene, module, kME per cohort) ; analysis/rodent/C10_modules.tsv,
#          C10_hubs.tsv and C10_cohorts.tsv (commit these three).
suppressPackageStartupMessages({ library(limma); library(edgeR); library(WGCNA) })
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
cells_dir <- path.expand("~/ndad_data/cells"); out_dir <- path.expand("~/ndad_data/network"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
MINN <- 20; MAXTEST <- 3; NRAND <- 200; NDENS <- 300; NHUB <- 30
enableWGCNAThreads(nThreads = max(1, parallel::detectCores()))
FAMILY <- list(HIPPOCAMPUS = c("HIP", "CA1", "CA2", "DG"), CORTEX = c("CTX", "FCX", "PFC", "mPFC"))

K <- read.delim(file.path(here, "C7_cells.tsv"), colClasses = "character")
R5 <- read.delim(file.path(here, "C5_summary.tsv"), colClasses = "character")
K <- K[K$Used == "yes" & grepl("^mouse__.*__AD__", K$Signature), ]
K$n <- as.integer(R5$n_control[match(K$Cell_id, R5$Cell_id)]) + as.integer(R5$n_case[match(K$Cell_id, R5$Cell_id)])

load_cell <- function(cid) {  # genes (symbols) x samples, log scale, covariates removed with the group kept; and the group
  d <- file.path(cells_dir, cid)
  counts <- file.exists(file.path(d, "counts.tsv.gz"))
  X <- read.delim(gzfile(file.path(d, if (counts) "counts.tsv.gz" else "values.tsv.gz")), row.names = 1, check.names = FALSE)
  X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
  S <- read.delim(file.path(d, "samples.tsv"), colClasses = "character"); S <- S[match(colnames(X), S$Sample), ]
  keepc <- if (counts) colSums(X) > 0 else rep(TRUE, ncol(X)); X <- X[, keepc, drop = FALSE]; S <- S[keepc, ]
  group <- factor(S$Group, levels = c("control", "case"))
  if (counts) {
    y <- DGEList(as.matrix(X), group = group); y <- calcNormFactors(y[filterByExpr(y, group = group), , keep.lib.sizes = FALSE])
    E <- cpm(y, log = TRUE, prior.count = 1)
  } else {
    E <- as.matrix(X)
    if (max(E) > 50) E <- normalizeBetweenArrays(log2(pmax(E, 0) + 1), method = "quantile")
    E <- E[rowSums(E > quantile(E, 0.25)) >= min(table(group)), , drop = FALSE]
  }
  sm <- read.delim(file.path(d, "symbols.tsv"), colClasses = "character", quote = "")
  sym <- sm$symbol[match(rownames(E), sm$gene)]
  o <- order(-rowMeans(E)); o <- o[!is.na(sym[o]) & !duplicated(sym[o])]
  E <- E[o, , drop = FALSE]; rownames(E) <- sym[o]
  cf <- file.path(d, "covariates.tsv")
  if (file.exists(cf)) {
    cv <- read.delim(cf, colClasses = "character"); cv <- cv[match(colnames(E), cv$Sample), setdiff(names(cv), "Sample"), drop = FALSE]
    if (ncol(cv)) {
      Z <- do.call(cbind, lapply(cv, function(v) model.matrix(~ factor(v))[, -1, drop = FALSE]))
      E <- removeBatchEffect(E, covariates = Z, design = model.matrix(~ group))
    }
  }
  list(E = E, group = group)
}

eig_t <- function(E, genes, group) {  # eigengene of a gene set and its group difference (moderate n: ordinary t)
  g <- intersect(genes, rownames(E)); if (length(g) < 10) return(c(t = NA, p = NA, n = length(g)))
  me <- moduleEigengenes(t(E[g, , drop = FALSE]), rep(1, length(g)))$eigengenes[, 1]
  me <- me * sign(cor(me, colMeans(E[g, , drop = FALSE])))  # sign: higher eigengene = higher expression of the module
  tt <- summary(lm(me ~ group))$coefficients[2, ]
  c(t = unname(tt[3]), p = unname(tt[4]), n = length(g))
}

mods <- list(); hubs <- list(); cohorts <- list()
for (fam in names(FAMILY)) {
  k <- K[K$Tissue_code %in% FAMILY[[fam]] & K$n >= MINN, ]
  k <- k[order(-k$n), ]; k <- k[!duplicated(k$Study), ]
  if (nrow(k) < 1) next
  k <- head(k, 1 + MAXTEST)
  cat("\n==", fam, ": reference", k$Cell_id[1], "(n =", k$n[1], "); tests", paste0(k$Cell_id[-1], " (", k$n[-1], ")", collapse = ", "), "\n")
  D <- lapply(k$Cell_id, function(cid) tryCatch(load_cell(cid), error = function(e) { message(cid, " not loaded: ", conditionMessage(e)); NULL }))
  ok <- !sapply(D, is.null); D <- D[ok]; k <- k[ok, ]
  ref <- D[[1]]; dat <- t(ref$E)
  gsg <- goodSamplesGenes(dat, verbose = 0); dat <- dat[gsg$goodSamples, gsg$goodGenes]; refgroup <- ref$group[gsg$goodSamples]
  sft <- pickSoftThreshold(dat, powerVector = c(4:10, seq(12, 20, 2)), networkType = "signed", corFnc = "bicor",
                           corOptions = list(maxPOutliers = 0.1), verbose = 0)$fitIndices
  fitR2 <- -sign(sft$slope) * sft$SFT.R.sq; power <- if (any(fitR2 >= 0.8)) min(sft$Power[fitR2 >= 0.8]) else 12
  cat("   genes", ncol(dat), "samples", nrow(dat), "soft power", power, "\n")
  net <- blockwiseModules(dat, power = power, networkType = "signed", TOMType = "signed", corType = "bicor", maxPOutliers = 0.1,
                          minModuleSize = 30, mergeCutHeight = 0.25, deepSplit = 2, maxBlockSize = 25000, numericLabels = TRUE,
                          pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 0)
  lab <- net$colors; genes <- colnames(dat)
  kme <- function(E, glist) {  # module membership of every gene with its own module's eigengene, in one cohort
    out <- rep(NA_real_, length(genes)); names(out) <- genes
    for (m in setdiff(unique(lab), 0)) {
      g <- intersect(genes[lab == m], rownames(E)); if (length(g) < 10) next
      me <- moduleEigengenes(t(E[g, , drop = FALSE]), rep(1, length(g)))$eigengenes[, 1]
      me <- me * sign(cor(me, colMeans(E[g, , drop = FALSE])))
      out[g] <- as.numeric(bicor(t(E[g, , drop = FALSE]), me, maxPOutliers = 0.1, use = "p"))
    }
    out
  }
  KME <- sapply(D, function(d) kme(d$E, genes)); colnames(KME) <- k$Cell_id
  G <- data.frame(gene = genes, module = lab, KME, check.names = FALSE)
  write.table(G, gzfile(file.path(out_dir, paste0(fam, "_genes.tsv.gz"))), sep = "\t", quote = FALSE, row.names = FALSE)
  set.seed(1)
  for (m in sort(setdiff(unique(lab), 0))) {
    g <- genes[lab == m]
    a <- eig_t(D[[1]]$E, g, D[[1]]$group)
    row <- data.frame(Family = fam, Module = paste0(fam, "_M", m), Genes = length(g), Reference = k$Cell_id[1], Power = power,
                      t_ref = round(a[["t"]], 3), P_ref = a[["p"]])
    dens <- c(); kc <- c(); tt <- c()
    for (j in seq_along(D)[-1]) {
      E <- D[[j]]$E; gj <- intersect(g, rownames(E))
      if (length(gj) >= 20) {
        gd <- if (length(gj) > NDENS) sample(gj, NDENS) else gj  # large modules: a random part of the genes is enough for the density
        C <- cor(t(E[gd, , drop = FALSE])); obs <- mean(C[upper.tri(C)])
        rnd <- replicate(NRAND, { r <- sample(rownames(E), length(gd)); Cr <- cor(t(E[r, , drop = FALSE])); mean(Cr[upper.tri(Cr)]) })
        dens <- c(dens, (obs - mean(rnd)) / sd(rnd))
        kc <- c(kc, suppressWarnings(cor(KME[gj, 1], KME[gj, j], method = "spearman", use = "complete.obs")))
      } else { dens <- c(dens, NA); kc <- c(kc, NA) }
      tt <- c(tt, eig_t(E, g, D[[j]]$group)[["t"]])
    }
    nt <- length(D) - 1
    row$Tests <- nt
    row$Density_Z <- paste(round(dens, 1), collapse = ";"); row$kME_cor <- paste(round(kc, 2), collapse = ";"); row$t_tests <- paste(round(tt, 2), collapse = ";")
    row$Preserved_in <- sum(dens > 5 & kc > 0.3, na.rm = TRUE)
    row$Preserved <- nt > 0 && row$Preserved_in >= ceiling(nt / 2)
    row$Same_direction_tests <- sum(sign(tt) == sign(a[["t"]]), na.rm = TRUE)
    mods[[length(mods) + 1]] <- row
    h <- which(lab == m & !is.na(KME[, 1]) & KME[, 1] >= 0.8)
    h <- head(h[order(-KME[h, 1])], NHUB)  # the genes closest to the module's eigengene
    if (length(h)) {
      mt <- if (nt > 0) rowMeans(KME[h, -1, drop = FALSE], na.rm = TRUE) else rep(NA_real_, length(h))
      hubs[[length(hubs) + 1]] <- data.frame(Family = fam, Module = paste0(fam, "_M", m), gene = genes[h], kME_ref = round(KME[h, 1], 3),
                                             kME_tests_mean = round(mt, 3), Stable = !is.na(mt) & mt >= 0.6)
    }
  }
  cohorts[[length(cohorts) + 1]] <- data.frame(Family = fam, Cell_id = k$Cell_id, Role = c("reference", rep("test", nrow(k) - 1)), n = k$n,
                                               Signature = k$Signature, Genes = sapply(D, function(d) nrow(d$E)))
  cat("   modules", length(setdiff(unique(lab), 0)), "; genes outside modules", sum(lab == 0), "\n")
}
M <- do.call(rbind, mods)
if (!is.null(M)) {
  M$FDR_ref <- ave(M$P_ref, M$Family, FUN = function(p) p.adjust(p, "BH"))
  M$AD_associated <- M$FDR_ref < 0.05
  write.table(M, file.path(here, "C10_modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  H <- do.call(rbind, hubs); H <- H[order(H$Module, -H$kME_ref), ]
  write.table(H, file.path(here, "C10_hubs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(do.call(rbind, cohorts), file.path(here, "C10_cohorts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\nmodules:", nrow(M), "; AD-associated (BH < 0.05 in the reference):", sum(M$AD_associated), "; of these preserved:", sum(M$AD_associated & M$Preserved),
      "; hub genes:", nrow(H), "(stable:", sum(H$Stable), ")\nWritten:", file.path(here, "C10_modules.tsv"), "\n")
}
