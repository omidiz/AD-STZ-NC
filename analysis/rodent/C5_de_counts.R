# C5 - differential expression per analysis cell, RNA-seq counts (protocol 9.1: limma-voom primary; DESeq2 sensitivity in C5b_deseq2.R).
# Input: the cells C4a / C4c / C4b / C4d / C4f / C4g marked 'ready' or 'ready-values' (~/ndad_data/cells/<cell>/counts.tsv.gz or values.tsv.gz + samples.tsv).
# Per cell: counts -> filterByExpr -> TMM -> voom -> lmFit -> eBayes; log-scale values (arrays, ppm tables; C4b/C4c) -> limma-trend.
# Contrast case v control.
# Stored per gene: logFC, SE, t, df, two-sided p, both one-sided p (up / down), BH FDR, mean log-CPM.
#
# Covariates (fixed here, before any result is seen; protocol 8: confounding reasoning and estimability, no stepwise choice):
#   candidates  = sex and pregnancy (when the sample sheet gives them) + the covariates named in the cell's C3 note (age/time, batch/cohort/experiment/prep, strain)
#   a candidate is used only if it has >= 2 levels, is not identical to the group, keeps the design full rank
#   and leaves >= 2 residual degrees of freedom; otherwise it is dropped and the reason is written to the summary.
# Sex (added 2026-11-11, after the audit of the first full run; a change made after results were seen):
#   when GEO gives no sex for the samples, sex is read from the data (Xist v Y-linked genes) and used as the sex covariate under the
#   same rules. A cell whose sex (GEO or data) is identical to the group cannot be adjusted: it is flagged SEXCONF in the summary
#   (e.g. GSE211983: all nicotine animals female, all water animals male). By the researcher's decision of 2026-11-11 such cells
#   stay in the signatures; the flag is shown in C6_audit.tsv.
#   The covariates actually used are written to <cell>/covariates.tsv, so that C5b (DESeq2) uses the same ones.
# Outlier flags from C4a are not used to drop samples here (sensitivity analysis later).
# Gene sets (protocol 9.4; added 2026-11-11): in the same model, a competitive camera test with the inter-gene correlation estimated
#   per set (inter.gene.cor = NA) for every set of genesets/sets_<species>.tsv.gz (five axes, axis-specific members, all KEGG pathways,
#   hallmark sets). Rows are taken per gene symbol (symbols.tsv from C4e; several rows of one gene -> the highest mean expression,
#   as in C7); sets with fewer than 5 genes in the table are skipped. Stored per set: genes, correlation, direction, two-sided p.
#
# Run (Kaggle / server), from the repository root, with R + limma + edgeR available:
#   Rscript analysis/rodent/C5_de_counts.R              # all ready cells, all CPU cores
#   Rscript analysis/rodent/C5_de_counts.R --resume     # skip cells that already have de.tsv.gz
#   Rscript analysis/rodent/C5_de_counts.R --cell GSE107183__c1
# Outputs: ~/ndad_data/cells/<cell>/de.tsv.gz and camera.tsv.gz ; analysis/rodent/C5_summary.tsv (commit this one).

suppressPackageStartupMessages({ library(limma); library(edgeR); library(parallel) })

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
targs <- commandArgs(trailingOnly = TRUE)
resume <- "--resume" %in% targs
one <- if ("--cell" %in% targs) targs[which(targs == "--cell") + 1] else ""
cells_dir <- path.expand("~/ndad_data/cells")

C4 <- read.delim(file.path(here, "C4a_cells.tsv"), colClasses = "character")
C3 <- read.delim(file.path(here, "C3_check.tsv"), colClasses = "character")
C4 <- C4[C4$Status == "ready", "Cell_id", drop = FALSE]
extra_note <- c()  # covariate notes of cells that have no row in C3_check.tsv (miRNA tables of C4f)
for (f in c("C4c_cells.tsv", "C4b_cells.tsv", "C4d_fastq_cells.tsv", "C4f_mirna_cells.tsv", "C4g_cells.tsv")) if (file.exists(file.path(here, f))) {  # outside GEO (C4c), arrays (C4b), FASTQ (C4d), miRNA tables (C4f), ArrayExpress arrays (C4g)
  C4x <- read.delim(file.path(here, f), colClasses = "character")
  C4x <- C4x[C4x$Status %in% c("ready", "ready-values"), , drop = FALSE]
  if ("Note" %in% names(C4x)) extra_note <- c(extra_note, setNames(C4x$Note, C4x$Cell_id))
  C4 <- rbind(C4, C4x[, "Cell_id", drop = FALSE])
}
C4 <- C4[!duplicated(C4$Cell_id), , drop = FALSE]
if (one != "") C4 <- C4[C4$Cell_id == one, , drop = FALSE]
C3$Cell_id <- paste0(gsub(":", "_", C3$Record), "__c", C3$Cell)
read_sets <- function(sp) {  # set_id -> gene symbols
  f <- file.path(here, "genesets", paste0("sets_", sp, ".tsv.gz"))
  if (!file.exists(f)) return(NULL)
  T <- read.delim(gzfile(f), colClasses = "character", quote = "")
  split(T$symbol, T$set_id)
}
SETS <- list(mouse = read_sets("mouse"), rat = read_sets("rat"))
note_of <- setNames(C3$Note, C3$Cell_id)
note_of <- c(note_of, extra_note[!names(extra_note) %in% names(note_of)])

parse_char <- function(x) {  # "key: value || key: value" -> named character vector
  parts <- strsplit(x, " \\|\\| ")[[1]]
  parts <- parts[grepl(":", parts)]
  setNames(trimws(sub("^[^:]*:", "", parts)), tolower(trimws(sub(":.*$", "", parts))))
}

covariate <- function(chars, keypat) {  # first characteristic whose key matches keypat, as a factor (NULL if absent)
  kv <- lapply(chars, parse_char)
  keys <- unique(unlist(lapply(kv, names)))
  k <- keys[grepl(keypat, keys)]
  if (!length(k)) return(NULL)
  v <- sapply(kv, function(z) if (k[1] %in% names(z)) z[[k[1]]] else NA)
  if (any(is.na(v) | v == "")) return(NULL)
  if (grepl("sex|gender", keypat)) v <- toupper(substr(v, 1, 1))
  factor(v)
}

# Sex-linked genes as symbols, Ensembl IDs (mouse, rat) and Entrez IDs (mouse, rat); composite IDs (ENSMUSG.._Xist_213742) match too.
XKEY <- c("XIST", "ENSMUSG00000086503", "213742", "100911498")
YKEY <- c("DDX3Y", "KDM5D", "UTY", "EIF2S3Y", "ENSMUSG00000069045", "ENSMUSG00000056673", "ENSMUSG00000068457", "ENSMUSG00000069049",
          "26900", "20592", "22290", "26908", "ENSRNOG00000057231", "ENSRNOG00000060496", "ENSRNOG00000060617", "ENSRNOG00000060048",
          "100312982", "100312983", "100310845", "100312984")
sex_rows <- function(ids, keys) grepl(paste0("(^|[_|;])(", paste(keys, collapse = "|"), ")($|[_|;])"), toupper(sub("\\.\\d+$", "", ids)))

sex_from_data <- function(X, counts) {  # "M" / "F" / "?" per sample; NULL when the table holds no sex-linked genes
  xi <- sex_rows(rownames(X), XKEY); yi <- sex_rows(rownames(X), YKEY)
  if (counts) {  # counts per million of Xist and of the Y-linked genes
    if (!any(yi) && !any(xi)) return(NULL)
    lib <- colSums(X); y <- colSums(X[yi, , drop = FALSE]) / lib * 1e6
    x <- if (any(xi)) colSums(X[xi, , drop = FALSE]) / lib * 1e6 else rep(NA_real_, ncol(X))
    if (all(is.na(x))) return(ifelse(y > 5, "M", ifelse(y < 1 & any(y > 5), "F", "?")))  # no Xist row (rat Ensembl): Y genes only
    # ratio rules: total-RNA libraries give females a Y-gene background of up to ~40 CPM (reads of the X homologues), next to
    # Xist > 600 CPM; males have Xist near 0 and Y genes > 100 CPM. Mixed pools and weak samples stay "?"
    return(ifelse(y > 5 & y > 4 * x, "M", ifelse(x > 10 & x > 10 * y, "F", "?")))
  }
  if (!any(xi) || !any(yi)) return(NULL)  # log-scale values: Xist minus Y genes, two sexes when the samples split by a clear gap
  if (max(X, na.rm = TRUE) > 50) X <- log2(pmax(as.matrix(X), 0) + 1)  # ppm / FPKM tables are put on log2 first (as below)
  d <- colMeans(X[xi, , drop = FALSE]) - colMeans(X[yi, , drop = FALSE]); o <- sort(d); gaps <- diff(o)
  if (!length(gaps) || max(gaps) < 2) return(rep("one", ncol(X)))
  ifelse(d > mean(o[which.max(gaps) + 0:1]), "F", "M")
}

one_cell <- function(cid) {
  d <- file.path(cells_dir, cid)
  out <- file.path(d, "de.tsv.gz")
  if (resume && file.exists(out) && file.exists(file.path(d, "de_summary.rds"))) return(readRDS(file.path(d, "de_summary.rds")))
  res <- tryCatch({
    counts <- file.exists(file.path(d, "counts.tsv.gz"))  # raw counts -> voom; processed log values -> limma-trend
    X <- read.delim(gzfile(file.path(d, if (counts) "counts.tsv.gz" else "values.tsv.gz")), row.names = 1, check.names = FALSE)
    X <- X[rowSums(is.na(X)) == 0, , drop = FALSE]
    S <- read.delim(file.path(d, "samples.tsv"), colClasses = "character")
    S <- S[match(colnames(X), S$Sample), ]
    empty <- if (counts) colSums(X) == 0 else rep(FALSE, ncol(X))  # an empty column in the author file cannot be analysed
    X <- X[, !empty, drop = FALSE]; S <- S[!empty, ]
    group <- factor(S$Group, levels = c("control", "case"))
    note <- tolower(if (is.na(note_of[cid])) "" else note_of[cid])
    cand <- c(sex = "^(sex|gender)$", pregnancy = "^pregnan")  # pregnancy: smokingMouse dams (Screen 3 note)
    if (grepl("\\bage\\b|time|month|mo\\b|wk\\b|mpi", note)) cand <- c(cand, age = "^(age|time)")
    if (grepl("batch|cohort|experiment|prep", note)) cand <- c(cand, batch = "batch|cohort|experiment|prep")
    if (grepl("strain|background|f1|cross", note)) cand <- c(cand, strain = "strain|background")
    design <- model.matrix(~ group); used <- c(); dropped <- c(); sex_src <- ""; flag <- c(); covs <- data.frame(Sample = colnames(X))
    for (nm in names(cand)) {
      f <- if (all(S$GEO_char == "")) NULL else covariate(S$GEO_char, cand[[nm]])
      if (nm == "sex") {
        if (!is.null(f)) sex_src <- "GEO" else {  # no sex in GEO: read it from the data
          sx <- sex_from_data(X, counts)
          if (!is.null(sx) && any(sx == "?")) dropped <- c(dropped, paste0("sex(data):unclear in ", sum(sx == "?"), " samples"))
          else if (!is.null(sx) && all(c("M", "F") %in% sx)) { f <- factor(sx); sex_src <- "data" }
        }
      }
      if (is.null(f)) { if (!nm %in% c("sex", "pregnancy")) dropped <- c(dropped, paste0(nm, ":not in GEO")); next }
      if (nlevels(f) < 2) next
      if (all(table(f, group) %in% c(0, as.vector(table(group))))) {
        dropped <- c(dropped, paste0(nm, ":same as group")); if (nm == "sex") flag <- c(flag, "SEXCONF"); next
      }
      d2 <- cbind(design, model.matrix(~ f)[, -1, drop = FALSE])
      if (qr(d2)$rank < ncol(d2) || nrow(d2) - ncol(d2) < 2) { dropped <- c(dropped, paste0(nm, ":not estimable")); next }
      colnames(d2)[(ncol(design) + 1):ncol(d2)] <- paste0(nm, "_", seq_len(ncol(d2) - ncol(design)))
      design <- d2; used <- c(used, nm); covs[[nm]] <- as.character(f)
    }
    write.table(covs, file.path(d, "covariates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)  # read by C5b
    if (counts) {
      y <- DGEList(as.matrix(X), group = group)
      keep <- filterByExpr(y, group = group)
      y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
      v <- voom(y, design)
      fit <- eBayes(lmFit(v, design)); method <- "voom"
    } else {
      E <- as.matrix(X); method <- "limma-trend"
      if (max(E) > 50) {  # RNA-seq ppm/FPKM tables: log2(x + 1) and quantile normalisation between samples (no TMM for non-counts;
        # without it the 2026-11-08 run showed a global shift of the eLife HIP statistics)
        E <- normalizeBetweenArrays(log2(pmax(E, 0) + 1), method = "quantile"); method <- "limma-trend (quantile)"
      }
      lowest <- min(table(group))
      E <- E[rowSums(E > quantile(E, 0.25)) >= lowest, , drop = FALSE]  # expressed above the lowest quartile in >= one group size
      fit <- eBayes(lmFit(E, design), trend = TRUE); v <- E
    }
    nsets <- ""
    if (file.exists(file.path(d, "symbols.tsv")) && file.exists(file.path(d, "species.txt"))) nsets <- tryCatch({
      sets <- SETS[[readLines(file.path(d, "species.txt"), 1)]]
      sm <- read.delim(file.path(d, "symbols.tsv"), colClasses = "character", quote = "")
      sym <- sm$symbol[match(rownames(fit), sm$gene)]
      o <- order(-fit$Amean); keepg <- o[!is.na(sym[o]) & !duplicated(sym[o])]  # one row per gene
      gs <- sym[keepg]
      idx <- lapply(sets, function(z) which(gs %in% z)); idx <- idx[lengths(idx) >= 5]
      cam <- if (counts) camera(v[keepg, ], idx, design, contrast = 2, inter.gene.cor = NA, sort = FALSE)
             else camera(v[keepg, , drop = FALSE], idx, design, contrast = 2, inter.gene.cor = NA, trend.var = TRUE, sort = FALSE)
      write.table(data.frame(set_id = rownames(cam), NGenes = cam$NGenes, Correlation = signif(cam$Correlation, 4), Direction = cam$Direction,
                             P = cam$PValue), gzfile(file.path(d, "camera.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
      as.character(nrow(cam))
    }, error = function(e) paste("ERROR", conditionMessage(e)))
    j <- "groupcase"
    t <- fit$t[, j]; df <- fit$df.total
    tab <- data.frame(gene = rownames(fit), logFC = fit$coefficients[, j],
                      SE = sqrt(fit$s2.post) * fit$stdev.unscaled[, j], t = t, df = df,
                      P = fit$p.value[, j], P_up = pt(t, df, lower.tail = FALSE), P_down = pt(t, df),
                      FDR = p.adjust(fit$p.value[, j], "BH"), AveExpr = fit$Amean, check.names = FALSE)
    write.table(tab, gzfile(out), sep = "\t", quote = FALSE, row.names = FALSE)
    n0 <- sum(group == "control"); n1 <- sum(group == "case")
    data.frame(Cell_id = cid, Method = method, n_control = n0, n_case = n1, N_eff = round(4 / (1 / n0 + 1 / n1), 2),
               Genes_tested = nrow(tab), Covariates = paste(used, collapse = ";"),
               Dropped = paste(c(dropped, if (any(empty)) paste0("samples with empty column:", sum(empty))), collapse = ";"),
               FDR05 = sum(tab$FDR < 0.05), pi0 = round(propTrueNull(tab$P), 3), Sex_source = sex_src,
               Flag = paste(flag, collapse = ";"), Sets = nsets, Status = "done")
  }, error = function(e) data.frame(Cell_id = cid, Method = "", n_control = NA, n_case = NA, N_eff = NA, Genes_tested = NA,
                                    Covariates = "", Dropped = "", FDR05 = NA, pi0 = NA, Sex_source = "", Flag = "", Sets = "",
                                    Status = paste("ERROR", conditionMessage(e))))
  if (res$Status == "done") saveRDS(res, file.path(d, "de_summary.rds"))
  res
}

cores <- max(1, detectCores())
cat(nrow(C4), "cells;", cores, "cores\n")
R <- do.call(rbind, mclapply(C4$Cell_id, function(cid) { r <- one_cell(cid); message(cid, "  ", r$Status); r }, mc.cores = cores))
write.table(R, file.path(here, "C5_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", file.path(here, "C5_summary.tsv"), "\n")
print(table(sub(" .*", "", R$Status)))
cat("Covariates used:\n"); print(table(R$Covariates[R$Status == "done"]))
