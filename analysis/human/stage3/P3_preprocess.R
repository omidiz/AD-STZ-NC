# P3 pre-processing and sample checks of one study (protocol 8.1-8.3). No differential expression and no group comparison:
# group labels are not read here. Usage:
#   Rscript P3_preprocess.R <id> <method> <rawdir> <outdir> <S2b_samples.tsv.gz>
# Methods: affy_rma, agilent1, illumina_neqc, counts, abi_quantile, inspect.
# Outputs in <outdir>: <id>_expr.tsv.gz (log2 expression, or raw counts for "counts"; one column per GSM), <id>_features.tsv
# (feature id, symbol, source of the symbol), <id>_samples.tsv (GSM, title, file or column, stage-2 metadata), <id>_qc.tsv
# (per-sample checks), <id>_log.txt (format notes, choices and counts).
suppressPackageStartupMessages({ library(data.table); library(limma) })
a <- commandArgs(TRUE); id <- a[1]; method <- a[2]; raw <- a[3]; out <- a[4]; s2b <- a[5]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
logf <- file.path(out, paste0(id, "_log.txt")); cat("", file = logf)
say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
say(id, " method ", method, " (", format(Sys.time(), tz = "UTC"), " UTC)")
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# ---- sample table from the series matrix (no group labels are used) ----
mats <- list.files(raw, "_series_matrix\\.txt\\.gz$", full.names = TRUE)
read_pheno <- function(f) {
  l <- readLines(gzfile(f)); l <- l[startsWith(l, "!Sample_")]
  s <- strsplit(l, "\t", fixed = TRUE); k <- sub("^!Sample_", "", sapply(s, `[`, 1))
  v <- lapply(s, function(x) gsub('^"|"$', "", x[-1])); n <- max(lengths(v))
  d <- as.data.table(setNames(lapply(v, function(x) c(x, rep(NA, n - length(x)))), make.unique(k)))
  d[, matrix_file := basename(f)]; d
}
pheno <- rbindlist(lapply(mats, read_pheno), fill = TRUE)
say("series matrix: ", length(mats), " file(s), ", nrow(pheno), " samples; platforms ", paste(unique(pheno$platform_id), collapse = " "))
meta <- tryCatch(fread(s2b, sep = "\t", quote = "\"", select = c("gsm", "sex", "age", "rin", "ph", "pmi", "tissue", "compartment")),
                 error = function(e) NULL)
if (!is.null(meta)) meta <- unique(meta[sub(" .*", "", gsm) %in% pheno$geo_accession][, gsm := sub(" .*", "", gsm)], by = "gsm")

# ---- feature annotation (symbol) from the GEO platform table ----
gpl_symbols <- function(gpl) {
  f <- file.path(raw, paste0(gpl, ".annot.txt"))
  if (!file.exists(f)) {
    u <- sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=data", gpl)
    tryCatch(download.file(u, f, quiet = TRUE), error = function(e) say("platform table not read: ", gpl))
  }
  if (!file.exists(f)) return(NULL)
  l <- readLines(f); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l)
  if (!length(b)) return(NULL)
  t <- fread(text = l[(b + 1):(e - 1)], sep = "\t", quote = "", fill = TRUE)
  sc <- grep("^(gene[_ .]?symbol|symbol|ilmn_gene|gene_assignment|orf)$", names(t), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(sc)) { say(gpl, ": no symbol column (", paste(head(names(t), 12), collapse = ", "), ")"); return(NULL) }
  s <- as.character(t[[sc]])
  if (tolower(sc) == "gene_assignment") s <- trimws(sapply(strsplit(s, "//", fixed = TRUE), function(x) if (length(x) > 1) x[2] else NA))
  s <- trimws(sub(" ?///.*", "", s)); s[s %in% c("", "---", "NA")] <- NA
  say(gpl, ": symbols from column '", sc, "' (", sum(!is.na(s)), " of ", length(s), " rows)")
  data.table(feature = as.character(t[[1]]), symbol = s, symbol_source = paste(gpl, sc))
}

untar_raw <- function() {
  tars <- list.files(raw, "_RAW\\.tar$", full.names = TRUE); d <- file.path(raw, "untar"); dir.create(d, showWarnings = FALSE)
  for (t in tars) untar(t, exdir = d)
  f <- list.files(d, full.names = TRUE); say("RAW.tar: ", length(f), " files; types ", paste(names(table(sub(".*?\\.", "", basename(f)))), collapse = " "))
  f
}
gsm_of <- function(x) regmatches(x, regexpr("GSM[0-9]+", x))
match_cols <- function(cols) {  # map matrix columns (sample names in an author file) to GSM, using the series-matrix fields
  g <- rep(NA_character_, length(cols)); hit <- grepl("^GSM[0-9]+$", cols); g[hit] <- cols[hit]
  for (k in c("title", "description", "source_name_ch1", grep("^characteristics|^description", names(pheno), value = TRUE))) {
    if (!k %in% names(pheno)) next
    m <- match(norm(cols), norm(pheno[[k]])); g[is.na(g) & !is.na(m)] <- pheno$geo_accession[m[is.na(g) & !is.na(m)]]
  }
  say("columns matched to GSM: ", sum(!is.na(g)), " of ", length(cols), if (any(is.na(g))) paste0("; unmatched e.g. ", paste(head(cols[is.na(g)], 5), collapse = ", ")) else "")
  g
}
peek <- function(f, n = 4) {  # write the first lines of a file to the log (format notes for hand review)
  con <- if (grepl("\\.gz$", f)) gzfile(f) else file(f); l <- readLines(con, n = 40, warn = FALSE); close(con)
  l <- l[!grepl("^\\s*$", l)]; say("--- ", basename(f), " (", round(file.size(f) / 1e6, 1), " MB): first lines"); for (x in head(l, n)) say("  ", substr(x, 1, 400))
}

E <- NULL; feat <- NULL; counts <- FALSE
if (method == "inspect") {
  f <- c(setdiff(list.files(raw, full.names = TRUE), mats), if (length(list.files(raw, "_RAW\\.tar$"))) head(untar_raw(), 3))
  for (x in f[!dir.exists(f) & !grepl("\\.(tar|annot\\.txt|part)$", f)]) peek(x, 6)
} else if (method == "affy_rma") {
  suppressPackageStartupMessages(library(oligo))
  f <- untar_raw(); f <- f[grepl("\\.cel(\\.gz)?$", f, ignore.case = TRUE)]
  ty <- sapply(f, function(x) affyio::read.celfile.header(x)$cdfName); say("CEL array types: ", paste(names(table(ty)), table(ty), collapse = "; "))
  for (t in unique(ty)) {
    pd <- oligo:::cleanPlatformName(t)
    if (!requireNamespace(pd, quietly = TRUE)) BiocManager::install(pd, update = FALSE, ask = FALSE)
    r <- oligo::rma(oligo::read.celfiles(f[ty == t], pkgname = pd))
    e <- exprs(r); colnames(e) <- gsm_of(colnames(e)); say(t, ": RMA ", nrow(e), " probe sets x ", ncol(e), " arrays")
    E <- if (is.null(E)) e else { k <- intersect(rownames(E), rownames(e)); say("second array type: kept ", length(k), " shared probe sets"); cbind(E[k, ], e[k, ]) }
  }
} else if (method == "agilent1") {
  f <- untar_raw(); f <- f[grepl("\\.txt(\\.gz)?$", f)]; peek(f[1], 3)
  x <- read.maimages(f, source = "agilent", green.only = TRUE, other.columns = "gIsWellAboveBG")
  ctl <- if (!is.null(x$genes$ControlType)) x$genes$ControlType != 0 else rep(FALSE, nrow(x))
  y <- normalizeBetweenArrays(backgroundCorrect(x, method = "normexp", offset = 16), method = "quantile")
  y <- avereps(y[!ctl, ], ID = y$genes$ProbeName[!ctl])  # replicate spots of the same probe (not probes sharing a symbol)
  E <- y$E; colnames(E) <- gsm_of(colnames(E)); say("Agilent single colour: normexp + quantile; ", nrow(E), " probes x ", ncol(E), " arrays")
} else if (method %in% c("illumina_neqc", "abi_quantile", "counts")) {
  f <- file.path(raw, strsplit(a[6], ";", fixed = TRUE)[[1]][1]); peek(f, 3)
  d <- if (grepl("\\.xlsx?$", f)) as.data.table(readxl::read_excel(f)) else fread(f, sep = "auto", fill = TRUE)
  idc <- names(d)[1]; num <- names(d)[sapply(d, is.numeric)]; num <- setdiff(num, idc)
  det <- grep("detection|pval|p[._ ]?value", num, ignore.case = TRUE, value = TRUE); val <- setdiff(num, det)
  say("file columns: ", ncol(d), "; id column '", idc, "'; numeric ", length(num), " (detection ", length(det), ", values ", length(val), ")")
  M <- as.matrix(d[, ..val]); rownames(M) <- as.character(d[[idc]])
  if (method == "illumina_neqc") {
    if (length(det) != length(val)) stop("detection and value columns do not pair: read by hand")
    P <- as.matrix(d[, ..det]); if (median(P, na.rm = TRUE) > 0.5) { P <- 1 - P; say("detection given as 1 - p: converted") }
    x <- new("EListRaw", list(E = M, other = list(Detection = P), genes = data.frame(ID = rownames(M))))
    E <- neqc(x, detection.p = "Detection")$E; say("neqc (normexp with detection p-values, quantile, log2)")
  } else if (method == "abi_quantile") {
    E <- normalizeBetweenArrays(log2(pmax(M, 1)), method = "quantile"); say("log2 + quantile")
  } else {
    if (any(abs(M - round(M)) > 1e-6, na.rm = TRUE)) say("FLAG NOT-INTEGER: the count file holds non-integer values (normalised?)")
    E <- M; counts <- TRUE; say("author counts kept as counts")
  }
  colnames(E) <- match_cols(colnames(E))
}
if (is.null(E)) { say("no matrix (", method, ")"); quit(save = "no") }
E <- E[, !is.na(colnames(E)), drop = FALSE]

# ---- features and symbols ----
feat <- data.table(feature = rownames(E))
ann <- rbindlist(lapply(unique(pheno$platform_id), gpl_symbols), fill = TRUE)
if (nrow(ann)) feat <- merge(feat, unique(ann, by = "feature"), by = "feature", all.x = TRUE, sort = FALSE)
if (!"symbol" %in% names(feat) || mean(is.na(feat$symbol)) > 0.9) {  # Ensembl or Entrez ids in an author file
  suppressPackageStartupMessages(library(org.Hs.eg.db)); k <- sub("\\..*", "", feat$feature)
  kt <- if (mean(grepl("^ENSG", k)) > 0.5) "ENSEMBL" else if (mean(grepl("^[0-9]+$", k)) > 0.5) "ENTREZID" else "SYMBOL"
  feat[, symbol := suppressMessages(mapIds(org.Hs.eg.db, k, "SYMBOL", kt, multiVals = "first"))]; feat[, symbol_source := paste("org.Hs.eg.db from", kt)]
}
feat <- feat[match(rownames(E), feature)]; say("features with a symbol: ", sum(!is.na(feat$symbol)), " of ", nrow(feat))

# ---- sample checks (protocol 8.2, 8.3); no group labels ----
L <- if (counts) { suppressPackageStartupMessages(library(edgeR)); cpm(E, log = TRUE, prior.count = 2) } else E
keep <- rowSums(is.finite(L)) == ncol(L); L <- L[keep, ]; sym <- feat$symbol[keep]
z <- t(scale(t(L))); z[!is.finite(z)] <- NA
score <- function(g) { i <- which(sym %in% g); if (!length(i)) return(rep(NA, ncol(L))); colMeans(z[i, , drop = FALSE], na.rm = TRUE) }
panels <- list(xist = "XIST", ygenes = c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"),
               blood = c("HBB", "HBA1", "HBA2", "PTPRC", "CD3E", "CD14"), brain = c("GFAP", "SNAP25", "SYT1", "MBP", "AQP4", "GAD1"),
               choroid_plexus = c("TTR", "FOLR1", "KCNJ13", "CLIC6", "SLC4A5", "OTX2", "KL", "PRLR"),
               ieg = c("FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "ARC", "NPAS4", "NR4A1", "DUSP1", "IER2"))
q <- data.table(gsm = colnames(L), sapply(panels, score))
q[, sex_pred := ifelse(is.na(ygenes - xist), NA, ifelse(ygenes - xist > 0, "M", "F"))]
v <- apply(L, 1, var); top <- order(v, decreasing = TRUE)[seq_len(min(2000, length(v)))]
pc <- prcomp(t(L[top, ]), scale. = FALSE); q[, paste0("PC", 1:5) := as.data.table(pc$x[, 1:min(5, ncol(pc$x))])]
mc <- apply(cor(L[top, ]), 2, median); q[, median_cor := mc]
q[, cor_outlier := median_cor < quantile(median_cor, 0.25) - 3 * IQR(median_cor)]
if (!is.null(meta)) q <- merge(q, meta, by = "gsm", all.x = TRUE, sort = FALSE)
if ("sex" %in% names(q)) {
  ms <- toupper(substr(q$sex, 1, 1)); q[, sex_meta := ifelse(ms %in% c("M", "F"), ms, NA)]
  q[, sex_mismatch := !is.na(sex_meta) & !is.na(sex_pred) & sex_meta != sex_pred]
  say("sex check: metadata sex for ", sum(!is.na(q$sex_meta)), " samples; mismatches ", sum(q$sex_mismatch))
}
say("PCA on the 2000 most variable features (label-free): variance explained PC1-5 ",
    paste(round(100 * summary(pc)$importance[2, 1:min(5, ncol(pc$x))], 1), collapse = " "), " %")
say("correlation outliers (flag only, no removal): ", sum(q$cor_outlier))
for (k in c("blood", "brain", "choroid_plexus", "ieg")) say("panel ", k, ": genes found ", sum(sym %in% panels[[k]]), "; median score ", round(median(q[[k]], na.rm = TRUE), 2))

smp <- pheno[geo_accession %in% colnames(E), .(gsm = geo_accession, title, platform_id, source_name_ch1, matrix_file)]
fwrite(smp, file.path(out, paste0(id, "_samples.tsv")), sep = "\t")
fwrite(feat, file.path(out, paste0(id, "_features.tsv")), sep = "\t")
fwrite(q, file.path(out, paste0(id, "_qc.tsv")), sep = "\t")
fwrite(data.table(feature = rownames(E), E), file.path(out, paste0(id, "_expr.tsv.gz")), sep = "\t")
say("written: ", nrow(E), " features x ", ncol(E), " samples", if (counts) " (counts)" else " (log2)")
