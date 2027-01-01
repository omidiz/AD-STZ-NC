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
if (!is.null(meta) && !"gsm" %in% names(meta)) meta <- NULL
if (!is.null(meta)) meta <- unique(meta[sub(" .*", "", gsm) %in% pheno$geo_accession][, gsm := sub(" .*", "", gsm)], by = "gsm")
# ---- sample filter (a[7]): "gsmfile=<file>" = the GSMs of one analysis cell (Tier B), else a regex on title / source /
# characteristics (e.g. "^cell type: *$", E-MTAB-12751 whole blood). Applied before normalisation where the method allows it.
keep <- NULL
if (!is.na(a[7]) && nzchar(a[7]) && a[7] != "-") {
  if (startsWith(a[7], "gsmfile=")) keep <- trimws(readLines(sub("^gsmfile=", "", a[7]))) else {
    fc <- c("title", grep("^(source_name|characteristics)", names(pheno), value = TRUE))
    keep <- pheno$geo_accession[apply(pheno[, ..fc], 1, function(v) any(grepl(a[7], v, ignore.case = TRUE)))]
  }
  say("sample filter '", a[7], "': ", sum(pheno$geo_accession %in% keep), " of ", nrow(pheno), " samples of the series")
  if (!any(pheno$geo_accession %in% keep)) stop("the sample filter selects no sample of the series")
}
pre_keep <- function(f, g) {  # files (or columns) of the selected samples only, before normalisation
  if (is.null(keep)) return(f)
  k <- !is.na(g) & g %in% keep; say("sample filter before normalisation: ", sum(k), " of ", length(f), " kept")
  if (!any(k)) stop("the sample filter kept no sample"); f[k]
}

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
raw_files <- function() {  # per-sample files: from the RAW.tar, else the files in the download folder (GSM subsets, ArrayExpress)
  if (length(list.files(raw, "_RAW\\.tar$"))) { f <- untar_raw(); return(f[grepl("^GSM[0-9]+", basename(f))]) }
  f <- list.files(raw, full.names = TRUE); f[!dir.exists(f) & !grepl("_series_matrix|\\.annot\\.txt$|filelist|\\.part$|\\.(sdrf|idf)\\.txt$", f)]
}
file_gsm <- function(f) {  # sample of a per-sample file: the GSM in its name, else the sample whose supplementary_file names it
  b <- basename(f); g <- ifelse(grepl("GSM[0-9]+", b), sub(".*?(GSM[0-9]+).*", "\\1", b), NA_character_)
  sc <- grep("^supplementary_file", names(pheno), value = TRUE)
  if (anyNA(g) && length(sc)) for (k in sc) {
    tok <- strsplit(as.character(pheno[[k]]), " ", fixed = TRUE)
    own <- rep(seq_along(tok), lengths(tok)); key <- sub("\\.gz$", "", basename(unlist(tok)))
    m <- own[match(sub("\\.gz$", "", b), key)]; g[is.na(g) & !is.na(m)] <- pheno$geo_accession[m[is.na(g) & !is.na(m)]]
  }
  if (anyNA(g)) say("files without a sample: ", sum(is.na(g)), " (e.g. ", paste(head(b[is.na(g)], 3), collapse = ", "), ")")
  g
}
gsm_of <- function(x) regmatches(x, regexpr("GSM[0-9]+", x))
match_cols <- function(cols) {  # map matrix columns (sample names in an author file) to GSM, using the series-matrix fields
  cn <- sub(":[^:]*$", "", cols); cn <- sub("\\.txt$", "", cn)  # e.g. "<FE file>.txt:gProcessedSignal" -> "<FE file>"
  cn <- sub("\\s*(\\(GE\\))?\\s*-\\s*(total counts|unique gene reads)$", "", cn, ignore.case = TRUE)  # CLC Genomics exports
  cn <- sub("[_ .](count|counts|read_count)$", "", cn, ignore.case = TRUE)  # GSE328687: "<title>_count"
  cn <- sub("\\s*\\((raw|rpkm|fpkm|tpm)\\)$", "", cn, ignore.case = TRUE)  # GSE180081: "CDX003(raw)"
  cn <- sub("^.*/", "", cn); cn <- sub("([._](sorted|aligned|Aligned\\.sortedByCoord\\.out|out))*([._](fastq|fq)(\\.gz)?)?\\.(bam|sam)$", "", cn)  # featureCounts: BAM paths
  g <- rep(NA_character_, length(cols)); hit <- grepl("^GSM[0-9]+$", cn); g[hit] <- cn[hit]
  cmf <- file.path("analysis/human/stage3/colmap", paste0(sub("__.*", "", id), ".tsv"))  # a hand map: column name -> GSM
  if (file.exists(cmf)) {
    cm <- fread(cmf, header = FALSE, skip = 1, col.names = c("col", "gsm")); m <- match(cols, cm$col); g[!is.na(m)] <- cm$gsm[m[!is.na(m)]]
    say("columns matched by the hand map ", basename(cmf), ": ", sum(!is.na(m)), " of ", length(cols)); if (all(!is.na(g))) return(g)
  }
  fields <- c("title", grep("^(description|source_name|characteristics|supplementary_file)", names(pheno), value = TRUE))
  keys <- function(v) {  # candidate names in a field: the whole value, the value after ":", text in [ ], the part before the first ","
    v <- as.character(v); list(v, sub("^[^:]*:\\s*", "", v), sub(".*\\[\\s*([^]]*?)\\s*\\].*", "\\1", v), sub(",.*", "", v))
  }
  for (k in fields) for (kv in keys(pheno[[k]])) {
    nk <- norm(kv); nk[nk == "" | duplicated(nk) | duplicated(nk, fromLast = TRUE)] <- NA  # only unique keys
    m <- match(norm(cn), nk); new <- is.na(g) & !is.na(m) & !pheno$geo_accession[m] %in% g; g[new] <- pheno$geo_accession[m[new]]
  }
  cs <- sub("\\.(avg_signal|avg signal)$", "", cn, ignore.case = TRUE)  # Illumina column suffix (GSE34198: C198.AVG_Signal)
  if (any(is.na(g) & cs != cn)) for (k in fields) for (kv in keys(pheno[[k]])) {
    nk <- norm(kv); nk[nk == "" | duplicated(nk) | duplicated(nk, fromLast = TRUE)] <- NA
    m <- match(norm(cs), nk); new <- is.na(g) & !is.na(m) & !pheno$geo_accession[m] %in% g; g[new] <- pheno$geo_accession[m[new]]
  }
  if (any(is.na(g))) for (k in fields) {  # tokens of a field (e.g. a chip barcode inside the title), at least 6 characters, unique
    tk <- lapply(strsplit(as.character(pheno[[k]]), "[][,;[:space:]()]+"), function(x) unique(norm(x[nchar(x) >= 6])))
    tab <- table(unlist(tk)); tk <- lapply(tk, function(x) x[x %in% names(tab)[tab == 1]])
    own <- rep(seq_along(tk), lengths(tk)); key <- unlist(tk); m <- own[match(norm(cs), key)]
    new <- is.na(g) & !is.na(m); new[new] <- !pheno$geo_accession[m[new]] %in% g; g[new] <- pheno$geo_accession[m[new]]
    if (any(new)) say("  matched by a token of '", k, "': ", sum(new))
  }
  if (all(is.na(g)) && all(grepl("^[0-9]+$", cn)) && mean(grepl("^Sample [0-9]+$", pheno$title)) > 0.9) {  # E-MTAB-12751: column k = "Sample k"
    m <- match(paste("Sample", cn), pheno$title); g[!is.na(m)] <- pheno$geo_accession[m[!is.na(m)]]
    say("numbered columns matched to the samples 'Sample <n>' of the SDRF (assumption, checked by the sex check): ", sum(!is.na(m)))
  }
  if (any(is.na(g)) && mean(grepl("^[0-9]+$", pheno$title)) > 0.9) {  # titles are numbers (GSE221911: "390"; columns "390" or "IN390")
    d0 <- sub("^[^0-9]*([0-9]+)[^0-9]*$", "\\1", cn); m <- match(d0, pheno$title); new <- is.na(g) & !is.na(m) & grepl("^[^0-9]*[0-9]+[^0-9]*$", cn)
    new[new] <- !pheno$geo_accession[m[new]] %in% g; g[new] <- pheno$geo_accession[m[new]]; if (any(new)) say("  matched by the number in the name (titles are numbers): ", sum(new))
  }
  if (all(grepl("^[0-9]+$", cn)) && mean(grepl("^Sample[ _]?[0-9]+$", pheno$title)) > 0.9) {  # GSE198048: "100" = "Sample_100"; this
    m <- match(cn, sub("^Sample[ _]?", "", pheno$title)); g <- pheno$geo_accession[m]  # replaces the key matches (a bare number is ambiguous)
    say("  numbered columns matched to titles 'Sample_<n>': ", sum(!is.na(g)))
  }
  nt <- norm(pheno$title); np <- 0
  for (j in which(is.na(g))) {  # fallback: the column name is a title followed by a suffix (e.g. R15183_merged)
    t <- which(startsWith(norm(cn[j]), nt) & nchar(nt) >= 4)
    if (!length(t) && nchar(norm(cn[j])) >= 8) t <- which(startsWith(nt, norm(cn[j])))  # the title is the column name plus a suffix (GSE171936: <chip>_<pos>_Nonsmoker)
    if (length(t) == 1 && !pheno$geo_accession[t] %in% g) { g[j] <- pheno$geo_accession[t]; np <- np + 1; if (np <= 3) say("  matched by prefix: ", cols[j], " -> ", pheno$title[t]) }
  }
  if (np > 3) say("  matched by prefix: ", np, " columns in all")
  say("columns matched to GSM: ", sum(!is.na(g)), " of ", length(cols), if (any(is.na(g))) paste0("; unmatched e.g. ", paste(head(cols[is.na(g)], 5), collapse = ", ")) else "")
  if (!any(!is.na(g))) stop("no column matched a GSM: read the sample names by hand")
  g
}
sample_dye <- function(g) {  # dye of the sample channel of a two-colour array; the reference channel names a pool or reference
  r <- pheno[geo_accession == g]; txt <- function(ch) tolower(paste(unlist(r[, grep(paste0("^(source_name|characteristics)_ch", ch, "(\\.[0-9]+)?$"), names(r)), with = FALSE]), collapse = " "))
  ref1 <- grepl("reference|pool", txt(1)); ref2 <- grepl("reference|pool", txt(2))
  if (ref1 == ref2) stop("sample channel not clear for ", g)
  if (ref1) r$label_ch2 else r$label_ch1
}
matrix_values <- function() {  # the processed VALUE table of the series matrix (comparison check, series methods), read wide as it is
  # (run tierB1: melt + dcast of GSE97810, 18415 x 1068 values, ran out of time and memory with four rows at once)
  L <- lapply(mats, function(f) {
    l <- readLines(gzfile(f)); b <- grep("^!series_matrix_table_begin", l); e <- grep("^!series_matrix_table_end", l)
    if (!length(b) || e - b < 3) return(NULL)
    d <- fread(text = l[(b + 1):(e - 1)], sep = "\t"); rm(l); setnames(d, 1, "feature"); d[, feature := as.character(feature)]
    if (!is.null(keep)) d <- d[, c("feature", intersect(names(d)[-1], keep)), with = FALSE]
    for (k in names(d)[-1]) if (!is.numeric(d[[k]])) set(d, j = k, value = suppressWarnings(as.numeric(d[[k]])))
    unique(d, by = "feature")
  })
  L <- L[!sapply(L, is.null)]; if (!length(L)) return(NULL)
  if (length(L) == 1) L[[1]] else Reduce(function(x, y) merge(x, y, by = "feature", all = TRUE), L)
}
read_author <- function(f) {  # a header one field shorter than the data rows means the first column (feature ids) has no name
  if (grepl("\\.xlsx?$", f)) {  # title rows above the header (GSE180081, GSE221911): the header is the row above the first numeric rows
    x <- suppressMessages(readxl::read_excel(f, col_names = FALSE, n_max = 40, .name_repair = "minimal"))
    isnum <- apply(as.matrix(x), 1, function(v) mean(!is.na(suppressWarnings(as.numeric(v[-1])))) > 0.5)
    hr <- which(isnum)[1] - 1; if (is.na(hr) || hr < 1) hr <- 1
    if (hr > 1) say("Excel: ", hr - 1, " row(s) above the header skipped")
    return(as.data.table(suppressMessages(readxl::read_excel(f, skip = hr - 1, .name_repair = "unique"))))
  }
  con <- if (grepl("\\.gz$", f)) gzfile(f) else file(f); h0 <- readLines(con, n = 50); close(con)
  nskip <- which(!grepl('^"?#|^\\s*$', h0))[1] - 1  # comment and blank lines before the header (GSE86434)
  h1 <- h0[nskip + 1:2]; if (nskip) say("skipped ", nskip, " comment or blank line(s)")
  sep <- if (grepl("\t", h1[1])) "\t" else ","  # fields counted as separators + 1 (strsplit drops empty trailing fields)
  nf <- function(x) lengths(regmatches(x, gregexpr(sep, x, fixed = TRUE))) + 1; nh <- nf(h1[1]); nd <- nf(h1[2])
  d <- if (sep == "\t") {  # keep only rows with the field count of the first data row (GSE86434: later short rows misled fread)
    fread(cmd = sprintf("%s %s | awk -F'\\t' 'NR > %d && NF == %d'", if (grepl("\\.gz$", f)) "zcat" else "cat", shQuote(f), nskip + 1, nd),
          sep = "\t", header = FALSE)
  } else fread(f, sep = sep, header = FALSE, skip = nskip + 1)
  for (k in names(d)) if (is.character(d[[k]])) {  # quoted numbers (E-MTAB-12751)
    v <- suppressWarnings(as.numeric(d[[k]])); if (mean(!is.na(v[nzchar(d[[k]])])) > 0.95) set(d, j = k, value = v)
  }
  hd <- gsub('^"|"$', "", strsplit(paste0(h1[1], sep, "x"), sep, fixed = TRUE)[[1]]); hd <- trimws(hd[-length(hd)])  # keep empty fields
  if (nh == nd - 1) { hd <- c("feature_id", hd); say("header has one field fewer than the data rows: first column taken as feature ids") }
  hd[hd == ""] <- "feature_id"; setnames(d, make.unique(hd[seq_len(ncol(d))])); d
}
bioc_need <- function(pk) {  # install missing Bioconductor packages one process at a time (four rows at once raced on one package)
  pk <- pk[!sapply(pk, requireNamespace, quietly = TRUE)]; if (!length(pk)) return(invisible(TRUE))
  lk <- file.path(Sys.getenv("P3_LOCKDIR", tempdir()), "p3_bioc_install.lock"); t0 <- Sys.time()
  while (!dir.create(lk, showWarnings = FALSE) && difftime(Sys.time(), t0, units = "mins") < 60) Sys.sleep(5)
  on.exit(unlink(lk, recursive = TRUE))
  for (x in pk) if (!requireNamespace(x, quietly = TRUE)) tryCatch(BiocManager::install(x, update = FALSE, ask = FALSE), error = function(e) say("install failed: ", x))
  invisible(all(sapply(pk, requireNamespace, quietly = TRUE)))
}
peek <- function(f, n = 4) {  # write the first lines of a file to the log (format notes for hand review)
  if (grepl("\\.xlsx?$", f)) { say("--- ", basename(f), " (", round(file.size(f) / 1e6, 1), " MB): Excel file"); return(invisible()) }
  con <- if (grepl("\\.gz$", f)) gzfile(f) else file(f); l <- readLines(con, n = 40, warn = FALSE); close(con)
  l <- l[!grepl("^\\s*$", l)]; say("--- ", basename(f), " (", round(file.size(f) / 1e6, 1), " MB): first lines"); for (x in head(l, n)) say("  ", substr(iconv(x, "latin1", "ASCII", sub = "?"), 1, 400))
}

E <- NULL; feat <- NULL; counts <- FALSE
if (method == "agilent_auto") {  # Agilent: Feature Extraction or ImaGene files; one or two channels (series-matrix channel_count)
  f <- raw_files(); f <- f[grepl("\\.txt(\\.gz)?$", f)]; con <- gzfile(f[1]); h <- readLines(con, n = 1); close(con)
  nch <- suppressWarnings(as.integer(pheno$channel_count[1]))
  method <- if (grepl("^Begin Header", h)) "imagene2" else if (identical(nch, 2L)) "agilent2" else "agilent1"
  say("Agilent format: ", if (method == "imagene2") "ImaGene" else "Feature Extraction", ", channels ", nch, " -> method ", method)
}
if (method == "inspect") {
  f <- c(setdiff(list.files(raw, full.names = TRUE), mats), if (length(list.files(raw, "_RAW\\.tar$"))) head(untar_raw(), 3))
  for (x in f[!dir.exists(f) & !grepl("\\.(tar|annot\\.txt|part)$", f)]) peek(x, 6)
} else if (method == "affy_rma") {
  suppressPackageStartupMessages(library(oligo))
  f <- raw_files(); f <- f[grepl("\\.cel(\\.gz)?$", f, ignore.case = TRUE)]; fg <- setNames(file_gsm(f), basename(f)); f <- pre_keep(f, fg[basename(f)])
  ty <- sapply(f, function(x) tryCatch(affyio::read.celfile.header(x)$cdfName, error = function(e) NA_character_))
  if (any(is.na(ty))) {  # E-MTAB-5278 run 7: a truncated CEL file (an interrupted download)
    say("FLAG UNREADABLE-ARRAY: ", sum(is.na(ty)), " CEL file(s) unreadable (truncated?), left out (technical reason, protocol 8.2): ", paste(head(basename(f[is.na(ty)]), 10), collapse = ", "))
    f <- f[!is.na(ty)]; ty <- ty[!is.na(ty)]
  }
  say("CEL array types: ", paste(names(table(ty)), table(ty), collapse = "; "))
  for (t in unique(ty)) {
    pd <- oligo:::cleanPlatformName(t)
    bioc_need(pd)
    if (requireNamespace(pd, quietly = TRUE)) {
      r <- oligo::rma(oligo::read.celfiles(f[ty == t], pkgname = pd)); e <- exprs(r)
    } else {  # no oligo annotation package (GSE132607: PrimeView): affy RMA with the CDF package
      cdf <- paste0(tolower(gsub("[^A-Za-z0-9]", "", t)), "cdf")
      if (!bioc_need(c("affy", cdf))) stop("no oligo package and no CDF package for ", t)
      e <- Biobase::exprs(affy::justRMA(filenames = f[ty == t])); say("FLAG AFFY-CDF: no oligo package for ", t, ": RMA with affy and the ", cdf, " package")
    }
    colnames(e) <- fg[basename(f[ty == t])]; say(t, ": RMA ", nrow(e), " probe sets x ", ncol(e), " arrays")  # both keep the file order
    E <- if (is.null(E)) e else { k <- intersect(rownames(E), rownames(e)); say("second array type: kept ", length(k), " shared probe sets"); cbind(E[k, ], e[k, ]) }
  }
} else if (method == "agilent1") {
  f <- raw_files(); f <- f[grepl("\\.txt(\\.gz)?$", f)]; f <- pre_keep(f, file_gsm(f)); peek(f[1], 3)
  x <- read.maimages(f, source = "agilent", green.only = TRUE, other.columns = "gIsWellAboveBG")
  ctl <- if (!is.null(x$genes$ControlType)) x$genes$ControlType != 0 else rep(FALSE, nrow(x))
  y <- normalizeBetweenArrays(backgroundCorrect(x, method = "normexp", offset = 16), method = "quantile")
  y <- avereps(y[!ctl, ], ID = y$genes$ProbeName[!ctl])  # replicate spots of the same probe (not probes sharing a symbol)
  E <- y$E; colnames(E) <- file_gsm(f); say("Agilent single colour: normexp + quantile; ", nrow(E), " probes x ", ncol(E), " arrays")
} else if (method %in% c("twocol_generic", "imagene2", "agilent2")) {
  f <- raw_files(); f <- f[grepl("\\.txt(\\.gz)?$", f)]
  if (method != "imagene2") f <- pre_keep(f, file_gsm(f)); peek(f[1], 2)
  if (method == "agilent2") {
    x <- read.maimages(f, source = "agilent"); arr <- gsm_of(basename(f))
    if (!is.null(x$genes$ControlType)) x <- x[x$genes$ControlType == 0, ]
  } else if (method == "imagene2") {  # one file per channel: 532 nm = Cy3 (green), 635 nm = Cy5 (red)
    g <- sort(f[grepl("_532\\.txt(\\.gz)?$", basename(f))]); r5 <- f[grepl("_635\\.txt(\\.gz)?$", basename(f))]; g <- pre_keep(g, gsm_of(basename(g)))
    r <- r5[match(gsm_of(basename(g)), gsm_of(basename(r5)))]  # pair by GSM (file names differ, e.g. GSM572517 ..._NSr_635)
    if (anyNA(r)) stop("no 635 file for: ", paste(head(basename(g[is.na(r)]), 3), collapse = ", "))
    x <- read.maimages(cbind(g, r), source = "imagene"); arr <- gsm_of(basename(g))
  } else {
    # GSE30272 (pilot run 4): with SR as red, log2(sample/reference) correlated at r = -0.95 with the authors' values on all 269
    # arrays and the Y genes were reversed by sex: in this format SR holds Cy3 (the sample) and SG Cy5 (the reference)
    x <- read.maimages(f, source = "generic", columns = list(R = "SG_Mean", G = "SR_Mean", Rb = "SG_bkMean", Gb = "SR_bkMean"),
                       annotation = c("PlatePos", "CloneID", "CloneTitle", "Flag")); arr <- gsm_of(basename(f))
  }
  ids <- NULL; gp <- unique(pheno$platform_id)
  for (k in names(x$genes)) { v <- as.character(x$genes[[k]]); o <- mean(v %in% unlist(lapply(gp, function(p) gpl_symbols(p)$feature))); if (o > 0.5) { ids <- v; say("probe ids from column '", k, "' (", round(100 * o), "% in the platform table)"); break } }
  if (is.null(ids)) stop("no probe id column matches the platform table: ", paste(names(x$genes), collapse = ", "))
  y <- normalizeWithinArrays(backgroundCorrect(x, method = "normexp", offset = 50), method = "loess")
  dye <- sapply(arr, sample_dye); say("sample channel dye: ", paste(names(table(dye)), table(dye), collapse = "; "), "; the reference channel is not a sample (protocol 8.1)")
  Mv <- y$M; Mv[, toupper(dye) == "CY3"] <- -Mv[, toupper(dye) == "CY3"]  # log2(sample / reference) on every array
  E <- avereps(Mv, ID = ids); E <- E[!is.na(rownames(E)) & rownames(E) != "", ]; colnames(E) <- arr
  say("two-colour: normexp (offset 50) + within-array loess; log2(sample/reference); ", nrow(E), " probes x ", ncol(E), " arrays")
} else if (method == "series_ratio_log10") {  # no raw channel files: processed log10(sample/reference) of the series matrix, as log2
  E <- matrix_values(); rn <- as.character(E$feature); E <- as.matrix(E[, -1]); rownames(E) <- rn; E <- E * log2(10)
  say("FLAG PROCESSED: series-matrix log10 ratios v the common pool, multiplied by log2(10); ", nrow(E), " features x ", ncol(E), " samples")
  if (!is.na(a[6]) && nzchar(a[6])) {  # what is the supplementary 'raw' file? correlate it with the processed ratios (log only)
    d <- read_author(file.path(raw, a[6])); num <- setdiff(names(d)[sapply(d, is.numeric)], names(d)[1]); R <- as.matrix(d[, ..num]); rownames(R) <- as.character(d[[1]])
    rc <- colnames(R); g <- match_cols(rc); k <- intersect(rownames(R), rownames(E))
    isref <- grepl("pool|reference", rc, ignore.case = TRUE); say("supplementary file: ", sum(isref), " pool columns, ", sum(!isref), " sample columns")
    j <- intersect(g[!isref], g[isref]); j <- head(j[!is.na(j)], 30)
    if (length(j)) {
      r1 <- sapply(j, function(s) cor(log10(R[k, which(g == s & !isref)]), E[k, s], method = "spearman", use = "pair"))
      r2 <- sapply(j, function(s) cor(log10(R[k, which(g == s & !isref)] / R[k, which(g == s & isref)]), E[k, s], method = "spearman", use = "pair"))
      say("supplementary v processed ratios (", length(j), " samples): Spearman r of log10(sample) ", round(median(r1, na.rm = TRUE), 2),
          "; of log10(sample/pool) ", round(median(r2, na.rm = TRUE), 2), " (if near 1, the file holds both channels: channel reading possible)")
    }
  }
} else if (method %in% c("kallisto", "salmon")) {  # per-sample kallisto / salmon (batch 3) files -> gene counts with tximport (Ensembl 112 map)
  if (method == "salmon") {
    f <- list.files(raw, "\\.quant\\.sf\\.gz$", full.names = TRUE); say("salmon files: ", length(f))
  } else {
    f <- raw_files(); fa <- f[grepl("abundance\\.(tsv|h5)(\\.gz)?$", f)]
    if (!length(fa)) fa <- f[sapply(f, function(x) { con <- gzfile(x); h <- readLines(con, n = 1); close(con); grepl("target_id", h) && grepl("est_counts", h) })]
    f <- fa; say("kallisto files: ", length(f))
  }
  gtf <- Sys.getenv("P3_GTF", "/kaggle/temp/Homo_sapiens.GRCh38.112.gtf.gz")
  if (!file.exists(gtf)) download.file("https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz", gtf, quiet = TRUE)
  tl <- fread(cmd = paste("zcat", shQuote(gtf), "| awk -F'\\t' '$3==\"transcript\"' | cut -f9"), sep = "\n", header = FALSE)[[1]]
  t2g <- data.table(tx = sub('.*transcript_id "([^"]+)".*', "\\1", tl), gene = sub('.*gene_id "([^"]+)".*', "\\1", tl))
  t2g <- unique(t2g)
  txi <- tximport::tximport(f, type = method, tx2gene = t2g, ignoreTxVersion = TRUE, ignoreAfterBar = TRUE, countsFromAbundance = "no")
  E <- txi$counts; counts <- TRUE
  colnames(E) <- if (method == "salmon") sub("\\.quant\\.sf\\.gz$", "", basename(f)) else file_gsm(f)  # salmon files: <GSM or BioSample>.quant.sf.gz
  say(method, " estimated counts summed to genes (tximport, Ensembl 112 map; non-integer counts expected): ", nrow(E), " genes x ", ncol(E), " samples")
} else if (method == "series") {  # the VALUE table of the series matrix (targeted arrays, platforms without raw files)
  PVs <- matrix_values(); if (is.null(PVs) || nrow(PVs) < 10) stop("the series matrix holds no value table: read the files by hand")
  M <- as.matrix(PVs[, -1]); rownames(M) <- as.character(PVs$feature); M <- M[, pre_keep(colnames(M), colnames(M)), drop = FALSE]
  na <- rowSums(is.na(M)) > 0; if (any(na)) { say("rows with missing values dropped: ", sum(na), " of ", nrow(M)); M <- M[!na, , drop = FALSE] }
  if (nrow(M) < 50) stop("fewer than 50 complete rows in the series matrix: read the files by hand")
  logscale <- any(M < 0) || max(M) < 30
  E <- if (logscale) M else log2(pmax(M, 1))
  say("FLAG PROCESSED: the series-matrix values (", if (logscale) "log scale, kept as they are" else "log2", "); normalisation as deposited by the authors")
} else if (method == "counts_persample") {  # one count file per sample (RAW.tar): htseq-count, featureCounts, RSEM, STAR ReadsPerGene
  f <- raw_files(); f <- f[!grepl("\\.(tar|annot\\.txt|part)$", f)]
  f <- f[!grepl("\\.(vcf|bw|bigwig|bam|bai|bed|bedgraph|wig)(\\.gz)?$", f, ignore.case = TRUE)]  # GSE68559: genotype files next to the expression files
  if (!length(f)) stop("no per-sample expression file (only genotype, coverage or alignment files): FASTQ or leave out")
  f <- pre_keep(f, file_gsm(f)); peek(f[1], 5)
  one <- function(x) {
    con <- gzfile(x); h <- readLines(con, n = 60); close(con); h <- h[!grepl("^#", h) & nzchar(h)]
    hdr <- !grepl("[\t ,][-0-9.eE+]+\\s*$", h[1])  # a first line ending in a number is data (htseq-count, STAR)
    d <- fread(cmd = paste(if (grepl("\\.gz$", x)) "zcat" else "cat", shQuote(x), "| grep -v '^#'"), header = hdr)
    nm <- names(d); idc <- nm[1]; num <- nm[sapply(d, is.numeric)]; num <- setdiff(num, idc)
    if (any(grepl("^(tpm|fpkm|rpkm)$", num, ignore.case = TRUE)) && !any(grepl("count|numreads|reads", num, ignore.case = TRUE))) {
      fp <- grep("^(fpkm|rpkm|tpm)$", num, ignore.case = TRUE, value = TRUE)[1]; assign("fpkm_only", TRUE, envir = .GlobalEnv)  # GSE68559
      v <- setNames(d[[fp]], as.character(d[[idc]])); return(v[!grepl("^(__|N_)", names(v))])
    }
    cc <- if (any(grepl("^expected_count$", num, ignore.case = TRUE))) grep("^expected_count$", num, ignore.case = TRUE, value = TRUE)[1]  # RSEM
      else if (any(grepl("^numreads$", num, ignore.case = TRUE))) stop("salmon transcript files: use method salmon (tximport)")
      else if (!hdr && length(num) == 3) {  # STAR ReadsPerGene: unstranded, forward, reverse
        s3 <- colSums(d[!grepl("^N_", d[[idc]]), ..num]); if (max(s3[2:3]) / max(1, min(s3[2:3])) > 3) num[1 + which.max(s3[2:3])] else num[1] }
      else if (any(grepl("count|reads", num, ignore.case = TRUE))) tail(grep("count|reads", num, ignore.case = TRUE, value = TRUE), 1)
      else tail(num, 1)  # htseq-count (2 columns) and featureCounts (the last column)
    v <- setNames(d[[cc]], as.character(d[[idc]])); v[!grepl("^(__|N_)", names(v))]
  }
  one0 <- one; one <- function(x) {  # Cufflinks isoforms.fpkm_tracking (GSE68559): FPKM summed over the isoforms of a gene
    v <- one0(x); if (!exists("fpkm_only") || !mean(grepl("^ENST", names(v))) > 0.5) return(v)
    d <- fread(cmd = paste("zcat -f", shQuote(x)), select = c("tracking_id", "gene_id"))
    gid <- d$gene_id[match(names(v), d$tracking_id)]; if (all(is.na(gid))) return(v)
    tapply(v, gid, sum)
  }
  L <- lapply(f, function(x) tryCatch(one(x), error = function(e) { say("file not read: ", basename(x), ": ", conditionMessage(e)); NULL }))
  ok <- !sapply(L, is.null); if (!any(ok)) stop("no per-sample count file could be read")
  k <- Reduce(intersect, lapply(L[ok], names)); say("per-sample count files read: ", sum(ok), " of ", length(f), "; shared features ", length(k))
  E <- sapply(L[ok], function(v) v[k]); rownames(E) <- k; colnames(E) <- file_gsm(f[ok]); counts <- TRUE
  if (exists("fpkm_only")) { E <- log2(E + 1); counts <- FALSE; say("FLAG FPKM-ONLY: the per-sample files hold FPKM / TPM only: log2(x + 1), not counts (limma-trend only)") }
  if (counts && any(abs(E - round(E)) > 1e-6, na.rm = TRUE)) say("FLAG NOT-INTEGER: the per-sample counts are not integers (expected counts?)")
} else if (method %in% c("illumina_neqc", "abi_quantile", "table_quantile", "counts", "fpkm_log", "processed")) {
  f <- file.path(raw, strsplit(a[6], ";", fixed = TRUE)[[1]][1])
  if (!file.exists(f)) { f2 <- list.files(raw, full.names = TRUE); f2 <- f2[grepl(a[6], basename(f2))]; if (length(f2)) f <- f2[1] }  # ArrayExpress: a regex
  peek(f, 3)
  d <- read_author(f)
  idn <- grep("^(probe_?id|id_ref|probe_?name|probeid|gene[ _.]?id|ensembl([ _.]?gene)?([ _.]?id)?|ensid|target_id)$", names(d), ignore.case = TRUE, value = TRUE)
  idc <- if (length(idn)) idn[1] else names(d)[1]  # a named id column first (GSE86434: PROBE_ID after a row index)
  num <- names(d)[sapply(d, is.numeric)]; num <- setdiff(num, c(idc, grep("^(x|v1|feature_id|start|end|length|gene_start|gene_end|gene_length|chromosome|chr)$", names(d), ignore.case = TRUE, value = TRUE)))
  det <- grep("detection|pval|p[._ ]?value", num, ignore.case = TRUE, value = TRUE); val <- setdiff(num, det)
  if (any(grepl("avg_signal", val, ignore.case = TRUE))) val <- grep("avg_signal", val, ignore.case = TRUE, value = TRUE)  # not BEAD_STDERR, NBEADS
  crx <- "total counts|read count|raw count|[_ .]counts?$|\\(raw\\)$"
  if (method == "counts" && any(grepl(crx, val, ignore.case = TRUE)) && !all(grepl(crx, val, ignore.case = TRUE)))
    val <- grep(crx, val, ignore.case = TRUE, value = TRUE)  # the count columns of an export that also holds RPKM / TPM (GSE249477, GSE328687)
  say("file columns: ", ncol(d), "; id column '", idc, "'; numeric ", length(num), " (detection ", length(det), ", values ", length(val), ")")
  if (!is.null(keep)) { g0 <- match_cols(val); k <- which(g0 %in% keep); say("sample filter before normalisation: ", length(k), " of ", length(val), " columns kept")
    if (!length(k)) stop("the sample filter kept no sample"); if (length(det) == length(val)) det <- det[k]; val <- val[k] }
  M <- as.matrix(d[, ..val]); rownames(M) <- as.character(d[[idc]])
  na <- rowSums(is.na(M)) > 0; if (any(na)) { say("rows with missing values dropped: ", sum(na), " of ", nrow(M)); M <- M[!na, , drop = FALSE] }
  logscale <- any(M < 0) || max(M) < 30  # a "raw" table already on a log scale (GSE85426: gProcessedSignal as log values)
  if (logscale) say("FLAG PROCESSED-LOG: values are on a log scale already (min ", round(min(M), 2), ", max ", round(max(M), 2), "): not logged again")
  if (method == "illumina_neqc" && logscale) {
    E <- normalizeBetweenArrays(M, method = "quantile"); say("Illumina values on a log scale: quantile only (neqc needs raw intensities)")
  } else if (method == "illumina_neqc") {
    if (length(det)) { P0 <- as.matrix(d[, ..det]); if (any(na)) P0 <- P0[!na, , drop = FALSE] }
    if (!length(det)) {
      E <- normalizeBetweenArrays(log2(pmax(M, 1)), method = "quantile")
      say("FLAG NO-DETECTION: no detection p-values and no control probes in the file: neqc is not possible; log2 + quantile (no background correction)")
    } else {
      if (length(det) != length(val)) stop("detection and value columns do not pair: read by hand")
      P <- P0; if (median(P, na.rm = TRUE) > 0.5) { P <- 1 - P; say("detection given as 1 - p: converted") }
      x <- new("EListRaw", list(E = M, other = list(Detection = P), genes = data.frame(ID = rownames(M))))
      E <- tryCatch({ e <- neqc(x, detection.p = "Detection")$E; say("neqc (normexp with detection p-values, quantile, log2)"); e },
        error = function(err) { say("FLAG NEQC-FAILED: ", conditionMessage(err), ": log2 + quantile instead (no sample removed)")
                                normalizeBetweenArrays(log2(pmax(M, 1)), method = "quantile") })
    }
  } else if (method %in% c("abi_quantile", "table_quantile")) {
    E <- normalizeBetweenArrays(if (logscale) M else log2(pmax(M, 1)), method = "quantile"); say(if (logscale) "quantile (log values)" else "log2 + quantile")
  } else if (method == "processed") {
    E <- if (logscale) M else log2(pmax(M, 1)); say("FLAG PROCESSED: the authors' processed matrix, ", if (logscale) "kept as it is (log scale)" else "log2")
  } else if (method == "fpkm_log") {
    E <- log2(M + 1); say("FLAG FPKM-ONLY: RPKM / FPKM values, log2(x + 1); not counts (limma-trend only)")
  } else {
    if (logscale) {
      E <- M; say("FLAG PROCESSED-LOG: the 'count' file holds negative values, so it is on a log scale (normalised): used as log expression (limma-trend), not counts")
    } else {
      if (any(abs(M - round(M)) > 1e-6, na.rm = TRUE)) say("FLAG NOT-INTEGER: the count file holds non-integer values (normalised?)")
      E <- M; counts <- TRUE; say("author counts kept as counts")
    }
  }
  colnames(E) <- match_cols(colnames(E))
}
if (is.null(E)) { say("no matrix (", method, ")"); quit(save = "no") }
E <- E[, !is.na(colnames(E)), drop = FALSE]
if (!is.null(keep)) {  # the sample filter on the final matrix (all methods)
  say("sample filter: ", sum(colnames(E) %in% keep), " of ", ncol(E), " samples kept"); E <- E[, colnames(E) %in% keep, drop = FALSE]
  if (!ncol(E)) stop("the sample filter kept no sample")
}
if (any(duplicated(colnames(E)))) stop("two columns matched the same GSM: ", paste(unique(colnames(E)[duplicated(colnames(E))]), collapse = ", "))
PV <- if (!method %in% c("series_ratio_log10", "series")) tryCatch(matrix_values(), error = function(e) NULL) else NULL
proc_cor <- setNames(rep(NA_real_, ncol(E)), colnames(E))
if (!is.null(PV) && nrow(PV) > 100) {  # our values against the authors' processed values, per sample (sample matching and orientation check)
  rn <- as.character(PV$feature); PV <- as.matrix(PV[, -1]); rownames(PV) <- rn
  k <- intersect(rownames(E), rownames(PV)); j <- intersect(colnames(E), colnames(PV))
  if (length(k) > 100 && length(j)) {
    Lq <- if (method == "counts") log2(E[k, j, drop = FALSE] + 1) else E[k, j, drop = FALSE]
    proc_cor[j] <- sapply(j, function(s) suppressWarnings(cor(Lq[, s], PV[k, s], method = "spearman", use = "pair")))
    say("v the series-matrix values: ", length(j), " samples, ", length(k), " features; Spearman r median ", round(median(proc_cor, na.rm = TRUE), 3),
        ", min ", round(min(proc_cor, na.rm = TRUE), 3), "; samples with r < 0.5: ", sum(proc_cor < 0.5, na.rm = TRUE))
  } else say("series-matrix values: no shared features or samples (", length(k), ", ", length(j), ")")
} else say("series matrix holds no value table (or not used)")

# ---- features and symbols ----
feat <- data.table(feature = rownames(E))
ann <- rbindlist(lapply(unique(pheno$platform_id), gpl_symbols), fill = TRUE)
if (nrow(ann)) feat <- merge(feat, unique(ann, by = "feature"), by = "feature", all.x = TRUE, sort = FALSE)
if ((!"symbol" %in% names(feat) || isTRUE(mean(is.na(feat$symbol)) > 0.9)) && isTRUE(mean(grepl("^ILMN_", feat$feature)) > 0.5)) {
  say("Illumina probe ids, but the platform table is not by probe: symbols from GPL10558 (HumanHT-12 v4, ILMN ids)")
  feat <- merge(feat[, .(feature)], unique(gpl_symbols("GPL10558"), by = "feature"), by = "feature", all.x = TRUE, sort = FALSE)
}
if (!"symbol" %in% names(feat) || isTRUE(mean(is.na(feat$symbol)) > 0.9)) {  # Ensembl or Entrez ids in an author file
  suppressPackageStartupMessages(library(org.Hs.eg.db)); k <- sub("\\..*", "", feat$feature)
  kt <- if (mean(grepl("^ENSG", k)) > 0.5) "ENSEMBL" else if (mean(grepl("^[0-9]+$", k)) > 0.5) "ENTREZID" else "SYMBOL"
  sy <- tryCatch(suppressMessages(mapIds(org.Hs.eg.db, k, "SYMBOL", kt, multiVals = "first")), error = function(e) { say("no symbols from org.Hs.eg.db (", kt, ")"); rep(NA_character_, length(k)) })
  feat[, symbol := unname(sy)]; feat[, symbol_source := paste("org.Hs.eg.db from", kt)]
}
feat <- feat[match(rownames(E), feature)]; say("features with a symbol: ", sum(!is.na(feat$symbol)), " of ", nrow(feat))

# ---- sample checks (protocol 8.2, 8.3); no group labels ----
if (counts) {  # a sample with no counts (GSE311885) cannot be scaled
  z0 <- !(colSums(E, na.rm = TRUE) > 0)
  if (any(z0)) { say("FLAG UNREADABLE-ARRAY: ", sum(z0), " sample(s) with no counts left out (technical reason, protocol 8.2): ", paste(head(colnames(E)[z0], 10), collapse = ", ")); E <- E[, !z0, drop = FALSE] }
  E[is.na(E)] <- 0
}
L <- if (counts) { suppressPackageStartupMessages(library(edgeR)); cpm(E, log = TRUE, prior.count = 2) } else E
bad <- colMeans(!is.finite(L)) > 0.5  # an array with mostly missing / infinite values (E-MTAB-5278 run 6: no row was complete)
if (any(bad)) {
  say("FLAG UNREADABLE-ARRAY: ", sum(bad), " sample(s) with > 50% non-finite values left out (technical reason, protocol 8.2): ", paste(head(colnames(L)[bad], 10), collapse = ", "))
  E <- E[, !bad, drop = FALSE]; L <- L[, !bad, drop = FALSE]
}
fin <- rowSums(is.finite(L)) == ncol(L); say("features finite in every sample: ", sum(fin), " of ", nrow(L))
if (!any(fin)) stop("no feature is finite in every sample: read the matrix by hand")
L <- L[fin, , drop = FALSE]; sym <- feat$symbol[fin]
z <- t(scale(t(L))); z[!is.finite(z)] <- NA
score <- function(g) { i <- which(sym %in% g); if (!length(i)) return(rep(NA, ncol(L))); colMeans(z[i, , drop = FALSE], na.rm = TRUE) }
panels <- list(xist = "XIST", ygenes = c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"),
               blood = c("HBB", "HBA1", "HBA2", "PTPRC", "CD3E", "CD14"), brain = c("GFAP", "SNAP25", "SYT1", "MBP", "AQP4", "GAD1"),
               choroid_plexus = c("TTR", "FOLR1", "KCNJ13", "CLIC6", "SLC4A5", "OTX2", "KL", "PRLR"),
               ieg = c("FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "ARC", "NPAS4", "NR4A1", "DUSP1", "IER2"))
q <- data.table(gsm = colnames(L), sapply(panels, score))
q[, sex_pred := as.character(ifelse(is.na(ygenes - xist), NA, ifelse(ygenes - xist > 0, "M", "F")))]  # character: "F" in a logical column becomes FALSE
if (all(is.na(q$xist)) && sum(!is.na(q$ygenes)) > 10) {  # no XIST on the platform: two clusters of the Y-gene score, kept only if well separated
  y <- q$ygenes; ok <- !is.na(y); km <- kmeans(y[ok], centers = range(y[ok]))
  sep <- abs(diff(km$centers[, 1])) / sqrt(km$tot.withinss / (sum(ok) - 2))
  say("no XIST probe: sex from the Y genes alone (2 clusters); separation ", round(sep, 1), " pooled SD", if (sep < 4) ": too weak, sex not predicted" else "")
  if (sep >= 4) q[ok, sex_pred := ifelse(km$cluster == which.max(km$centers[, 1]), "M", "F")]
}
v <- apply(L, 1, var); top <- order(v, decreasing = TRUE)[seq_len(min(2000, length(v)))]
pc <- prcomp(t(L[top, ]), scale. = FALSE); npc <- min(5, ncol(pc$x)); q[, paste0("PC", 1:npc) := as.data.table(pc$x[, 1:npc, drop = FALSE])]
mc <- apply(cor(L[top, ]), 2, median); q[, median_cor := mc]
q[, processed_cor := proc_cor[gsm]]
q[, cor_outlier := median_cor < quantile(median_cor, 0.25) - 3 * IQR(median_cor)]
if (!is.null(meta)) q <- merge(q, meta, by = "gsm", all.x = TRUE, sort = FALSE)
ch <- grep("^characteristics", names(pheno), value = TRUE)  # sex as given in the GEO characteristics (fallback for stage-2 gaps)
gs <- if (!length(ch)) rep(NA_character_, nrow(pheno)) else apply(pheno[, ..ch], 1, function(v) { v <- v[grepl("^\\s*(sex|gender)\\s*:", v, ignore.case = TRUE)]; if (length(v)) sub("^[^:]*:\\s*", "", v[1]) else NA })
geo_sex <- setNames(toupper(substr(trimws(gs), 1, 1)), pheno$geo_accession)
if (!"sex" %in% names(q)) q[, sex := NA_character_]
{  # sex from metadata, then the sex check
  ms <- toupper(substr(q$sex, 1, 1)); ms[!ms %in% c("M", "F")] <- geo_sex[q$gsm][!ms %in% c("M", "F")]
  q[, sex_meta := ifelse(ms %in% c("M", "F"), ms, NA)]
  q[, sex_mismatch := !is.na(sex_meta) & !is.na(sex_pred) & sex_meta != sex_pred]
  say("sex check: metadata sex for ", sum(!is.na(q$sex_meta)), " samples; mismatches ", sum(q$sex_mismatch))
}
say("PCA on the 2000 most variable features (label-free): variance explained PC1-5 ",
    paste(round(100 * summary(pc)$importance[2, 1:min(5, ncol(pc$x))], 1), collapse = " "), " %")
say("correlation outliers (flag only, no removal): ", sum(q$cor_outlier))
for (k in c("blood", "brain", "choroid_plexus", "ieg")) say("panel ", k, ": genes found ", sum(sym %in% panels[[k]]), "; median score ", round(median(q[[k]], na.rm = TRUE), 2))

sc <- intersect(c("geo_accession", "title", "platform_id", "source_name_ch1", "description", "matrix_file"), names(pheno))
smp <- pheno[geo_accession %in% colnames(E), ..sc]; setnames(smp, "geo_accession", "gsm")
fwrite(smp, file.path(out, paste0(id, "_samples.tsv")), sep = "\t")
fwrite(feat, file.path(out, paste0(id, "_features.tsv")), sep = "\t")
fwrite(q, file.path(out, paste0(id, "_qc.tsv")), sep = "\t")
fwrite(data.table(feature = rownames(E), E), file.path(out, paste0(id, "_expr.tsv.gz")), sep = "\t")
say("written: ", nrow(E), " features x ", ncol(E), " samples", if (counts) " (counts)" else " (log2)")
