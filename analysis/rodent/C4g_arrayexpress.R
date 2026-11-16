# C4g (R part) - the ArrayExpress array cells that need array normalisation (added 2026-11-15), same layout and rules as C4b:
#   E-MTAB-1937  Agilent single-colour Feature Extraction files -> limma normexp background (offset 16) + quantile (as C4b);
#                gene names from the files (GeneName).
#   E-MTAB-2121  Affymetrix Mouse Gene 1.1 ST CEL files -> oligo RMA, transcript-cluster 'core' level (as C4b); genes from the GEO
#                platform table of GPL11533 (= A-GEOD-11533).
#   E-MTAB-6772  Illumina GenomeStudio probe tables (AVG_Signal + detection p-value per array, no control probes) -> limma neqc, with
#                the background estimated from the detection p-values (protocol 8: neqc for non-normalised Illumina data);
#                genes from the SYMBOL column.
#   All samples of a record used in any of its cells are normalised together; probes -> genes by the highest mean (MaxMean).
# Samples, groups and files: extra_sources/arrayexpress/AE_samples.tsv (built from the SDRFs by C4g_arrayexpress.py --sheet).
# Files are downloaded from the BioStudies FTP into ~/ndad_data/raw/<record>/. A failure costs only the cells of that record.
# Run after C4g_arrayexpress.py, from the repository root:   Rscript analysis/rodent/C4g_arrayexpress.R [--resume] [--record E-MTAB-2121]
# (the main driver runs one R process per record, so that a crash in one record does not lose the others)
# Output: rows added to analysis/rodent/C4g_cells.tsv (rows of these cells are replaced, other rows kept).
suppressPackageStartupMessages({ library(limma); library(data.table) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
targs <- commandArgs(trailingOnly = TRUE)
resume <- "--resume" %in% targs
only <- if ("--record" %in% targs) targs[which(targs == "--record") + 1] else ""  # one record per R process (a crash costs one record)
raw <- path.expand("~/ndad_data/raw"); out <- path.expand("~/ndad_data/cells")
A <- fread(file.path(here, "extra_sources/arrayexpress/AE_samples.tsv"), colClasses = "character")
A <- A[Kind %in% c("agilent", "affy", "illumina")]
if (only != "") A <- A[Record == only]
PLATFORM <- c(agilent = "A-MEXP-2171 (Agilent single-colour)", affy = "A-GEOD-11533 = GPL11533 (Affymetrix Mouse Gene 1.1 ST)",
              illumina = "A-MEXP-932 (Illumina; GenomeStudio probe tables)")

ae_url <- function(acc, f) {  # E-MTAB-1937 -> .../E-MTAB-/937/E-MTAB-1937/Files/<f>
  n <- as.integer(sub("^E-MTAB-", "", acc))
  sprintf("https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/%03d/%s/Files/%s", n %% 1000, acc, f)
}
fetch <- function(url, dest) {
  # the 2026-11-15 run got 403 / empty replies from the EBI server and a truncated CEL file then crashed R (segfault in affyio):
  # each file goes to <dest>.part, is checked against the server's Content-Length and only then renamed
  size_of <- function() {
    h <- tryCatch(system2("curl", c("-sS", "-L", "-I", "--connect-timeout", "30", shQuote(url)), stdout = TRUE, stderr = FALSE), error = function(e) "")
    v <- suppressWarnings(as.numeric(sub("(?i)^content-length:\\s*", "", grep("(?i)^content-length:", h, value = TRUE, perl = TRUE), perl = TRUE)))
    if (length(v)) tail(v, 1) else NA
  }
  if (file.exists(dest) && file.size(dest) > 0) return(TRUE)
  part <- paste0(dest, ".part")
  for (i in 1:6) {
    unlink(part)
    ok <- system2("curl", c("-sS", "-L", "-f", "--retry", "3", "--connect-timeout", "30", "-o", shQuote(part), shQuote(url))) == 0
    want <- size_of()
    if (ok && file.exists(part) && file.size(part) > 0 && (is.na(want) || file.size(part) == want)) { file.rename(part, dest); return(TRUE) }
    Sys.sleep(20 * i)
  }
  unlink(part); FALSE
}

gpl_map <- function(gpl) {  # probe ID -> gene label from the GEO platform table (the C4b function, reduced to the columns used here)
  dir.create(file.path(raw, "GPL"), showWarnings = FALSE, recursive = TRUE)
  stem <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/platforms/%snnn/%s/", substr(gpl, 1, nchar(gpl) - 3), gpl)
  for (src in c("annot", "soft")) {
    f <- file.path(raw, "GPL", paste0(gpl, "_", src, "_table.tsv"))
    url <- paste0(stem, src, "/", if (src == "annot") paste0(gpl, ".annot.gz") else paste0(gpl, "_family.soft.gz"))
    if (!file.exists(f) || file.size(f) == 0)
      system(sprintf("curl -sS -L -f --retry 3 %s 2>/dev/null | gzip -dc 2>/dev/null | awk '/^!platform_table_begin/{t=1;next} /^!platform_table_end/{exit} t' > %s",
                     shQuote(url), shQuote(f)))
    if (!file.exists(f) || file.size(f) == 0) next
    tab <- fread(f, sep = "\t", quote = "", fill = TRUE, colClasses = "character")
    nm <- names(tab); pick <- function(pat) grep(pat, nm, ignore.case = TRUE, value = TRUE)[1]
    sym <- if (!is.na(c <- pick("^(gene symbol|gene_symbol|symbol)$"))) tab[[c]]
      else if (!is.na(c <- pick("^gene_assignment$"))) trimws(sapply(strsplit(tab[[c]], "//"), `[`, 2))
      else next
    sym <- trimws(sub("///.*", "", sym))
    ok <- !is.na(sym) & sym != "" & sym != "---"
    return(setNames(sym[ok], tab$ID[ok]))
  }
  NULL
}

collapse <- function(E, map) {  # probes -> genes (MaxMean)
  g <- map[rownames(E)]; keep <- !is.na(g) & g != "" & !grepl("^A_[0-9]+_P", g)
  E <- E[keep, , drop = FALSE]; g <- g[keep]
  o <- order(g, -rowMeans(E)); E <- E[o, , drop = FALSE]; g <- g[o]
  E <- E[!duplicated(g), , drop = FALSE]; rownames(E) <- g[!duplicated(g)]; E
}

agilent <- function(files) {
  x <- read.maimages(files, source = "agilent", green.only = TRUE, verbose = FALSE)
  y <- normalizeBetweenArrays(backgroundCorrect(x, method = "normexp", offset = 16), method = "quantile")
  if (!is.null(y$genes$ControlType)) y <- y[y$genes$ControlType == 0, ]  # control spots out
  E <- y$E; rownames(E) <- y$genes$ProbeName; E <- avereps(E, ID = rownames(E))
  sym <- setNames(y$genes$GeneName, y$genes$ProbeName)
  list(E = E, map = sym[!duplicated(names(sym))], source = "Agilent FE, normexp + quantile")
}

affy <- function(files) {
  suppressPackageStartupMessages(library(oligo))
  pd <- oligo:::cleanPlatformName(affyio::read.celfile.header(files[1])$cdfName)
  if (!requireNamespace(pd, quietly = TRUE)) BiocManager::install(pd, update = FALSE, ask = FALSE)
  raw_ <- read.celfiles(files, pkgname = pd, verbose = FALSE)
  st <- is(raw_, "GeneFeatureSet") || is(raw_, "ExonFeatureSet")
  E <- exprs(if (st) rma(raw_, target = "core") else rma(raw_))
  map <- gpl_map("GPL11533")
  if (is.null(map)) stop("no probe-to-gene annotation for GPL11533")
  list(E = E, map = map, source = paste0("CEL, oligo RMA (", pd, ")"))
}

illumina <- function(files) {  # one GenomeStudio table per array: PROBE_ID, SYMBOL, <array>.AVG_Signal, <array>.Detection Pval, ...
  tabs <- lapply(files, function(f) {
    d <- fread(f, sep = "\t", quote = "\"", fill = TRUE, colClasses = "character")
    sig <- grep("AVG_Signal$", names(d), value = TRUE)[1]; det <- grep("Detection", names(d), value = TRUE)[1]
    if (is.na(sig) || is.na(det)) stop("no AVG_Signal / Detection column in ", basename(f))
    data.table(PROBE_ID = d$PROBE_ID, SYMBOL = d$SYMBOL, S = as.numeric(d[[sig]]), P = as.numeric(d[[det]]))
  })
  ids <- Reduce(intersect, lapply(tabs, function(d) d$PROBE_ID))
  E <- sapply(tabs, function(d) d$S[match(ids, d$PROBE_ID)]); P <- sapply(tabs, function(d) d$P[match(ids, d$PROBE_ID)])
  rownames(E) <- rownames(P) <- ids; colnames(E) <- colnames(P) <- basename(files)
  ok <- rowSums(is.na(E) | is.na(P)) == 0; E <- E[ok, , drop = FALSE]; P <- P[ok, , drop = FALSE]
  x <- new("EListRaw", list(E = E, other = list(Detection = P), genes = data.frame(ProbeID = rownames(E))))
  y <- neqc(x, detection.p = "Detection")  # no control probes: background from the detection p-values (limma nec)
  sym <- setNames(tabs[[1]]$SYMBOL, tabs[[1]]$PROBE_ID)
  E <- y$E; rownames(E) <- rownames(x$E)
  list(E = E, map = sym[!duplicated(names(sym))], source = "Illumina probe tables, neqc (background from detection p-values) + quantile")
}

do_record <- function(rec) {
  s_all <- A[Record == rec]; kind <- s_all$Kind[1]; cells <- unique(s_all$Cell_id)
  if (resume && all(file.exists(file.path(out, cells, "report.rds"))))
    return(lapply(cells, function(cid) readRDS(file.path(out, cid, "report.rds"))))
  tryCatch({
    d <- file.path(raw, rec); dir.create(d, showWarnings = FALSE, recursive = TRUE)
    fs <- unique(s_all$File); dest <- file.path(d, fs)
    got_f <- mapply(function(f, p) fetch(ae_url(rec, f), p), fs, dest)
    if (!all(got_f)) stop(sum(!got_f), " of ", length(fs), " files could not be downloaded, e.g. ", fs[!got_f][1])
    got <- switch(kind, agilent = agilent(dest), affy = affy(dest), illumina = illumina(dest))
    cn <- if (is.null(colnames(got$E))) rep(NA_character_, ncol(got$E)) else basename(colnames(got$E))
    smp <- s_all$Sample[match(cn, s_all$File)]  # columns named by file (CEL, Illumina) ...
    if (anyNA(smp)) smp <- s_all$Sample[match(basename(dest), s_all$File)]  # ... or in file order (read.maimages drops the extension)
    colnames(got$E) <- smp
    E_all <- collapse(got$E, got$map)
    lapply(cells, function(cid) {
      s <- s_all[Cell_id == cid]
      E <- E_all[, s$Sample, drop = FALSE]
      dc <- file.path(out, cid); dir.create(dc, showWarnings = FALSE, recursive = TRUE)
      fwrite(data.table(gene = rownames(E), E), file.path(dc, "values.tsv.gz"), sep = "\t")
      fwrite(data.table(Sample = s$Sample, Group = s$Group, GSM = "", GEO_char = s$Char), file.path(dc, "samples.tsv"), sep = "\t")
      n <- paste0(sum(s$Group == "control"), "v", sum(s$Group == "case"))
      row <- data.frame(Cell_id = cid, Genes = nrow(E), Example_IDs = paste(head(rownames(E), 3), collapse = ";"), N_data = n,
                        Expected = s$Expected[1], Source = got$source, Platform = PLATFORM[[kind]],
                        Range = paste(round(range(E, na.rm = TRUE), 1), collapse = "-"),
                        Status = if (n == s$Expected[1]) "ready-values" else paste0("n differs (", n, ")"), Note = s$Note[1])
      saveRDS(row, file.path(dc, "report.rds")); row
    })
  }, error = function(e) lapply(cells, function(cid) data.frame(Cell_id = cid, Genes = NA, Example_IDs = "", N_data = "",
       Expected = s_all[Cell_id == cid]$Expected[1], Source = "", Platform = PLATFORM[[kind]], Range = "",
       Status = paste("ERROR", conditionMessage(e)), Note = s_all[Cell_id == cid]$Note[1])))
}

res <- lapply(unique(A$Record), function(r) { x <- do_record(r); for (y in x) message(y$Cell_id, "  ", y$Status, "  ", y$Source); x })
R <- rbindlist(unlist(res, recursive = FALSE), fill = TRUE)
tab <- file.path(here, "C4g_cells.tsv")
if (file.exists(tab)) {  # keep the rows of C4g_arrayexpress.py
  O <- fread(tab, colClasses = "character")
  R <- rbindlist(list(O[!Cell_id %in% R$Cell_id], R[, lapply(.SD, as.character)]), fill = TRUE)
}
fwrite(R, tab, sep = "\t")
cat("\nWritten:", tab, "\n"); print(R[, .(Cell_id, Genes, N_data, Expected, Status)])
