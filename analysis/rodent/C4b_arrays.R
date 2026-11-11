# C4b - microarray cells (C2a plans 'GEO CEL' and 'series matrix'): gene-level log2 values per analysis cell, in the
# C4a layout (~/ndad_data/cells/<cell>/values.tsv.gz + samples.tsv). Protocol 8: Affymetrix with RMA; Illumina with neqc
# (only when non-normalised data are deposited); two-colour arrays apart (C3 'special').
#   Affymetrix CEL  -> oligo::rma (ST / Clariom arrays: transcript-cluster 'core' level); all samples of a record used in
#                      any of its cells are normalised together.
#   Agilent single-colour Feature Extraction files -> limma normexp background (offset 16) + quantile, gProcessed signal.
#   anything else (CodeLink, Illumina without raw data, failures) -> the GEO series matrix (submitter-processed values,
#                      put on log2 if needed); the source is written to the cell report.
# Probes -> genes: GEO platform annotation (GPL .annot or family SOFT, 'Gene symbol' or gene_assignment); for a gene with
# several probes the probe with the highest mean in the cell is kept (MaxMean).
#
# Run from the repository root (R with limma, oligo, data.table; pd.* packages are installed on demand):
#   Rscript analysis/rodent/C4b_arrays.R [--resume] [--record GSE...]
# Output: analysis/rodent/C4b_cells.tsv (commit it).
suppressPackageStartupMessages({ library(limma); library(data.table); library(parallel) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
targs <- commandArgs(trailingOnly = TRUE)
resume <- "--resume" %in% targs
only <- if ("--record" %in% targs) targs[which(targs == "--record") + 1] else ""
raw <- path.expand("~/ndad_data/raw"); out <- path.expand("~/ndad_data/cells")
tmp <- file.path(path.expand("~/ndad_data"), "tmp_arrays"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

K <- fread(file.path(here, "C3_check.tsv"), colClasses = "character")
S <- fread(file.path(here, "C3_samples.tsv"), colClasses = "character")
P <- fread(file.path(here, "C2a_file_plan.tsv"), colClasses = "character")
G <- fread(file.path(here, "../../search/screen2/geo_samples.tsv.gz"), colClasses = "character", select = c("GSM", "char", "platform"))
G <- G[!duplicated(G$GSM)]
K <- K[Status == "OK" & Record %in% P[Plan %in% c("GEO CEL", "series matrix")]$Record]
if (only != "") K <- K[Record == only]

ftp <- function(id, kind) {  # GEO FTP folder: GSE10908 -> GSE10nnn, GPL81 -> GPLnnn (three digits or fewer)
  n <- sub("^[A-Z]+", "", id)
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/%s/%snnn/%s/", kind, if (nchar(n) <= 3) sub("[0-9]+$", "", id) else substr(id, 1, nchar(id) - 3), id)
}
fetch <- function(url, dest) {
  if (!file.exists(dest) || file.size(dest) == 0) for (i in 1:5) {
    if (system2("curl", c("-sS", "-L", "-f", "--retry", "5", "-o", shQuote(dest), shQuote(url))) == 0) break
    Sys.sleep(5 * i)
  }
  file.exists(dest) && file.size(dest) > 0
}

gpl_map <- function(gpl) {  # probe ID -> gene label (symbol, else Entrez ID or nucleotide accession; C7 maps these to symbols)
  dir.create(file.path(raw, "GPL"), showWarnings = FALSE)
  for (src in c("annot", "soft")) {
    # only the platform table is read: the family SOFT file can hold every sample of the platform (GBs), so the download is
    # streamed and stopped at '!platform_table_end' (the platform section comes first)
    f <- file.path(raw, "GPL", paste0(gpl, "_", src, "_table.tsv"))
    url <- paste0(ftp(gpl, "platforms"), src, "/", if (src == "annot") paste0(gpl, ".annot.gz") else paste0(gpl, "_family.soft.gz"))
    if (!file.exists(f) || file.size(f) == 0)
      system(sprintf("curl -sS -L -f --retry 3 %s 2>/dev/null | gzip -dc 2>/dev/null | awk '/^!platform_table_begin/{t=1;next} /^!platform_table_end/{exit} t' > %s",
                     shQuote(url), shQuote(f)))
    if (!file.exists(f) || file.size(f) == 0) next
    tab <- fread(f, sep = "\t", quote = "", fill = TRUE, colClasses = "character")
    nm <- names(tab); pick <- function(pat) grep(pat, nm, ignore.case = TRUE, value = TRUE)[1]
    first_acc <- function(x) sub("^\\s*([A-Z]{1,2}_?[0-9]+(\\.[0-9]+)?).*$", "\\1", x)
    sym <- if (!is.na(c <- pick("^(gene symbol|gene_symbol|symbol|ilmn_gene|genename|gene_name|orf)$"))) tab[[c]]
      else if (!is.na(c <- pick("^entrez_gene_id$|^entrez_id$|^gene_id$|^geneid$|^entrez$"))) tab[[c]]
      else if (!is.na(c <- pick("^gene_assignment$"))) trimws(sapply(strsplit(tab[[c]], "//"), `[`, 2))
      else if (!is.na(c <- pick("^mrna_assignment$"))) first_acc(tab[[c]])
      else if (!is.na(c <- pick("^mirna_id$|^mirna$"))) tab[[c]]
      else if (!is.na(c <- pick("^(gb_acc|gb_list|refseq|accession)$"))) first_acc(sub("[,; ].*", "", tab[[c]]))
      else if (mean(grepl("^[0-9]+_(at|st)$", tab$ID)) > 0.8) sub("_(at|st)$", "", tab$ID)  # Entrez-based custom CDF
      else if (mean(grepl("[A-Za-z]", tab$ID) & !grepl("^[0-9]+$", tab$ID)) > 0.8 && mean(grepl("_at$|^ILMN_|^A_[0-9]+_P", tab$ID)) < 0.1) tab$ID
      else next  # the IDs themselves are gene symbols (e.g. ORF-only tables); probe IDs (Affymetrix, Illumina, Agilent) never are.
      # (the earlier test looked at the first 50 IDs only: Agilent tables start with control spots, so GPL15690 probe IDs passed as genes)
    sym <- trimws(sub("///.*", "", sym))
    ok <- !is.na(sym) & sym != "" & sym != "---"
    return(setNames(sym[ok], tab$ID[ok]))
  }
  NULL
}

collapse <- function(E, map) {  # probes -> genes (MaxMean)
  g <- map[rownames(E)]; E <- E[!is.na(g), , drop = FALSE]; g <- g[!is.na(g)]
  o <- order(g, -rowMeans(E)); E <- E[o, , drop = FALSE]; g <- g[o]
  E <- E[!duplicated(g), , drop = FALSE]; rownames(E) <- g[!duplicated(g)]; E
}

series_matrix <- function(acc, gsms) {  # submitter-processed values: one block per platform file
  fs <- list.files(file.path(raw, acc), pattern = "_series_matrix\\.txt\\.gz$", full.names = TRUE)
  blocks <- list()
  for (f in fs) {
    L <- readLines(gzfile(f), n = 400)
    b <- grep("^!series_matrix_table_begin", L)
    hdr <- scan(text = L[b + 1], what = "", sep = "\t", quiet = TRUE)
    keep <- intersect(gsms, hdr)
    if (!length(keep)) next
    X <- fread(f, skip = b, select = c(hdr[1], keep), colClasses = list(character = hdr[1]), fill = TRUE)
    X <- X[!grepl("^!", X[[1]])]
    m <- as.matrix(X[, -1]); rownames(m) <- X[[1]]; storage.mode(m) <- "double"
    m <- m[rowSums(is.na(m)) < ncol(m), , drop = FALSE]
    if (!nrow(m)) next  # matrix without values (raw data only in the CEL files)
    if (max(m, na.rm = TRUE) > 100) m <- log2(pmax(m, 0) + 1)  # not yet on log scale
    gpl <- regmatches(basename(f), regexpr("GPL[0-9]+", basename(f)))
    if (!length(gpl)) gpl <- G[GSM == keep[1]]$platform
    blocks[[length(blocks) + 1]] <- list(E = m, gpl = gpl, source = "series matrix (submitter-processed)")
  }
  if (!length(blocks)) stop("no values for these samples in the series matrix")
  blocks
}

affy <- function(files) {
  suppressPackageStartupMessages(library(oligo))
  hdr <- affyio::read.celfile.header(files[1])
  pd <- oligo:::cleanPlatformName(hdr$cdfName)
  if (!requireNamespace(pd, quietly = TRUE)) BiocManager::install(pd, update = FALSE, ask = FALSE)
  raw_ <- read.celfiles(files, pkgname = pd, verbose = FALSE)
  st <- is(raw_, "GeneFeatureSet") || is(raw_, "ExonFeatureSet")  # gene / exon ST, Clariom, MTA: core transcript clusters
  eset <- if (st) rma(raw_, target = "core") else rma(raw_)
  E <- exprs(eset); colnames(E) <- sub("^(GSM\\d+).*", "\\1", basename(files))
  list(E = E, source = paste0("CEL, oligo RMA (", pd, ")"))
}

agilent <- function(files) {
  x <- read.maimages(files, source = "agilent", green.only = TRUE, verbose = FALSE)
  y <- normalizeBetweenArrays(backgroundCorrect(x, method = "normexp", offset = 16), method = "quantile")
  if (!is.null(y$genes$ControlType)) y <- y[y$genes$ControlType == 0, ]  # control spots out
  E <- y$E; rownames(E) <- y$genes$ProbeName; E <- avereps(E, ID = rownames(E))
  colnames(E) <- sub("^(GSM\\d+).*", "\\1", basename(files))
  sym <- setNames(y$genes$GeneName, y$genes$ProbeName)
  list(E = E, source = "Agilent FE, normexp + quantile", map = sym[!duplicated(names(sym))])
}

do_record <- function(rec) {
  acc <- sub(":.*", "", rec)
  cells <- K[Record == rec]
  ss <- S[Record == rec & GSM != "" & Group %in% c("control", "case")]
  rows <- list()
  if (resume && all(file.exists(file.path(out, paste0(gsub(":", "_", rec), "__c", cells$Cell), "values.tsv.gz"))))
    return(lapply(cells$Cell, function(k) readRDS(file.path(out, paste0(gsub(":", "_", rec), "__c", k), "report.rds"))))
  r <- tryCatch({
    gsms <- unique(ss$GSM)
    tarf <- list.files(file.path(raw, acc), pattern = "_RAW\\.tar$", full.names = TRUE)
    got <- NULL
    if (length(tarf)) {
      members <- untar(tarf[1], list = TRUE)
      want <- members[sub("^(GSM\\d+).*", "\\1", basename(members)) %in% gsms]
      cel <- want[grepl("\\.cel(\\.gz)?$", want, ignore.case = TRUE)]
      txt <- want[grepl("\\.txt(\\.gz)?$", want, ignore.case = TRUE)]
      d <- file.path(tmp, acc); dir.create(d, showWarnings = FALSE)
      if (length(cel)) {
        untar(tarf[1], files = cel, exdir = d)
        got <- tryCatch(affy(file.path(d, cel)), error = function(e) { message(rec, " RMA failed: ", conditionMessage(e)); NULL })
      } else if (length(txt)) {
        untar(tarf[1], files = txt, exdir = d)
        first <- readLines(gzfile(file.path(d, txt[1])), n = 15)
        if (any(grepl("^FEATURES|^TYPE\\t", first)))
          got <- tryCatch(agilent(file.path(d, txt)), error = function(e) { message(rec, " Agilent failed: ", conditionMessage(e)); NULL })
      }
      unlink(d, recursive = TRUE)
    }
    blocks <- if (is.null(got)) series_matrix(acc, gsms) else list(got)
    lapply(cells$Cell, function(k) {
      cid <- paste0(gsub(":", "_", rec), "__c", k)
      s <- ss[Cell == k]
      got <- blocks[[which.max(sapply(blocks, function(b) sum(s$GSM %in% colnames(b$E))))]]  # the platform of this cell
      gpl <- if (!is.null(got$gpl)) got$gpl else G[GSM == s$GSM[1]]$platform
      # the gene names inside Agilent files are used unless most of them are probe names (custom designs, e.g. GPL25663):
      # then the GEO platform table is used (audit of the 2026-11-11 run: GSE242902 mapped no gene)
      own <- !is.null(got$map) && mean(grepl("^A_[0-9]+_P|^CUST_|^ILMN_", got$map)) < 0.5
      map <- if (own) got$map else gpl_map(sub(";.*", "", gpl))
      if (is.null(map)) stop("no probe-to-gene annotation for ", gpl)
      s <- s[GSM %in% colnames(got$E)]
      E <- collapse(got$E[, s$GSM, drop = FALSE], map)
      d <- file.path(out, cid); dir.create(d, showWarnings = FALSE, recursive = TRUE)
      fwrite(data.table(gene = rownames(E), E), file.path(d, "values.tsv.gz"), sep = "\t")
      fwrite(data.table(Sample = s$GSM, Group = s$Group, GSM = s$GSM, GEO_char = G$char[match(s$GSM, G$GSM)]), file.path(d, "samples.tsv"), sep = "\t")
      n <- paste0(sum(s$Group == "control"), "v", sum(s$Group == "case"))
      row <- data.frame(Cell_id = cid, Genes = nrow(E), Example_IDs = paste(head(rownames(E), 3), collapse = ";"), N_data = n,
                        Expected = cells[Cell == k]$Expected, Source = got$source, Platform = gpl,
                        Range = paste(round(range(E, na.rm = TRUE), 1), collapse = "-"),
                        Status = if (n == cells[Cell == k]$Expected) "ready-values" else paste0("n differs (", n, ")"))
      saveRDS(row, file.path(d, "report.rds")); row
    })
  }, error = function(e) lapply(cells$Cell, function(k) data.frame(Cell_id = paste0(gsub(":", "_", rec), "__c", k), Genes = NA,
       Example_IDs = "", N_data = "", Expected = cells[Cell == k]$Expected, Source = "", Platform = "", Range = "",
       Status = paste("ERROR", conditionMessage(e)))))
  r
}

recs <- unique(K$Record)
# pd.* annotation packages for the Affymetrix records, installed once before the parallel run
pds <- unique(unlist(lapply(recs, function(rec) {
  tarf <- list.files(file.path(raw, sub(":.*", "", rec)), pattern = "_RAW\\.tar$", full.names = TRUE)
  if (!length(tarf)) return(NULL)
  cel <- grep("\\.cel(\\.gz)?$", untar(tarf[1], list = TRUE), ignore.case = TRUE, value = TRUE)
  if (!length(cel)) return(NULL)
  d <- file.path(tmp, "hdr"); dir.create(d, showWarnings = FALSE); untar(tarf[1], files = cel[1], exdir = d)
  on.exit(unlink(d, recursive = TRUE))
  tryCatch(oligo:::cleanPlatformName(affyio::read.celfile.header(file.path(d, cel[1]))$cdfName), error = function(e) NULL)
})))
need <- pds[!sapply(pds, requireNamespace, quietly = TRUE)]
cat("pd packages:", paste(pds, collapse = ", "), "| to install:", paste(need, collapse = ", "), "\n")
if (length(need)) BiocManager::install(need, update = FALSE, ask = FALSE)
cores <- max(1, min(detectCores(), 4))
cat(length(recs), "array records,", nrow(K), "cells;", cores, "cores\n")
res <- mclapply(recs, function(r) { x <- do_record(r); for (y in x) message(y$Cell_id, "  ", y$Status, "  ", y$Source); x },
                mc.cores = cores, mc.preschedule = FALSE)
R <- rbindlist(unlist(res, recursive = FALSE), fill = TRUE)
fwrite(R, file.path(here, "C4b_cells.tsv"), sep = "\t")
cat("\nWritten:", file.path(here, "C4b_cells.tsv"), "\n"); print(table(sub(" .*", "", R$Status))); print(table(R$Source))
