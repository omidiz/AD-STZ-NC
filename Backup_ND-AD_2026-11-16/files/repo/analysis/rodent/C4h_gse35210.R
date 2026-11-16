# C4h - GSE35210 (3xTg-AD v WT, hippocampus, female, 3 and 12 mo; added 2026-11-15): the one two-colour array record of the primary cells.
# Design: 9 Phalanx Mouse OneArray slides (GPL6845), GenePix files with Cy5 (633 nm) and Cy3 (543 nm); each slide holds two animals,
# with dye swaps, and animals are reused on several slides (technical replicates): WT 15, 16 (3 mo) and 24, 25 (12 mo); 3xTg 22, 23
# (3 mo) and 4, 7 (12 mo). The animal of each channel is written in the image file names inside each GenePix header; they are
# copied in extra_sources/GSE35210/GSE35210_channels.tsv and agree with the GEO sample records (checked 2026-11-15).
# Method (limma, separate channels): normexp background (offset 50), loess within slides, Aquantile between slides; log2 intensity of
# each channel = A +/- M/2; the channels of one animal are averaged, giving one value per animal (4 WT v 4 3xTg; the unit is the
# animal, protocol 4.3). C5 then uses limma-trend with age as covariate. Channel values of two-colour slides keep some slide effect:
# the cell is flagged TWOCOLOUR in its Source. Probes -> genes from the GEO platform table (GENE_SYMBOL); MaxMean per gene.
# Run after C4g, from the repository root:   Rscript analysis/rodent/C4h_gse35210.R
# Output: the row of GSE35210__c1 in analysis/rodent/C4g_cells.tsv (other rows kept).
suppressPackageStartupMessages({ library(limma); library(data.table) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
raw <- path.expand("~/ndad_data/raw/GSE35210"); out <- path.expand("~/ndad_data/cells/GSE35210__c1")
dir.create(raw, showWarnings = FALSE, recursive = TRUE)
cid <- "GSE35210__c1"
note <- "two-colour slides, separate channels; technical replicates averaged per animal; female; 3 and 12 mo (age covariate)"

row <- tryCatch({
  Ch <- fread(file.path(here, "extra_sources/GSE35210/GSE35210_channels.tsv"))
  tarf <- file.path(raw, "GSE35210_RAW.tar")
  gpr <- file.path(raw, paste0(Ch$GSM, ".gpr"))
  for (j in seq_along(gpr)) if (!file.exists(gpr[j])) {
    gz <- paste0(gpr[j], ".gz")
    if (!file.exists(gz) && file.exists(tarf)) untar(tarf, files = basename(gz), exdir = raw)
    if (!file.exists(gz)) {
      url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM862nnn/%s/suppl/%s.gpr.gz", Ch$GSM[j], Ch$GSM[j])
      for (i in 1:5) if (system2("curl", c("-sS", "-L", "-f", "--retry", "5", "-o", shQuote(gz), shQuote(url))) == 0) break
    }
    if (!file.exists(gz)) stop("GPR file missing: ", basename(gz))
    system2("gunzip", c("-kf", shQuote(gz)))
  }
  # read.maimages cannot read these files: every data line ends with an extra tab, so read.table takes the first column (Block) as
  # row names and stops on duplicates (test run of 2026-11-15). The files are read with fread: ATF line 2 gives the header length.
  rd <- lapply(gpr, function(f) {
    nh <- as.integer(strsplit(readLines(f, n = 2)[2], "\t")[[1]][1])
    d <- fread(f, skip = 2 + nh, sep = "\t", header = TRUE, fill = TRUE, quote = "\"",
               select = c("Block", "Column", "Row", "ID", "F633 Median", "F543 Median", "B633 Median", "B543 Median"))
    d[order(Block, Row, Column)]
  })
  if (length(unique(sapply(rd, nrow))) != 1 || !all(sapply(rd, function(d) identical(d$ID, rd[[1]]$ID)))) stop("GPR files differ in layout")
  m <- function(col) sapply(rd, function(d) as.numeric(d[[col]]))
  RG <- new("RGList", list(R = m("F633 Median"), G = m("F543 Median"), Rb = m("B633 Median"), Gb = m("B543 Median"),
                           genes = data.frame(ID = rd[[1]]$ID, stringsAsFactors = FALSE)))
  MA <- normalizeBetweenArrays(normalizeWithinArrays(backgroundCorrect(RG, method = "normexp", offset = 50), method = "loess"),
                               method = "Aquantile")
  E <- cbind(MA$A + MA$M / 2, MA$A - MA$M / 2)  # log2 Cy5 (R), log2 Cy3 (G)
  colnames(E) <- c(Ch$Cy5_label, Ch$Cy3_label); rownames(E) <- MA$genes$ID
  E <- t(avereps(t(E), ID = colnames(E)))  # one column per animal (technical replicates averaged)
  E <- avereps(E, ID = rownames(E))        # repeated spots of one probe
  # probe -> gene: GEO platform table of GPL6845 (family SOFT, platform section only)
  pt <- file.path(raw, "GPL6845_table.tsv")
  if (!file.exists(pt) || file.size(pt) == 0)
    system(sprintf("curl -sS -L -f --retry 3 %s | gzip -dc | awk '/^!platform_table_begin/{t=1;next} /^!platform_table_end/{exit} t' > %s",
                   shQuote("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6845/soft/GPL6845_family.soft.gz"), shQuote(pt)))
  P <- fread(pt, sep = "\t", quote = "", fill = TRUE, colClasses = "character")
  map <- setNames(trimws(P$GENE_SYMBOL), P$ID); map <- map[!is.na(map) & map != "" & map != "---"]
  g <- map[rownames(E)]; keep <- !is.na(g); E <- E[keep, , drop = FALSE]; g <- g[keep]
  o <- order(g, -rowMeans(E, na.rm = TRUE)); E <- E[o, , drop = FALSE]; g <- g[o]
  E <- E[!duplicated(g), , drop = FALSE]; rownames(E) <- g[!duplicated(g)]
  an <- colnames(E)
  grp <- ifelse(startsWith(an, "TG"), "case", "control")
  age <- sub(".*_(\\d+)M$", "\\1", an)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  fwrite(data.table(gene = rownames(E), E), file.path(out, "values.tsv.gz"), sep = "\t")
  fwrite(data.table(Sample = an, Group = grp, GSM = "", GEO_char = paste0("age: ", age, " months || Sex: female || slides: ",
         sapply(an, function(x) sum(c(Ch$Cy5_label, Ch$Cy3_label) == x)))), file.path(out, "samples.tsv"), sep = "\t")
  n <- paste0(sum(grp == "control"), "v", sum(grp == "case"))
  data.frame(Cell_id = cid, Genes = nrow(E), Example_IDs = paste(head(rownames(E), 3), collapse = ";"), N_data = n, Expected = "4v4",
             Source = "GenePix two-colour, normexp + loess + Aquantile, separate channels averaged per animal (TWOCOLOUR)",
             Platform = "GPL6845 (Phalanx Mouse OneArray)", Range = paste(round(range(E, na.rm = TRUE), 1), collapse = "-"),
             Status = if (n == "4v4") "ready-values" else paste0("n differs (", n, ")"), Note = note)
}, error = function(e) data.frame(Cell_id = cid, Genes = NA, Example_IDs = "", N_data = "", Expected = "4v4", Source = "",
                                   Platform = "GPL6845", Range = "", Status = paste("ERROR", conditionMessage(e)), Note = note))
message(row$Cell_id, "  ", row$Status, "  ", row$Genes, " genes")
tab <- file.path(here, "C4g_cells.tsv")
R <- as.data.table(lapply(row, as.character))
if (file.exists(tab)) R <- rbindlist(list(fread(tab, colClasses = "character")[Cell_id != cid], R), fill = TRUE)
fwrite(R, tab, sep = "\t")
