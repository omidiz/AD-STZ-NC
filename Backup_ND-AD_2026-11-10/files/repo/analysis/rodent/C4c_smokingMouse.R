# C4c (R part) - PMID:39574597 (smokingMouse, frontal cortex): raw gene counts from the Bioconductor ExperimentHub data of the
# smokingMouse package, in the C4a cell layout (~/ndad_data/cells/<cell>/counts.tsv.gz + samples.tsv).
#   cell 1 (primary)   adult female brain, nicotine experiment: Experimental v Control
#   cell 2 (secondary) adult female brain, smoking experiment:  Experimental v Control
# All deposited samples are used (the authors' QC kept fewer adult brains; Screen 3 note); pregnancy goes to GEO_char so
# that C5 can use it as a covariate. Blood and pup samples are not used.
# Needs: R with ExperimentHub and SummarizedExperiment (see the Kaggle install cell).
# Run from the repository root:  Rscript analysis/rodent/C4c_smokingMouse.R
suppressPackageStartupMessages({ library(ExperimentHub); library(SummarizedExperiment) })
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
out <- path.expand("~/ndad_data/cells")

eh <- ExperimentHub(cache = path.expand("~/ndad_data/raw/ExperimentHub"))
q <- query(eh, "smokingMouse")
cat("smokingMouse records:\n"); print(data.frame(id = names(q), title = q$title))
pick <- names(q)[grepl("^rse_gene", q$title) & !grepl("unfilt", q$title, ignore.case = TRUE)][1]
rse <- q[[pick]]
cd <- as.data.frame(colData(rse))
cat("\ncolData columns:", paste(colnames(cd), collapse = ", "), "\n")
col <- function(pat) colnames(cd)[grepl(pat, colnames(cd), ignore.case = TRUE)][1]
v <- function(pat) tolower(as.character(cd[[col(pat)]]))
brain <- grepl("brain", v("^tissue$")); adult <- grepl("adult", v("^age$"))
expt <- v("^expt$"); grp <- v("^group$")
cat("\nadult brain samples by experiment and group:\n"); print(table(expt[brain & adult], grp[brain & adult]))

rows <- list()
for (k in 1:2) {
  e <- c("nic", "smo")[k]
  keep <- brain & adult & grepl(e, expt)
  X <- as.matrix(assay(rse, "counts")[, keep])
  colnames(X) <- if (!is.null(colnames(rse))) colnames(rse)[keep] else as.character(cd[[col("^sample_id$")]])[keep]
  g <- ifelse(grepl("exper|treat|nic|smo", grp[keep]), "case", "control")
  preg <- if (!is.na(col("^pregnan"))) as.character(cd[[col("^pregnan")]])[keep] else rep("", sum(keep))
  sex <- if (!is.na(col("^sex$"))) as.character(cd[[col("^sex$")]])[keep] else rep("F", sum(keep))
  cid <- paste0("PMID_39574597__c", k)
  d <- file.path(out, cid); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write.table(data.frame(gene = rownames(X), X, check.names = FALSE), gzfile(file.path(d, "counts.tsv.gz")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(Sample = colnames(X), Group = g, GSM = "", GEO_char = paste0("Sex: ", sex, " || pregnancy: ", preg)),
              file.path(d, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  rows[[k]] <- data.frame(Cell_id = cid, Genes = nrow(X), Example_IDs = paste(head(rownames(X), 3), collapse = ";"),
                          N_data = paste0(sum(g == "control"), "v", sum(g == "case")), Kind = "counts",
                          Lib_median = round(median(colSums(X))), Status = "ready")
}
R <- do.call(rbind, rows)
f <- file.path(here, "C4c_cells.tsv")
if (file.exists(f)) { O <- read.delim(f, colClasses = "character"); R <- rbind(O[!O$Cell_id %in% R$Cell_id, names(R)], R) }
write.table(R, f, sep = "\t", quote = FALSE, row.names = FALSE)
print(R)
