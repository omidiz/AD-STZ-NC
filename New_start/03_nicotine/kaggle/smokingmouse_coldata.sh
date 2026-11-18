#!/bin/bash
# smokingMouse (PRJNA1175674): the sample table (colData) of the authors' Bioconductor data package, for the pregnancy status of the
# adult females (not in the SRA metadata). R from conda-forge; the package and its ExperimentHub data from Bioconductor.
# Output: New_start/03_nicotine/results/qc/smokingmouse_coldata.tsv (all columns of the gene-level object's colData).
set -u
T=/kaggle/temp; OUT="$(cd "$(dirname "$0")/.." && pwd)/results/qc/smokingmouse_coldata.tsv"
[ -x $T/bin/micromamba ] || (cd $T && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
[ -x $T/renv/bin/Rscript ] || timeout 2400 $T/bin/micromamba create -y -q -p $T/renv -c conda-forge -c bioconda r-base=4.3 r-biocmanager \
  bioconductor-experimenthub bioconductor-summarizedexperiment > $T/renv_install.log 2>&1
timeout 2400 $T/renv/bin/Rscript -e '
  options(timeout = 1200)
  if (!requireNamespace("smokingMouse", quietly = TRUE)) BiocManager::install("smokingMouse", ask = FALSE, update = FALSE)
  suppressPackageStartupMessages({library(ExperimentHub); library(SummarizedExperiment)})
  eh <- ExperimentHub(); q <- query(eh, "smokingMouse"); print(q$title)
  id <- names(q)[grepl("rse_gene", q$title)][1]; rse <- eh[[id]]
  cd <- as.data.frame(colData(rse)); cd$colname <- colnames(rse)
  keep <- vapply(cd, function(x) is.atomic(x) && !is.matrix(x), logical(1)); cd <- cd[, keep]
  write.table(cd, "'"$OUT"'", sep = "\t", quote = FALSE, row.names = FALSE)
  cat("columns:", paste(colnames(cd), collapse = ", "), "\n")'
ls -la "$OUT" 2>/dev/null || echo "smokingMouse colData not written (see the log)"
