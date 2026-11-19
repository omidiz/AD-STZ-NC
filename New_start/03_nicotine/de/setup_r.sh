#!/bin/bash
# R for the DEG stage: R 4.3 with DESeq2, edgeR, limma, BiocParallel from conda-forge / bioconda (micromamba), in /kaggle/temp/renv_de.
# Two tries of 40 min (an earlier run once failed to install DESeq2 in 15 min).
set -u
T=/kaggle/temp
[ -x $T/bin/micromamba ] || (cd $T && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
for i in 1 2; do
  $T/renv_de/bin/Rscript -e 'quit(status = !all(sapply(c("DESeq2", "edgeR", "limma", "BiocParallel"), requireNamespace, quietly = TRUE)))' 2>/dev/null && break
  timeout 2400 $T/bin/micromamba create -y -q -p $T/renv_de -c conda-forge -c bioconda r-base=4.3 bioconductor-deseq2 bioconductor-edger \
    bioconductor-limma bioconductor-biocparallel > $T/renv_de_install_$i.log 2>&1; echo "install try $i exit $?"
done
$T/renv_de/bin/Rscript -e 'suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(limma)}); cat("R", R.version.string, "| DESeq2", as.character(packageVersion("DESeq2")), "| edgeR", as.character(packageVersion("edgeR")), "| limma", as.character(packageVersion("limma")), "\n")'
