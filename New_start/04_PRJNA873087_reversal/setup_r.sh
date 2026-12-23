#!/bin/bash
# R for the PRJNA873087 reversal analysis: R 4.3 + DESeq2, apeglm, edgeR, fgsea, msigdbr 7.5.1 (gene sets included in the package),
# openxlsx, ggplot2 from conda-forge / bioconda (micromamba), in /kaggle/temp/renv_rev. Two tries of 40 min.
set -u
T=/kaggle/temp
[ -x $T/bin/micromamba ] || (cd $T && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
PK='c("DESeq2", "apeglm", "edgeR", "fgsea", "msigdbr", "openxlsx", "ggplot2", "BiocParallel")'
for i in 1 2; do
  $T/renv_rev/bin/Rscript -e "quit(status = !all(sapply($PK, requireNamespace, quietly = TRUE)))" 2>/dev/null && break
  timeout 2400 $T/bin/micromamba create -y -q -p $T/renv_rev -c conda-forge -c bioconda r-base=4.3 bioconductor-deseq2 \
    bioconductor-apeglm bioconductor-edger bioconductor-fgsea bioconductor-biocparallel r-msigdbr=7.5.1 r-openxlsx r-ggplot2 \
    > $T/renv_rev_install_$i.log 2>&1; echo "install try $i exit $?"
done
$T/renv_rev/bin/Rscript -e "for (p in $PK) cat(p, as.character(packageVersion(p)), '| '); cat(R.version.string, '\n')"
