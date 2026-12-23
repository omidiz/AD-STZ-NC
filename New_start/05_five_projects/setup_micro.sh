#!/bin/bash
# R for the microarray part (2026-12-13): limma, AnnotationDbi, ggplot2 and the annotation packages of the three platforms
# (mta10transcriptcluster.db: GPL20775; mogene20sttranscriptcluster.db: GPL16570; mgu74av2.db: GPL81), in /kaggle/temp/renv_micro.
set -u
T=/kaggle/temp
[ -x $T/bin/micromamba ] || (cd $T && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
PK='c("limma", "AnnotationDbi", "ggplot2", "mta10transcriptcluster.db", "mogene20sttranscriptcluster.db", "mgu74av2.db")'
for i in 1 2; do
  $T/renv_micro/bin/Rscript -e "quit(status = !all(sapply($PK, requireNamespace, quietly = TRUE)))" 2>/dev/null && break
  timeout 2400 $T/bin/micromamba create -y -q -p $T/renv_micro -c conda-forge -c bioconda r-base bioconductor-limma \
    bioconductor-annotationdbi r-ggplot2 bioconductor-mta10transcriptcluster.db bioconductor-mogene20sttranscriptcluster.db \
    bioconductor-mgu74av2.db > $T/renv_micro_install_$i.log 2>&1; echo "install try $i exit $?"
done
$T/renv_micro/bin/Rscript -e "for (p in $PK) cat(p, as.character(packageVersion(p)), '| '); cat(R.version.string, '\n')"
