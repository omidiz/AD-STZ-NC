#!/bin/bash
# P3 software environment (Kaggle): micromamba with R and Bioconductor from conda-forge and bioconda. The exact package list is
# written to stage3/env/ (protocol 12: versions are fixed at SAP lock). Usage: source p3_env.sh  (sets P3_R and P3_ENV)
set -u
MM=${MM:-/kaggle/temp/mm}; export MAMBA_ROOT_PREFIX=$MM/root; P3_ENV=$MAMBA_ROOT_PREFIX/envs/p3
if [ ! -x "$P3_ENV/bin/Rscript" ]; then
  mkdir -p "$MM" && curl -sL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$MM" bin/micromamba
  "$MM/bin/micromamba" create -y -q -n p3 -c conda-forge -c bioconda r-base=4.4 r-data.table r-r.utils r-biocmanager r-readxl \
    bioconductor-limma bioconductor-edger bioconductor-oligo bioconductor-affyio bioconductor-geoquery bioconductor-org.hs.eg.db \
    bioconductor-tximport salmon=1.10 >/dev/null || { echo "ENV FAILED"; return 1; }
fi
P3_R="$P3_ENV/bin/Rscript"; export P3_R P3_ENV
"$MM/bin/micromamba" env export -n p3 --explicit > "${P3_ENV_LOG:-/kaggle/temp/p3_env_explicit.txt}" 2>/dev/null
"$P3_R" -e 'cat(R.version.string, "\n"); for (p in c("limma","edgeR","oligo","GEOquery","tximport")) cat(p, as.character(packageVersion(p)), "\n")'
