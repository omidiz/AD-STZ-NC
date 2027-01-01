#!/bin/bash
# P3 software environment (Kaggle): micromamba with R and Bioconductor from conda-forge and bioconda. The exact package list is
# written to stage3/env/ (protocol 12: versions are fixed at SAP lock). Usage: source p3_env.sh  (sets P3_R and P3_ENV)
set -u
MM=${MM:-/kaggle/temp/mm}; export MAMBA_ROOT_PREFIX=$MM/root; P3_ENV=$MAMBA_ROOT_PREFIX/envs/p3
if [ ! -x "$P3_ENV/bin/Rscript" ]; then
  mkdir -p "$MM" && curl -sL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$MM" bin/micromamba
  "$MM/bin/micromamba" create -y -q -n p3 -c conda-forge -c bioconda r-base=4.4 r-data.table r-r.utils r-biocmanager r-readxl \
    bioconductor-limma bioconductor-edger bioconductor-oligo bioconductor-affy bioconductor-affyio bioconductor-geoquery bioconductor-org.hs.eg.db \
    bioconductor-tximport salmon=1.10 gcc_linux-64 gxx_linux-64 gfortran_linux-64 make >/dev/null || { echo "ENV FAILED"; return 1; }
  # the conda build of preprocessCore fails on Kaggle ("pthread_create() is 22", P3 pilot 2026-12-30): rebuild it without threads
  for k in 1 2; do  # build log kept next to the environment
    PATH="$P3_ENV/bin:$PATH" "$P3_ENV/bin/Rscript" -e 'BiocManager::install("preprocessCore", configure.args=c(preprocessCore="--disable-threading"), force=TRUE, update=FALSE, ask=FALSE, type="source")' > "$MM/preprocessCore_build_$k.log" 2>&1
    "$P3_ENV/bin/Rscript" -e 'x <- matrix(rexp(2e4), 1e3); invisible(preprocessCore::rma.background.correct(x))' >/dev/null 2>&1 && break
    echo "preprocessCore rebuild $k did not work: $(grep -iE "error|warning" "$MM/preprocessCore_build_$k.log" | head -3)"
  done
fi
P3_R="$P3_ENV/bin/Rscript"; export P3_R P3_ENV
"$MM/bin/micromamba" env export -n p3 --explicit > "${P3_ENV_LOG:-/kaggle/temp/p3_env_explicit.txt}" 2>/dev/null
"$P3_R" -e 'x <- matrix(rexp(2e4), 1e3); invisible(preprocessCore::rma.background.correct(x)); cat("preprocessCore without threads: ok\n")' || { echo "PREPROCESSCORE STILL THREADED"; return 1; }
"$P3_R" -e 'cat(R.version.string, "\n"); for (p in c("limma","edgeR","oligo","GEOquery","tximport")) cat(p, as.character(packageVersion(p)), "\n")'
