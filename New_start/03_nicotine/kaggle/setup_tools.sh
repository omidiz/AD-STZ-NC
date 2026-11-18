#!/bin/bash
# Tools for the nicotine processing stage, installed in /kaggle/temp (outside the Output).
#   STAR 2.7.11b and salmon 1.10.0: the official release binaries (the bioconda salmon crashed on Kaggle on 2026-11-08)
#   fastp, featureCounts (subread), aria2, pigz: bioconda / conda-forge through micromamba
set -u
T=/kaggle/temp; mkdir -p $T/tools/bin
try() { local n=$1 t=$2 i; shift 2; for i in $(seq 1 "$n"); do timeout "$t" "$@" && return 0; echo "attempt $i failed: $1"; sleep 15; done; return 1; }

if [ ! -x $T/tools/bin/STAR ]; then
  try 3 600 bash -c "cd $T && curl -sSL -o star.zip https://github.com/alexdobin/STAR/releases/download/2.7.11b/STAR_2.7.11b.zip && \
    unzip -q -o star.zip && cp STAR_2.7.11b/Linux_x86_64_static/STAR $T/tools/bin/ && chmod +x $T/tools/bin/STAR"
fi
if [ ! -x $T/tools/salmon/bin/salmon ]; then
  mkdir -p $T/tools/salmon
  try 3 600 bash -c "curl -sSL https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz | \
    tar -xz -C $T/tools/salmon --strip-components=1"
  ln -sf $T/tools/salmon/bin/salmon $T/tools/bin/salmon
fi
if [ ! -x $T/tenv/bin/featureCounts ]; then
  [ -x $T/bin/micromamba ] || try 3 300 bash -c "cd $T && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba"
  try 3 1800 $T/bin/micromamba create -y -q -p $T/tenv -c conda-forge -c bioconda fastp subread aria2 pigz
fi
export PATH=$T/tools/bin:$T/tenv/bin:$PATH
for t in STAR salmon fastp featureCounts aria2c pigz; do
  printf '%-14s ' "$t"; command -v $t > /dev/null && ($t --version 2>&1 || $t -v 2>&1) | head -1 || echo MISSING
done
nproc; free -g | head -2; df -h /kaggle/temp /kaggle/working | tail -2
