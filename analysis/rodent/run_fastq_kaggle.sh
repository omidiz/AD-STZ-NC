#!/bin/bash
# FASTQ stage for a Kaggle "Save & Run All (Commit)" run (up to 12 h): salmon quantification of the cells in F1_fastq_runs.tsv,
# one cell after another, gene counts pushed to analysis/rodent/fastq/ as soon as a cell is finished (F2_fastq_quant.py).
# Started by run_pipeline_kaggle.sh when analysis/rodent/NEXT_RUN says 'fastq <priority>'; PRIORITY, SHARD and HOURS can also be set
# directly, e.g. a second notebook: !PRIORITY=2 bash /kaggle/temp/AD-STZ-NC/analysis/rodent/run_fastq_kaggle.sh
# Parallel notebooks must take different priorities or shards (SHARD=0/2, 1/2): each writes only its own cells, QC table and logs.
set -u
cd "$(dirname "$0")/../.."
LOG=/kaggle/working/logs; mkdir -p "$LOG"
PY=$(command -v python)
step() { echo; echo "=== $(date '+%H:%M') $1"; }
P="${PRIORITY:-1}"; SH="${SHARD:-}"; TAG="p${P//,/}${SH:+_s${SH/\//of}}"

step "setup (salmon, aria2, sra-tools)"
if [ ! -x /kaggle/temp/fenv/bin/salmon ]; then
  [ -x /kaggle/temp/bin/micromamba ] || (mkdir -p /kaggle/temp && cd /kaggle/temp && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
  /kaggle/temp/bin/micromamba create -y -q -p /kaggle/temp/fenv -c conda-forge -c bioconda salmon=1.10.3 aria2 sra-tools > "$LOG/fastq_install_$TAG.log" 2>&1
fi
# the bioconda salmon 1.10.3 crashed here (segmentation fault, 2026-11-08 run): the official release binary is tried first
if [ ! -x /kaggle/temp/salmon_bin/bin/salmon ]; then
  mkdir -p /kaggle/temp/salmon_bin && curl -sSL --retry 5 \
    https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz | tar -xz -C /kaggle/temp/salmon_bin --strip-components=1
fi
SALMON=""
for s_ in /kaggle/temp/salmon_bin/bin/salmon /kaggle/temp/fenv/bin/salmon; do
  if [ -x "$s_" ] && "$s_" --version > /dev/null 2>&1; then SALMON=$s_; break; fi
done
echo "salmon: ${SALMON:-NONE WORKS}"; [ -n "$SALMON" ] && "$SALMON" --version
/kaggle/temp/fenv/bin/aria2c --version | head -1
df -h /kaggle/temp | tail -1

step "F2 salmon quantification (priority $P${SH:+, shard $SH}, ${HOURS:-10} h budget)"
if [ -n "$SALMON" ]; then
  SALMON=$SALMON PATH=/kaggle/temp/fenv/bin:$PATH $PY analysis/rodent/F2_fastq_quant.py --priority "$P" --shard "$SH" --hours "${HOURS:-10}" \
    > "$LOG/f2_$TAG.log" 2>&1
else
  echo "no working salmon binary: FASTQ stage skipped" > "$LOG/f2_$TAG.log"
fi
tail -30 "$LOG/f2_$TAG.log"

step "push log"
mkdir -p analysis/rodent/logs
tail -n 300 "$LOG/f2_$TAG.log" > analysis/rodent/logs/f2_$TAG.log
[ -f "$LOG/fastq_install_$TAG.log" ] && tail -n 100 "$LOG/fastq_install_$TAG.log" > analysis/rodent/logs/fastq_install_$TAG.log
for f in analysis/rodent/logs/f2_$TAG.log analysis/rodent/logs/fastq_install_$TAG.log analysis/rodent/fastq; do
  [ -e "$f" ] && git add "$f"  # one by one: a missing path must not stop the others (git add is all-or-nothing)
done
git commit -qm "FASTQ stage run ($TAG, Kaggle commit): salmon gene counts and log"
for i in 1 2 3 4 5 6 7 8; do  # parallel notebooks: retry with a random wait
  git pull -q --rebase origin protocol-nd-ad-v1 && git push -q origin protocol-nd-ad-v1 && break
  git rebase --abort 2>/dev/null; sleep $((RANDOM % 20 + 10 * i))
done
git log --oneline -1
step "done"
