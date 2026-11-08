#!/bin/bash
# FASTQ stage for a Kaggle "Save & Run All (Commit)" run (up to 12 h): salmon quantification of the cells in F1_fastq_runs.tsv,
# one cell after another, gene counts pushed to analysis/rodent/fastq/ as soon as a cell is finished (F2_fastq_quant.py).
# Started by run_pipeline_kaggle.sh when analysis/rodent/NEXT_RUN says 'fastq <priority>'; PRIORITY and HOURS can also be set directly.
set -u
cd "$(dirname "$0")/../.."
LOG=/kaggle/working/logs; mkdir -p "$LOG"
PY=$(command -v python)
step() { echo; echo "=== $(date '+%H:%M') $1"; }

step "setup (salmon, aria2, sra-tools)"
if [ ! -x /kaggle/temp/fenv/bin/salmon ]; then
  [ -x /kaggle/temp/bin/micromamba ] || (mkdir -p /kaggle/temp && cd /kaggle/temp && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
  /kaggle/temp/bin/micromamba create -y -q -p /kaggle/temp/fenv -c conda-forge -c bioconda salmon=1.10.3 aria2 sra-tools > "$LOG/fastq_install.log" 2>&1
fi
/kaggle/temp/fenv/bin/salmon --version; /kaggle/temp/fenv/bin/aria2c --version | head -1
df -h /kaggle/temp | tail -1

step "F2 salmon quantification (priority ${PRIORITY:-1}, ${HOURS:-10} h budget)"
PATH=/kaggle/temp/fenv/bin:$PATH $PY analysis/rodent/F2_fastq_quant.py --priority "${PRIORITY:-1}" --hours "${HOURS:-10}" > "$LOG/f2.log" 2>&1
tail -30 "$LOG/f2.log"

step "push log"
mkdir -p analysis/rodent/logs
tail -n 300 "$LOG/f2.log" > analysis/rodent/logs/f2.log; [ -f "$LOG/fastq_install.log" ] && tail -n 100 "$LOG/fastq_install.log" > analysis/rodent/logs/fastq_install.log
for f in analysis/rodent/logs analysis/rodent/fastq analysis/rodent/C4d_fastq_cells.tsv analysis/rodent/F2_fastq_qc.tsv; do
  [ -e "$f" ] && git add "$f"  # one by one: a missing path must not stop the others (git add is all-or-nothing)
done
git commit -qm "FASTQ stage run (Kaggle commit): salmon gene counts and log" && git pull -q --rebase origin protocol-nd-ad-v1 && \
  git push -q origin protocol-nd-ad-v1 && git log --oneline -1
step "done"
