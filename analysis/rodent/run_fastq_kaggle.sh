#!/bin/bash
# FASTQ stage for a Kaggle "Save & Run All (Commit)" run (up to 12 h): salmon quantification of the samples in F1_fastq_runs.tsv;
# every finished sample is pushed to analysis/rodent/fastq/samples/ at once, so the next run goes on where this one stopped
# (F2_fastq_quant.py). Cells are assembled from the samples by 'F2 --assemble' (main pipeline).
# Started by run_pipeline_kaggle.sh when analysis/rodent/NEXT_RUN says 'fastq <priorities> <shard>'; PRIORITY, SHARD and HOURS can
# also be set directly, e.g. a second notebook: !SHARD=1/5 bash /kaggle/temp/AD-STZ-NC/analysis/rodent/run_fastq_kaggle.sh
# Parallel notebooks take different shards of the same split (SHARD=0/5 ... 4/5): each writes only its own samples, QC table and logs.
# Helper notebooks (2026-11-15) run beside a round that is already running: HELPER=i/n next to SHARD=i/n takes share i from the
# back, never the samples that notebook i can still reach (F2_fastq_quant.py, HELPER). Start no new SHARD notebooks while helpers run.
set -u
cd "$(dirname "$0")/../.."
LOG=/kaggle/working/logs; mkdir -p "$LOG"
PY=$(command -v python)
step() { echo; echo "=== $(date '+%H:%M') $1"; }
P="${PRIORITY:-1,2,3}"; SH="${SHARD:-}"; HL="${HELPER:-}"; TAG="p${P//,/}${SH:+_s${SH/\//of}}${HL:+_h${HL/\//of}}"

step "setup (salmon, aria2, sra-tools)"
printf 'connect-timeout = 30\nspeed-limit = 1000\nspeed-time = 120\n' > ~/.curlrc  # a stalled download must not hold the run
if [ ! -x /kaggle/temp/fenv/bin/salmon ]; then
  [ -x /kaggle/temp/bin/micromamba ] || (mkdir -p /kaggle/temp && cd /kaggle/temp && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
  timeout 1800 /kaggle/temp/bin/micromamba create -y -q -p /kaggle/temp/fenv -c conda-forge -c bioconda salmon=1.10.3 aria2 sra-tools > "$LOG/fastq_install_$TAG.log" 2>&1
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

step "F2 salmon quantification (priority $P${SH:+, shard $SH}, ${HOURS:-10.5} h budget)"
if [ -n "$SALMON" ]; then
  SALMON=$SALMON PATH=/kaggle/temp/fenv/bin:$PATH $PY analysis/rodent/F2_fastq_quant.py --priority "$P" --shard "$SH" --helper "$HL" --hours "${HOURS:-10.5}" \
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
