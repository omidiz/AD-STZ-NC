#!/bin/bash
# Nicotine side, processing stage (new start, 2026-11-18): one driver for every Kaggle notebook of this stage.
# The notebook's second cell sets ROLE (and SHARD for the counting notebooks), e.g.
#   !ROLE=index_star bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh
#   !ROLE=index_salmon bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh
#   !ROLE=quant SHARD=0 bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh        (SHARD = 0 ... 18)
#   !ROLE=quant SHARD=0 RUNS=New_start/06_AD_two_projects/runs_new.tsv bash .../run.sh      (stage 6, two AD projects: SHARD = 0 ... 23)
#   !ROLE=qc bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh
#   !ROLE=reversal bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh  (PRJNA873087 plan, New_start/04_PRJNA873087_reversal)
# Roles:
#   index_star    STAR genome index of GRCm39 (Ensembl 112), sparse suffix array so that it fits the 30 GB of a notebook;
#                 written to /kaggle/working/star_index (the notebook's Output, added as Input to the counting notebooks)
#   index_salmon  salmon index of the Ensembl 112 transcriptome with the genome as decoy (selective alignment);
#                 written to /kaggle/working/salmon_index
#   quant         the samples of one shard (runs.tsv): download (MD5 checked) -> fastp -> salmon and STAR -> featureCounts;
#                 every finished sample is pushed at once to New_start/03_nicotine/results/samples/<run>/ (a rerun goes on)
#   qc            all finished samples -> count tables per comparison (featureCounts and salmon) + quality-control report
# Every tool runs on the 4 CPU cores of the notebook. Results are pushed to the branch New only.
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
K=New_start/03_nicotine/kaggle
LOG=/kaggle/working/logs; mkdir -p "$LOG"
export THREADS=4 BRANCH=New
step() { echo; echo "=== $(date '+%H:%M') $1"; }
printf 'connect-timeout = 30\nspeed-limit = 1000\nspeed-time = 180\nretry = 5\n' > ~/.curlrc   # a stalled download must not hold the run

push() {  # push <message> <paths...>: commit the paths and push to the branch New (retries: 19 notebooks push to one branch)
  local msg=$1; shift
  if [ -n "${NOPUSH:-}" ]; then   # no GitHub token: keep the outputs in the notebook's Output (/kaggle/working/outputs) instead
    for p in "$@"; do [ -e "$p" ] && mkdir -p "/kaggle/working/outputs/$(dirname "$p")" && cp -r "$p" "/kaggle/working/outputs/$(dirname "$p")/"; done
    echo "NOPUSH: outputs copied to /kaggle/working/outputs"; return 0
  fi
  for p in "$@"; do [ -e "$p" ] && git add "$p"; done
  git diff --cached --quiet && return 0
  git commit -qm "$msg"
  for i in 1 2 3 4 5 6 7 8 9 10; do
    git pull -q --rebase origin "$BRANCH" && git push -q origin "$BRANCH" && return 0
    git rebase --abort 2>/dev/null; sleep $((RANDOM % 30 + 10 * i))
  done
  echo "push failed: $msg"; return 1
}
export -f push

case "${ROLE:-}" in
  index_star|index_salmon|quant)
    step "tools"; bash $K/setup_tools.sh 2>&1 | tee "$LOG/tools_${ROLE}${SHARD:+_$SHARD}.log" | tail -8 ;;
esac

case "${ROLE:-}" in
  index_star)
    step "STAR index"; bash $K/build_star_index.sh 2>&1 | tee "$LOG/index_star.log" | tail -25
    mkdir -p New_start/03_nicotine/results/logs; tail -n 200 "$LOG/index_star.log" > New_start/03_nicotine/results/logs/index_star.log
    cp /kaggle/working/star_index/genes.tsv.gz New_start/03_nicotine/results/genes.tsv.gz 2>/dev/null
    push "Nicotine stage (Kaggle): STAR index of GRCm39 / Ensembl 112 built; gene table" \
      New_start/03_nicotine/results/logs/index_star.log New_start/03_nicotine/results/genes.tsv.gz ;;
  index_salmon)
    step "salmon index"; bash $K/build_salmon_index.sh 2>&1 | tee "$LOG/index_salmon.log" | tail -25
    mkdir -p New_start/03_nicotine/results/logs; tail -n 200 "$LOG/index_salmon.log" > New_start/03_nicotine/results/logs/index_salmon.log
    cp /kaggle/working/salmon_index/tx2gene.tsv.gz New_start/03_nicotine/results/tx2gene.tsv.gz 2>/dev/null
    push "Nicotine stage (Kaggle): salmon index (Ensembl 112 transcriptome, genome decoys) built; transcript-to-gene table" \
      New_start/03_nicotine/results/logs/index_salmon.log New_start/03_nicotine/results/tx2gene.tsv.gz ;;
  quant)
    step "counting, shard ${SHARD:?set SHARD (0..18; stage 6: 0..23)}"
    PATH=/kaggle/temp/tools/bin:/kaggle/temp/tenv/bin:$PATH python $K/quantify.py --shard "$SHARD" --round "${ROUND:-1}" --hours "${HOURS:-11.2}" --runs "${RUNS:-$K/runs.tsv}" 2>&1 | tee "$LOG/quant_$SHARD.log" | tail -40
    mkdir -p New_start/03_nicotine/results/logs; case "${RUNS:-}" in *05_five_projects*) TAG=five_ ;; *06_AD_two_projects*) TAG=ad6_ ;; *) TAG= ;; esac
    L=quant_${TAG}${SHARD}${ROUND:+_round$ROUND}.log; tail -n 400 "$LOG/quant_$SHARD.log" > New_start/03_nicotine/results/logs/$L
    push "Nicotine stage (Kaggle): counting log of shard $SHARD${ROUND:+, round $ROUND}" New_start/03_nicotine/results/logs/$L ;;
  qc)
    step "count tables and quality control"; pip install -q scikit-learn > /dev/null 2>&1
    python $K/assemble_qc.py 2>&1 | tee "$LOG/qc.log" | tail -60
    step "smokingMouse pregnancy (R, Bioconductor)"; bash $K/smokingmouse_coldata.sh 2>&1 | tee "$LOG/smokingmouse.log" | tail -8
    python $K/assemble_qc.py --report-only 2>&1 | tail -5
    mkdir -p New_start/03_nicotine/results/logs; cp "$LOG/qc.log" "$LOG/smokingmouse.log" New_start/03_nicotine/results/logs/ 2>/dev/null
    push "Nicotine stage (Kaggle): count tables per comparison and quality-control report" \
      New_start/03_nicotine/results/counts New_start/03_nicotine/results/qc New_start/03_nicotine/results/logs ;;
  de)
    step "R (DESeq2, edgeR, limma)"; bash New_start/03_nicotine/de/setup_r.sh 2>&1 | tee "$LOG/de_setup.log" | tail -4
    step "differential expression: DESeq2 and limma-voom on both count tables"
    /kaggle/temp/renv_de/bin/Rscript New_start/03_nicotine/de/run_de.R 2>&1 | tee "$LOG/de.log" | tail -70
    step "DEG report"; pip install -q openpyxl > /dev/null 2>&1
    python New_start/03_nicotine/de/summarize_de.py 2>&1 | tee "$LOG/de_report.log" | tail -40
    mkdir -p New_start/03_nicotine/de/results/logs; cp "$LOG"/de*.log New_start/03_nicotine/de/results/logs/ 2>/dev/null
    push "Nicotine stage (Kaggle): differential expression (DESeq2, limma-voom; STAR and salmon counts) and DEG report" \
      New_start/03_nicotine/de/results ;;
  reversal)   # PRJNA873087: disease, nicotine and reversal genes (New_start/04_PRJNA873087_reversal; plan of 2026-11-28)
    R4=New_start/04_PRJNA873087_reversal
    step "R (DESeq2, apeglm, fgsea, msigdbr)"; bash $R4/setup_r.sh 2>&1 | tee "$LOG/rev_setup.log" | tail -4
    step "models, lists, reversal, interaction, pathways"
    /kaggle/temp/renv_rev/bin/Rscript $R4/run_reversal.R 2>&1 | tee "$LOG/reversal.log" | tail -60
    step "STRING network"; python $R4/string_network.py 2>&1 | tee "$LOG/string.log" | tail -10
    mkdir -p $R4/results/logs; cp "$LOG"/rev_setup.log "$LOG"/reversal.log "$LOG"/string.log /kaggle/temp/renv_rev_install_*.log $R4/results/logs/ 2>/dev/null
    push "PRJNA873087 (Kaggle): disease, nicotine and reversal genes, interaction, pathways, STRING network" $R4/results ;;
  five)   # five-project stage (supervisor's instructions of 2026-12-01, revised 2026-12-13): RNA-seq count tables and DESeq2,
          # microarray series (limma), one Excel file, one PCA file
    F5=New_start/05_five_projects
    rm -rf $F5/results $F5/work   # rebuilt from scratch (removed projects must not stay in the outputs)
    step "R (DESeq2, edgeR, ggplot2)"; bash New_start/04_PRJNA873087_reversal/setup_r.sh 2>&1 | tee "$LOG/five_setup.log" | tail -4
    step "R for the microarrays (limma, annotation packages)"; bash $F5/setup_micro.sh 2>&1 | tee "$LOG/five_setup_micro.log" | tail -4
    step "count and sample tables"; python $F5/assemble_five.py 2>&1 | tee "$LOG/five_assemble.log"
    step "microarray series matrices (GEO)"; python $F5/prep_micro.py 2>&1 | tee "$LOG/five_prep_micro.log"
    step "DESeq2 and PCA"; /kaggle/temp/renv_rev/bin/Rscript $F5/run_five.R 2>&1 | tee "$LOG/five_de.log" | tail -20
    step "microarrays: limma and PCA"; /kaggle/temp/renv_micro/bin/Rscript $F5/micro.R 2>&1 | tee "$LOG/five_micro.log" | tail -20
    step "Excel and PCA file"; pip install -q openpyxl pypdf > /dev/null 2>&1; python $F5/make_excel.py 2>&1 | tee "$LOG/five_excel.log" | tail -5
    python -c "
import pypdf; w = pypdf.PdfWriter()
for f in ('$F5/results/PCA_five_projects.pdf', '$F5/results/PCA_microarray.pdf'):
    for p in pypdf.PdfReader(f).pages: w.add_page(p)
w.write('$F5/results/PCA_all.pdf'); print('PCA pages:', len(w.pages))"
    mkdir -p $F5/results/logs; cp "$LOG"/five_*.log $F5/results/logs/ 2>/dev/null
    push "Five-project stage (Kaggle, revision of 2026-12-13): RNA-seq and microarray DEG, Excel file and PCA file" $F5/results $F5/work ;;
  *) echo "set ROLE to index_star, index_salmon, quant, qc, de, reversal or five"; exit 1 ;;
esac
step "done"
