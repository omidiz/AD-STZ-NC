#!/bin/bash
# Stage 2 of the human arm (S2_criteria.md): one driver for the Kaggle notebooks of this stage.
# The notebook's second cell sets ROLE:
#   !ROLE=search     bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh   # S2a search completion            (about 2-3 h)
#   !ROLE=reclassify bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh   # H0 + H0e + H0c + Screen 1 rules   (about 3-6 h)
#   !ROLE=audit      bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh   # S2b Screen 2 sample audit         (about 1-3 h)
# Run the three roles one after the other (each needs the outputs the previous one pushed). Each step pushes its outputs at once,
# so a step that finished is never lost. No expression values are opened in this stage.
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
S=analysis/human/stage2; H=analysis/human
BRANCH=${BRANCH:-claude/optimistic-wright-0ydy29}
export S2_CACHE=/kaggle/temp/s2_cache; mkdir -p "$S2_CACHE" "$S/logs"
git config user.name "Hossein Omidi"; git config user.email "343078013+omidiz@users.noreply.github.com"
step() { echo; echo "=== $(date -u '+%Y-%m-%d %H:%M UTC') $1"; }

push() {  # push <message> <paths...>
  local msg=$1; shift
  if [ -n "${NOPUSH:-}" ]; then
    for p in "$@"; do [ -e "$p" ] && mkdir -p "/kaggle/working/outputs/$(dirname "$p")" && cp -r "$p" "/kaggle/working/outputs/$(dirname "$p")/"; done
    echo "NOPUSH: outputs copied to /kaggle/working/outputs"; return 0
  fi
  for p in "$@"; do [ -e "$p" ] && git add "$p"; done
  git diff --cached --quiet && { echo "nothing to push"; return 0; }
  git commit -qm "$msg"
  for i in 1 2 3 4 5 6 7 8; do
    git pull -q --rebase --autostash origin "$BRANCH" && git push -q origin "HEAD:$BRANCH" && { echo "pushed: $msg"; return 0; }
    git rebase --abort 2>/dev/null; sleep $((RANDOM % 20 + 10 * i))
  done
  echo "push failed: $msg"; return 1
}

run() {  # run <log name> <command...>: run, keep the last 300 lines of the log in the repository
  local name=$1; shift
  "$@" 2>&1 | tee "/kaggle/working/$name.log" | grep -v '^  ' | tail -40
  tail -n 300 "/kaggle/working/$name.log" > "$S/logs/$name.log"
}

case "${ROLE:-}" in
  search)
    step "S2a search completion"
    run S2a python3 -I $S/S2a_search_completion.py
    push "Human stage 2 (Kaggle): S2a search completion (Europe PMC, Expression Atlas, OmicsDI, NGDC, CNGBdb, GEO SuperSeries, rodent hand-over)" \
      $S/S2a_search_log.tsv $S/S2a_records.tsv $S/S2_extra_accessions.tsv $S/logs/S2a.log ;;
  reclassify)
    step "H0 (GEO; with the S2a accessions and the value-text fixes)"
    run H0 python3 -I $H/H0_feasibility.py
    push "Human stage 2 (Kaggle): H0 re-run with the S2a accessions" \
      $H/H0_streams.tsv $H/H0_series.tsv.gz $H/H0_samples.tsv.gz $H/H0_cells.tsv.gz $H/H0_fields.tsv.gz $H/H0_gate_smoking.tsv $H/H0_gate_AD.tsv \
      $H/H0_summary.txt $S/logs/H0.log
    step "H0e (ArrayExpress; with the S2a accessions)"
    run H0e python3 -I $H/H0e_arrayexpress.py
    push "Human stage 2 (Kaggle): H0e re-run with the S2a accessions" $H/H0e_studies.tsv $H/H0e_gate_smoking.tsv $H/H0e_gate_AD.tsv $S/logs/H0e.log
    step "H0c (cohorts, independence groups, gate, disposition)"
    run H0c python3 -I $H/H0c_feasibility_matrix.py
    step "Screen 1 rules"
    run S2_screen1 python3 -I $S/S2_screen1.py
    push "Human stage 2 (Kaggle): H0c re-run and Screen 1 decisions" \
      $H/H0c_cohorts.tsv $H/H0c_matrix.tsv $H/H0c_disposition.tsv $H/H0c_platforms.tsv $H/H0c_series_info.tsv \
      $S/S2_screen1.tsv $S/S2_screen1_summary.txt $S/logs/H0c.log $S/logs/S2_screen1.log ;;
  audit)
    step "S2b Screen 2 sample audit"
    run S2b python3 -I $S/S2b_sample_audit.py
    push "Human stage 2 (Kaggle): S2b Screen 2 sample audit (sample sheets, file lists, donor overlap)" \
      $S/S2b_samples.tsv.gz $S/S2b_cohorts.tsv $S/S2b_files.tsv $S/S2b_overlap.tsv $S/S2b_summary.txt $S/logs/S2b.log ;;
  *) echo "set ROLE=search, reclassify or audit"; exit 1 ;;
esac
rm -rf $H/__pycache__ $S/__pycache__
