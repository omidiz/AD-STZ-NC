#!/bin/bash
# Stage 2 of the human arm (S2_criteria.md): one driver for all Kaggle notebooks of this stage (KAGGLE_STEPS.md).
# The notebook's second cell sets ROLE (and PART or SHARD):
#   ROLE=s2a  PART=epmc_smoking | epmc_ad | epmc_sud | other | georel     search completion, 5 notebooks at the same time
#   ROLE=h0   SHARD=0..NSHARDS-1 (NSHARDS=4 by default)                    H0 re-run, one shard of the GEO series per notebook
#   ROLE=h0e                                                               ArrayExpress re-run (H0e), 1 notebook
#   ROLE=s2b  SHARD=0..NSHARDS-1                                           Screen 2 sample audit, one shard per notebook
# Order and waiting: h0 and h0e wait until the S2a merge is pushed; s2b waits until H0c and Screen 1 are pushed. So all notebooks can be
# started at once (or in groups, as Kaggle allows); a notebook that starts early waits (checks GitHub every 2 minutes).
# Merging: the LAST notebook of a group to finish merges the parts of its group (it first pushes a CLAIM file, so only one merges).
#   s2a parts -> S2a merge;  h0 parts -> H0 merge;  H0 merge + h0e -> H0c and Screen 1 (by whichever finishes last);  s2b parts -> S2b merge.
# Every step pushes its outputs at once. A notebook that stopped can be run again with the same ROLE and PART / SHARD.
# Parallel work inside a notebook: WORKERS network requests at a time (default 8; rate-limited per host, NCBI 3/s per IP, 10/s with
# the NCBI_API_KEY secret) and 4 processes for the classification of the merged samples. No expression values are opened.
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
S=analysis/human/stage2; H=analysis/human; P=$S/parts
BRANCH=${BRANCH:-claude/optimistic-wright-0ydy29}
export NSHARDS=${NSHARDS:-4} WORKERS=${WORKERS:-8} CPUS=${CPUS:-4} S2_CACHE=/kaggle/temp/s2_cache
mkdir -p "$S2_CACHE" "$S/logs"
git config user.name "Hossein Omidi"; git config user.email "343078013+omidiz@users.noreply.github.com"
step() { echo; echo "=== $(date -u '+%Y-%m-%d %H:%M UTC') $1"; }
pull() { git pull -q --rebase --autostash origin "$BRANCH" 2>/dev/null || { git rebase --abort 2>/dev/null; return 1; }; }

push() {  # push <message> <paths...>: commit the paths (added or deleted) and push
  local msg=$1; shift
  for p in "$@"; do git add -A -- "$p" 2>/dev/null; done
  git diff --cached --quiet && { echo "nothing to push"; return 0; }
  git commit -qm "$msg"
  for i in 1 2 3 4 5 6 7 8 9 10; do
    pull && git push -q origin "HEAD:$BRANCH" && { echo "pushed: $msg"; return 0; }
    sleep $((RANDOM % 20 + 10 * i))
  done
  echo "PUSH FAILED: $msg"; return 1
}

claim() {  # claim <file>: 0 if this notebook created the claim file first (so it does the merge), 1 if another one did
  local f=$1
  for t in 1 2 3 4 5 6; do
    pull || { sleep 10; continue; }
    [ -e "$f" ] && return 1
    mkdir -p "$(dirname "$f")"; echo "${ROLE:-} ${PART:-}${SHARD:-} $(date -u)" > "$f"
    git add "$f"; git commit -qm "Human stage 2 (Kaggle): claim $(basename "$(dirname "$f")") merge"
    git push -q origin "HEAD:$BRANCH" && return 0
    git reset -q --hard HEAD~1; sleep $((RANDOM % 10 + 3))
  done
  return 1
}

wait_for() {  # wait_for <file>: wait until another notebook has pushed the file
  local f=$1 n=0 max=$(( ${WAIT_HOURS:-11} * 30 ))
  until pull && [ -e "$f" ]; do
    [ $n -eq 0 ] && echo "waiting for $f (checked every 2 minutes)"
    n=$((n + 1)); [ $n -gt $max ] && { echo "gave up waiting for $f"; exit 1; }
    sleep 120
  done
  echo "found $f"
}

have_all() {  # have_all <dir> <names...>: all part files present (after a pull)
  local d=$1; shift; pull
  for x in "$@"; do [ -e "$d/$x" ] || return 1; done
}

run() {  # run <log name> <command...>: run it and keep the last 300 lines of its log in the repository
  local name=$1; shift
  "$@" > "/kaggle/working/$name.log" 2>&1; local rc=$?
  grep -v '^  ' "/kaggle/working/$name.log" | tail -40
  tail -n 300 "/kaggle/working/$name.log" > "$S/logs/$name.log"
  [ $rc -eq 0 ] || echo "STEP FAILED ($name, exit $rc): see $S/logs/$name.log"
  return $rc
}

shard_names() { for i in $(seq 0 $((NSHARDS - 1))); do echo "part_${i}of${NSHARDS}.json.gz"; done; }

final() {  # H0c and Screen 1, once the H0 merge and H0e are both pushed
  pull
  [ -e $P/H0/DONE ] && [ -e $P/H0e/DONE ] || { echo "H0c waits for the other half (H0 merge or H0e)"; return 0; }
  claim $P/final/CLAIM || { echo "H0c is done by another notebook"; return 0; }
  step "H0c (cohorts, independence groups, gate, disposition) and Screen 1 rules"
  run H0c python3 -I $H/H0c_feasibility_matrix.py || { push "Human stage 2 (Kaggle): H0c failed (log)" $S/logs/H0c.log; exit 1; }
  run S2_screen1 python3 -I $S/S2_screen1.py || { push "Human stage 2 (Kaggle): Screen 1 failed (log)" $S/logs/S2_screen1.log; exit 1; }
  date -u > $P/final/DONE
  push "Human stage 2 (Kaggle): H0c re-run and Screen 1 decisions" \
    $H/H0c_cohorts.tsv $H/H0c_matrix.tsv $H/H0c_disposition.tsv $H/H0c_platforms.tsv $H/H0c_series_info.tsv \
    $S/S2_screen1.tsv $S/S2_screen1_summary.txt $S/logs/H0c.log $S/logs/S2_screen1.log $P/final/DONE
}

S2A_PARTS="epmc_smoking epmc_ad epmc_sud other georel"
case "${ROLE:-}" in
  s2a)
    : "${PART:?set PART to one of: $S2A_PARTS}"
    step "S2a search completion, part $PART"
    S2A_PART=$PART run "S2a_$PART" python3 -I $S/S2a_search_completion.py
    push "Human stage 2 (Kaggle): S2a part $PART" $P/S2a/$PART.json $S/logs/S2a_$PART.log
    if have_all $P/S2a $(for x in $S2A_PARTS; do echo $x.json; done) && claim $P/S2a/CLAIM; then
      step "S2a merge and prefilter"
      S2A_PART=merge run S2a_merge python3 -I $S/S2a_search_completion.py || { push "Human stage 2 (Kaggle): S2a merge failed (log)" $S/logs/S2a_merge.log; exit 1; }
      date -u > $P/S2a/DONE; git rm -q $P/S2a/*.json
      push "Human stage 2 (Kaggle): S2a search completion merged (Europe PMC, Expression Atlas, OmicsDI, NGDC, CNGBdb, GEO SuperSeries, rodent hand-over)" \
        $S/S2a_search_log.tsv $S/S2a_records.tsv $S/S2_extra_accessions.tsv $S/logs/S2a_merge.log $P/S2a
    else echo "S2a merge: other parts still running (the last one merges)"; fi ;;
  h0)
    : "${SHARD:?set SHARD=0..$((NSHARDS - 1))}"
    wait_for $P/S2a/DONE
    step "H0 shard $SHARD of $NSHARDS"
    H0_MODE=shard run "H0_shard$SHARD" python3 -I $H/H0_feasibility.py
    push "Human stage 2 (Kaggle): H0 shard $SHARD of $NSHARDS" $P/H0/part_${SHARD}of${NSHARDS}.json.gz $S/logs/H0_shard$SHARD.log
    if have_all $P/H0 $(shard_names) && claim $P/H0/CLAIM; then
      step "H0 merge (classification on $CPUS processes)"
      H0_MODE=merge run H0_merge python3 -I $H/H0_feasibility.py || { push "Human stage 2 (Kaggle): H0 merge failed (log)" $S/logs/H0_merge.log; exit 1; }
      date -u > $P/H0/DONE; git rm -q $P/H0/part_*.json.gz
      push "Human stage 2 (Kaggle): H0 re-run merged (S2a accessions; value-text, title and cell-type fixes)" \
        $H/H0_streams.tsv $H/H0_series.tsv.gz $H/H0_samples.tsv.gz $H/H0_cells.tsv.gz $H/H0_fields.tsv.gz $H/H0_gate_smoking.tsv $H/H0_gate_AD.tsv \
        $H/H0_summary.txt $S/logs/H0_merge.log $P/H0
      final
    else echo "H0 merge: other shards still running (the last one merges)"; fi ;;
  h0e)
    wait_for $P/S2a/DONE
    step "H0e (ArrayExpress) with the S2a accessions"
    run H0e python3 -I $H/H0e_arrayexpress.py || { push "Human stage 2 (Kaggle): H0e failed (log)" $S/logs/H0e.log; exit 1; }
    mkdir -p $P/H0e; date -u > $P/H0e/DONE
    push "Human stage 2 (Kaggle): H0e re-run with the S2a accessions" $H/H0e_studies.tsv $H/H0e_gate_smoking.tsv $H/H0e_gate_AD.tsv $S/logs/H0e.log $P/H0e/DONE
    pull; final ;;
  s2b)
    : "${SHARD:?set SHARD=0..$((NSHARDS - 1))}"
    wait_for $P/final/DONE
    step "S2b Screen 2 sample audit, shard $SHARD of $NSHARDS"
    S2B_MODE=shard run "S2b_shard$SHARD" python3 -I $S/S2b_sample_audit.py
    push "Human stage 2 (Kaggle): S2b shard $SHARD of $NSHARDS" $P/S2b/part_${SHARD}of${NSHARDS}.json.gz $S/logs/S2b_shard$SHARD.log
    if have_all $P/S2b $(shard_names) && claim $P/S2b/CLAIM; then
      step "S2b merge: cohort table and donor overlap"
      S2B_MODE=merge run S2b_merge python3 -I $S/S2b_sample_audit.py || { push "Human stage 2 (Kaggle): S2b merge failed (log)" $S/logs/S2b_merge.log; exit 1; }
      date -u > $P/S2b/DONE; git rm -q $P/S2b/part_*.json.gz
      push "Human stage 2 (Kaggle): S2b Screen 2 sample audit merged (sample sheets, file lists, donor overlap)" \
        $S/S2b_samples.tsv.gz $S/S2b_cohorts.tsv $S/S2b_files.tsv $S/S2b_overlap.tsv $S/S2b_summary.txt $S/logs/S2b_merge.log $P/S2b
    else echo "S2b merge: other shards still running (the last one merges)"; fi ;;
  *) echo "set ROLE=s2a, h0, h0e or s2b (see KAGGLE_STEPS.md)"; exit 1 ;;
esac
rm -rf $H/__pycache__ $S/__pycache__
