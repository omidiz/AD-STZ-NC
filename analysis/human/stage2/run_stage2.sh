#!/bin/bash
# Stage 2 of the human arm (S2_criteria.md): driver for the Kaggle notebooks of this stage (KAGGLE_STEPS.md, notebooks in kaggle/).
#
# Round 2 and later (file stage2/ROUND): ROLE=slot SLOT=0..9, any number of notebooks; a shared task queue (see round_queue).
# Round 2: H0 rebuild, H0e, H0c, Screen 1 and S2b. Round 3: the Screen 3 paper audit (S3_paper_audit.py).
# Round 4: as round 2, but H0e is also re-classified from saved records (no ArrayExpress downloads); S2b is read again.
# Round 1: 5 notebooks at the same time, ROLE=slot SLOT=0..4. Each slot runs all its steps one after the other:
#   1. S2a search completion, one part per slot (0 epmc_smoking, 1 epmc_ad, 2 epmc_sud, 3 other, 4 georel)
#   2. waits for the S2a merge, then H0 re-run shard SLOT of 4 (slots 0-3) or H0e, the ArrayExpress re-run (slot 4)
#   3. waits for H0c and Screen 1, then the Screen 2 sample audit (S2b) shard SLOT of 5
# Merging: the LAST notebook of a step to finish merges the parts of that step. It pushes a CLAIM file first, so only one notebook
# merges; a claim older than 3 hours without a DONE file is taken over. The H0 merge and H0e are followed by H0c and Screen 1,
# run by whichever of the two finishes last.
# Re-running a slot is safe: steps whose part (or the merged result) is already on GitHub are skipped.
# Single steps can also be run: ROLE=s2a PART=..., ROLE=h0 SHARD=..., ROLE=h0e, ROLE=s2b SHARD=...
# Parallel work inside a notebook: WORKERS network requests at a time (default 8; each host at its allowed rate) and CPUS processes
# (default 4) for the classification of the merged samples. No expression values are opened.
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
S=analysis/human/stage2; H=analysis/human
ROUND=$(cat $S/ROUND 2>/dev/null | tr -dc '0-9'); ROUND=${ROUND:-1}  # the round to run is set in the repository (file stage2/ROUND)
P=$S/parts; [ "$ROUND" -gt 1 ] && P=$S/parts/r$ROUND
BRANCH=${BRANCH:-claude/optimistic-wright-0ydy29}
H0_SHARDS=${H0_SHARDS:-4}; S2B_SHARDS=${S2B_SHARDS:-5}
S2A_PARTS="epmc_smoking epmc_ad epmc_sud other georel"
export WORKERS=${WORKERS:-8} CPUS=${CPUS:-4} PARALLEL=${PARALLEL:-5} S2_CACHE=${S2_CACHE:-/kaggle/temp/s2_cache}
mkdir -p "$S2_CACHE" "$S/logs" /kaggle/working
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

claim() {  # claim <dir>: 0 if this notebook wrote <dir>/CLAIM first (so it merges), 1 if another one did
  local d=$1 f=$1/CLAIM
  for t in 1 2 3 4 5 6; do
    pull || { sleep 10; continue; }
    [ -e "$d/DONE" ] && return 1
    if [ -e "$f" ]; then  # taken; a claim older than 3 hours without DONE belongs to a notebook that stopped
      [ $(( $(date +%s) - $(head -c 10 "$f" 2>/dev/null || echo 0) )) -lt 10800 ] 2>/dev/null && return 1
      echo "stale claim in $d: taking it over"
    fi
    mkdir -p "$d"; echo "$(date +%s) slot=${SLOT:-} role=${ROLE:-} $(date -u)" > "$f"
    git add "$f"; git commit -qm "Human stage 2 (Kaggle): claim $(basename "$d")"
    git push -q origin "HEAD:$BRANCH" && return 0
    git reset -q --mixed HEAD~1; rm -f "$f"; sleep $((RANDOM % 10 + 3))  # undo only the claim commit; keep other files
  done
  return 1
}

wait_for() {  # wait_for <file>: wait until another notebook has pushed the file
  local f=$1 n=0 max=$(( ${WAIT_HOURS:-11} * 30 ))
  until pull && [ -e "$f" ]; do
    [ $n -eq 0 ] && echo "waiting for $f (checked every 2 minutes)"
    n=$((n + 1)); [ $n -gt $max ] && { echo "gave up waiting for $f"; exit 1; }
    sleep "${POLL:-120}"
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
  [ $rc -eq 0 ] || { echo "STEP FAILED ($name, exit $rc): see $S/logs/$name.log"; push "Human stage 2 (Kaggle): $name failed (log)" "$S/logs/$name.log"; exit 1; }
}

shard_names() { for i in $(seq 0 $(($1 - 1))); do echo "part_${i}of${1}.json.gz"; done; }

do_s2a() {  # do_s2a <part>
  local part=$1; pull
  if [ -e $P/S2a/DONE ] || [ -e $P/S2a/$part.json ]; then echo "S2a part $part: already on GitHub"
  else
    step "S2a search completion, part $part"
    S2A_PART=$part run "S2a_$part" python3 -I $S/S2a_search_completion.py
    push "Human stage 2 (Kaggle): S2a part $part" $P/S2a/$part.json $S/logs/S2a_$part.log
  fi
  if [ ! -e $P/S2a/DONE ] && have_all $P/S2a $(for x in $S2A_PARTS; do echo $x.json; done) && claim $P/S2a; then
    step "S2a merge and prefilter"
    S2A_PART=merge run S2a_merge python3 -I $S/S2a_search_completion.py
    date -u > $P/S2a/DONE; git rm -q $P/S2a/*.json
    push "Human stage 2 (Kaggle): S2a search completion merged (Europe PMC, Expression Atlas, OmicsDI, NGDC, CNGBdb, GEO SuperSeries, rodent hand-over)" \
      $S/S2a_search_log.tsv $S/S2a_records.tsv $S/S2_extra_accessions.tsv $S/logs/S2a_merge.log $P/S2a
  fi
}

final() {  # H0c and Screen 1, once the H0 merge and H0e are both pushed
  pull
  [ -e $P/H0/DONE ] && [ -e $P/H0e/DONE ] || { echo "H0c and Screen 1 wait for the other half (H0 merge or H0e)"; return 0; }
  [ -e $P/final/DONE ] && return 0
  claim $P/final || { echo "H0c and Screen 1 are run by another notebook"; return 0; }
  step "H0c (cohorts, independence groups, gate, disposition) and Screen 1 rules"
  run H0c python3 -I $H/H0c_feasibility_matrix.py
  run S2_screen1 python3 -I $S/S2_screen1.py
  date -u > $P/final/DONE
  push "Human stage 2 (Kaggle): H0c re-run and Screen 1 decisions" \
    $H/H0c_cohorts.tsv $H/H0c_matrix.tsv $H/H0c_disposition.tsv $H/H0c_platforms.tsv $H/H0c_series_info.tsv \
    $S/S2_screen1.tsv $S/S2_screen1_summary.txt $S/logs/H0c.log $S/logs/S2_screen1.log $P/final
}

do_h0() {  # do_h0 <shard>
  local k=$1 N=$H0_SHARDS; wait_for $P/S2a/DONE
  if [ -e $P/H0/DONE ] || [ -e $P/H0/part_${k}of${N}.json.gz ]; then echo "H0 shard $k: already on GitHub"
  else
    step "H0 shard $k of $N"
    H0_MODE=shard NSHARDS=$N SHARD=$k run "H0_shard$k" python3 -I $H/H0_feasibility.py
    push "Human stage 2 (Kaggle): H0 shard $k of $N" $P/H0/part_${k}of${N}.json.gz $S/logs/H0_shard$k.log
  fi
  if [ ! -e $P/H0/DONE ] && have_all $P/H0 $(shard_names $N) && claim $P/H0; then
    step "H0 merge (classification on $CPUS processes)"
    H0_MODE=merge NSHARDS=$N run H0_merge python3 -I $H/H0_feasibility.py
    date -u > $P/H0/DONE; git rm -q $P/H0/part_*.json.gz
    push "Human stage 2 (Kaggle): H0 re-run merged (S2a accessions; value-text, title and cell-type fixes)" \
      $H/H0_streams.tsv $H/H0_series.tsv.gz $H/H0_samples.tsv.gz $H/H0_cells.tsv.gz $H/H0_fields.tsv.gz $H/H0_gate_smoking.tsv $H/H0_gate_AD.tsv \
      $H/H0_summary.txt $S/logs/H0_merge.log $P/H0
  fi
  final
}

do_h0e() {
  wait_for $P/S2a/DONE
  if [ -e $P/H0e/DONE ]; then echo "H0e: already on GitHub"
  else
    step "H0e (ArrayExpress) with the S2a accessions"
    run H0e python3 -I $H/H0e_arrayexpress.py
    mkdir -p $P/H0e; date -u > $P/H0e/DONE
    push "Human stage 2 (Kaggle): H0e re-run with the S2a accessions" $H/H0e_studies.tsv $H/H0e_gate_smoking.tsv $H/H0e_gate_AD.tsv $S/logs/H0e.log $P/H0e/DONE
  fi
  final
}

do_s2b() {  # do_s2b <shard>
  local k=$1 N=$S2B_SHARDS; wait_for $P/final/DONE
  if [ -e $P/S2b/DONE ] || [ -e $P/S2b/part_${k}of${N}.json.gz ]; then echo "S2b shard $k: already on GitHub"
  else
    step "S2b Screen 2 sample audit, shard $k of $N"
    S2B_PARTS=$P/S2b S2B_MODE=shard NSHARDS=$N SHARD=$k run "S2b_shard$k" python3 -I $S/S2b_sample_audit.py
    push "Human stage 2 (Kaggle): S2b shard $k of $N" $P/S2b/part_${k}of${N}.json.gz $S/logs/S2b_shard$k.log
  fi
  if [ ! -e $P/S2b/DONE ] && have_all $P/S2b $(shard_names $N) && claim $P/S2b; then
    step "S2b merge: cohort table and donor overlap"
    S2B_PARTS=$P/S2b S2B_MODE=merge NSHARDS=$N run S2b_merge python3 -I $S/S2b_sample_audit.py
    date -u > $P/S2b/DONE; git rm -q $P/S2b/part_*.json.gz
    push "Human stage 2 (Kaggle): S2b Screen 2 sample audit merged (sample sheets, file lists, donor overlap)" \
      $S/S2b_samples.tsv.gz $S/S2b_cohorts.tsv $S/S2b_files.tsv $S/S2b_overlap.tsv $S/S2b_summary.txt $S/logs/S2b_merge.log $P/S2b
  fi
}

# ---- Round 2 and later: a shared task queue. Every notebook takes the next task that no other notebook has claimed, so the work
# finishes with any number of notebooks (1 to 10); a task claimed by a notebook that stopped is taken over after 3 hours.
H0E_SHARDS=${H0E_SHARDS:-8}; Q_S2B=${Q_S2B_SHARDS:-10}; TQ=$P/tasks

t_h0rebuild() {  # re-classify the H0 samples from the raw records of round 1 (kept in git history); no network
  step "H0 rebuild: classification of the round-1 raw records with the current rules ($CPUS processes)"
  git fetch -q --deepen=500 origin "$BRANCH" 2>/dev/null
  local rev; rev=$(git log --format=%H -1 --diff-filter=D -- "$S/parts/H0/part_0of${H0_SHARDS}.json.gz")
  [ -n "$rev" ] || { echo "H0 rebuild: round-1 parts not found in git history"; exit 1; }
  local tmp=/kaggle/temp/h0parts; rm -rf $tmp; mkdir -p $tmp
  for f in $(shard_names $H0_SHARDS); do git show "$rev^:$S/parts/H0/$f" > $tmp/$f || exit 1; done
  H0_PARTS=$tmp H0_MODE=merge NSHARDS=$H0_SHARDS run H0_rebuild python3 -I $H/H0_feasibility.py
  mkdir -p $P/H0; date -u > $P/H0/DONE
  push "Human stage 2 (Kaggle, round $ROUND): H0 re-classified with the current tissue and smoking rules" \
    $H/H0_streams.tsv $H/H0_series.tsv.gz $H/H0_samples.tsv.gz $H/H0_cells.tsv.gz $H/H0_fields.tsv.gz $H/H0_gate_smoking.tsv $H/H0_gate_AD.tsv \
    $H/H0_summary.txt $S/logs/H0_rebuild.log $P/H0 $TQ/h0rebuild
}

t_h0erebuild() {  # round 4: re-classify the ArrayExpress sample tables saved in round 2 (git history); no network
  step "H0e rebuild: classification of the round-2 ArrayExpress sample tables with the current rules"
  git fetch -q --deepen=500 origin "$BRANCH" 2>/dev/null
  local rev; rev=$(git log --format=%H -1 --diff-filter=D -- "$S/parts/r2/H0e/part_0of${H0E_SHARDS}.json.gz")
  [ -n "$rev" ] || { echo "H0e rebuild: round-2 parts not found in git history"; exit 1; }
  local tmp=/kaggle/temp/h0eparts; rm -rf $tmp; mkdir -p $tmp
  for f in $(shard_names $H0E_SHARDS); do git show "$rev^:$S/parts/r2/H0e/$f" > $tmp/$f || exit 1; done
  H0E_PARTS=$tmp/ H0E_MODE=merge NSHARDS=$H0E_SHARDS run H0e_rebuild python3 -I $H/H0e_arrayexpress.py
  mkdir -p $P/H0e; date -u > $P/H0e/DONE
  push "Human stage 2 (Kaggle, round $ROUND): H0e re-classified with the current rules" $H/H0e_studies.tsv $H/H0e_gate_smoking.tsv \
    $H/H0e_gate_AD.tsv $S/logs/H0e_rebuild.log $P/H0e $TQ/h0erebuild
}

t_h0e() {  # t_h0e <shard>: read the ArrayExpress sample tables of one shard (the part keeps them for later rounds)
  local k=$1 N=$H0E_SHARDS
  step "H0e shard $k of $N (ArrayExpress sample tables)"
  H0E_PARTS=$P/H0e H0E_MODE=shard NSHARDS=$N SHARD=$k run "H0e_shard$k" python3 -I $H/H0e_arrayexpress.py
  push "Human stage 2 (Kaggle, round $ROUND): H0e shard $k of $N" $P/H0e/part_${k}of${N}.json.gz $S/logs/H0e_shard$k.log $TQ/h0e_$k
}

t_s2b() {  # t_s2b <shard>
  local k=$1 N=$Q_S2B
  step "S2b Screen 2 sample audit, shard $k of $N"
  S2B_PARTS=$P/S2b S2B_MODE=shard NSHARDS=$N SHARD=$k run "S2b_shard$k" python3 -I $S/S2b_sample_audit.py
  push "Human stage 2 (Kaggle, round $ROUND): S2b shard $k of $N" $P/S2b/part_${k}of${N}.json.gz $S/logs/S2b_shard$k.log $TQ/s2b_$k
}

task() {  # task <name>: run the task once across all notebooks (skipped if its output is on GitHub or another notebook holds it)
  local name=$1 out
  case $name in
    h0rebuild) out=$P/H0/DONE ;;
    h0erebuild) out=$P/H0e/DONE ;;
    h0e_*) out=$P/H0e/part_${name#h0e_}of${H0E_SHARDS}.json.gz; [ -e $P/H0e/DONE ] && return 0 ;;
    s2b_*) out=$P/S2b/part_${name#s2b_}of${Q_S2B}.json.gz; [ -e $P/S2b/DONE ] && return 0 ;;
    s3_*) out=$P/S3/part_${name#s3_}of${Q_S3}.json.gz; [ -e $P/S3/DONE ] && return 0 ;;
  esac
  [ -e "$out" ] && return 0
  claim $TQ/$name || return 0
  case $name in h0rebuild) t_h0rebuild ;; h0erebuild) t_h0erebuild ;; h0e_*) t_h0e "${name#h0e_}" ;; s2b_*) t_s2b "${name#s2b_}" ;; s3_*) t_s3 "${name#s3_}" ;; esac
}

merge_h0e() {
  [ -e $P/H0e/DONE ] && return 0
  have_all $P/H0e $(shard_names $H0E_SHARDS) && claim $P/H0e || return 0
  step "H0e merge: classification of all ArrayExpress sample tables"
  H0E_PARTS=$P/H0e H0E_MODE=merge NSHARDS=$H0E_SHARDS run H0e_merge python3 -I $H/H0e_arrayexpress.py
  date -u > $P/H0e/DONE; git rm -q $P/H0e/part_*.json.gz  # the parts stay in git history for later rounds
  push "Human stage 2 (Kaggle, round $ROUND): H0e merged with the current rules" $H/H0e_studies.tsv $H/H0e_gate_smoking.tsv $H/H0e_gate_AD.tsv \
    $S/logs/H0e_merge.log $P/H0e
}

merge_s2b() {
  [ -e $P/S2b/DONE ] && return 0
  have_all $P/S2b $(shard_names $Q_S2B) && claim $P/S2b || return 0
  step "S2b merge: cohort table and donor overlap"
  S2B_PARTS=$P/S2b S2B_MODE=merge NSHARDS=$Q_S2B run S2b_merge python3 -I $S/S2b_sample_audit.py
  date -u > $P/S2b/DONE; git rm -q $P/S2b/part_*.json.gz
  push "Human stage 2 (Kaggle, round $ROUND): S2b Screen 2 sample audit merged (sample sheets, file lists, donor overlap)" \
    $S/S2b_samples.tsv.gz $S/S2b_cohorts.tsv $S/S2b_files.tsv $S/S2b_overlap.tsv $S/S2b_summary.txt $S/logs/S2b_merge.log $P/S2b
}

queue() {  # queue <tasks...>: go through the tasks, starting at this notebook's own place in the list
  local L=("$@") n=$# i
  for i in $(seq 0 $((n - 1))); do task "${L[$(( (i + SLOT) % n ))]}"; done
}

round_queue() {
  local n=0 max=$(( ${WAIT_HOURS:-11} * 3600 / ${POLL:-120} ))
  until pull && [ -e $P/final/DONE ]; do  # part A: H0 rebuild and the H0e shards, then the H0e merge, then H0c and Screen 1
    if [ "$ROUND" -eq 2 ]; then queue h0rebuild $(for k in $(seq 0 $((H0E_SHARDS - 1))); do echo h0e_$k; done)
    else queue h0rebuild h0erebuild; fi  # round 4: both from the raw records in git history
    merge_h0e; final
    pull; [ -e $P/final/DONE ] && break
    [ $n -eq 0 ] && echo "waiting for the other notebooks (part A; checked every ${POLL:-120} s)"
    n=$((n + 1)); [ $n -gt $max ] && { echo "gave up waiting"; exit 1; }; sleep "${POLL:-120}"
  done
  n=0
  until pull && [ -e $P/S2b/DONE ]; do  # part B: the S2b shards, then the S2b merge
    queue $(for k in $(seq 0 $((Q_S2B - 1))); do echo s2b_$k; done)
    merge_s2b
    pull; [ -e $P/S2b/DONE ] && break
    [ $n -eq 0 ] && echo "waiting for the other notebooks (part B; checked every ${POLL:-120} s)"
    n=$((n + 1)); [ $n -gt $max ] && { echo "gave up waiting"; exit 1; }; sleep "${POLL:-120}"
  done
  echo "STAGE 2 KAGGLE WORK COMPLETE (round $ROUND)"
}

# ---- Round 3: Screen 3 paper audit (S3_paper_audit.py), in Q_S3 shards, then the merge
Q_S3=${Q_S3_SHARDS:-10}

t_s3() {  # t_s3 <shard>
  local k=$1 N=$Q_S3
  step "S3 Screen 3 paper audit, shard $k of $N (papers, full text, supplementary tables)"
  S3_PARTS=$P/S3 S3_MODE=shard NSHARDS=$N SHARD=$k run "S3_shard$k" python3 -I $S/S3_paper_audit.py
  push "Human stage 2 (Kaggle, round $ROUND): S3 shard $k of $N" $P/S3/part_${k}of${N}.json.gz $S/logs/S3_shard$k.log $TQ/s3_$k
}

merge_s3() {
  [ -e $P/S3/DONE ] && return 0
  have_all $P/S3 $(shard_names $Q_S3) && claim $P/S3 || return 0
  step "S3 merge: papers, sentences, tables, tobacco-industry check, supplementary tables"
  S3_PARTS=$P/S3 S3_MODE=merge NSHARDS=$Q_S3 run S3_merge python3 -I $S/S3_paper_audit.py
  date -u > $P/S3/DONE; git rm -q $P/S3/part_*.json.gz  # the parts stay in git history
  push "Human stage 2 (Kaggle, round $ROUND): S3 Screen 3 paper audit merged" $S/S3_papers.tsv $S/S3_snippets.tsv.gz $S/S3_tables.tsv.gz \
    $S/S3_tobacco.tsv $S/S3_supp_tables.tsv $S/S3_statements.tsv $S/S3_mined_candidates.tsv $S/S3_summary.txt $S/logs/S3_merge.log $P/S3
}

round3_queue() {
  local n=0 max=$(( ${WAIT_HOURS:-11} * 3600 / ${POLL:-120} ))
  until pull && [ -e $P/S3/DONE ]; do
    queue $(for k in $(seq 0 $((Q_S3 - 1))); do echo s3_$k; done)
    merge_s3
    pull; [ -e $P/S3/DONE ] && break
    [ $n -eq 0 ] && echo "waiting for the other notebooks (checked every ${POLL:-120} s)"
    n=$((n + 1)); [ $n -gt $max ] && { echo "gave up waiting"; exit 1; }; sleep "${POLL:-120}"
  done
  echo "STAGE 2 KAGGLE WORK COMPLETE (round $ROUND)"
}

# ---- Round 5: Screen 3 harvest of the records added after round 3 (S3_MODE=append); one notebook does it, the others exit
round5_queue() {
  pull; [ -e $P/S3add/DONE ] && { echo "STAGE 2 KAGGLE WORK COMPLETE (round $ROUND)"; return 0; }
  claim $P/S3add || { echo "another notebook runs round $ROUND; nothing to do here"; return 0; }
  step "S3 append: papers, full text and supplementary tables of the records without Screen 3 rows"
  S3_MODE=append run S3_append python3 -I $S/S3_paper_audit.py
  date -u > $P/S3add/DONE
  push "Human stage 2 (Kaggle, round $ROUND): S3 Screen 3 paper audit of the added records (append)" $S/S3_papers.tsv $S/S3_snippets.tsv.gz \
    $S/S3_tables.tsv.gz $S/S3_tobacco.tsv $S/S3_supp_tables.tsv $S/S3_statements.tsv $S/S3_mined_candidates.tsv $S/S3_summary.txt \
    $S/logs/S3_append.log $P/S3add
  echo "STAGE 2 KAGGLE WORK COMPLETE (round $ROUND)"
}

echo "round $ROUND (parts in $P)"
case "${ROLE:-slot}" in
  slot)
    if [ "$ROUND" -gt 1 ]; then  # round 2+: S2a and the H0 downloads are kept; a task queue for any number of notebooks
      : "${SLOT:?set SLOT=0..9}"
      if [ "$ROUND" -eq 3 ]; then round3_queue; elif [ "$ROUND" -eq 5 ]; then round5_queue
      else round_queue; fi  # rounds 2 and 4: H0, H0e, H0c, Screen 1, S2b
      rm -rf $H/__pycache__ $S/__pycache__; exit 0
    fi
    : "${SLOT:?set SLOT=0..4}"
    parts=($S2A_PARTS)
    do_s2a "${parts[$SLOT]}"
    if [ "$SLOT" -lt "$H0_SHARDS" ]; then do_h0 "$SLOT"; else do_h0e; fi
    do_s2b "$SLOT"
    pull; [ -e $P/S2b/DONE ] && echo "STAGE 2 KAGGLE WORK COMPLETE" || echo "slot $SLOT done; the other slots finish the rest" ;;
  s2a) do_s2a "${PART:?set PART to one of: $S2A_PARTS}" ;;
  h0)  do_h0 "${SHARD:?set SHARD=0..$((H0_SHARDS - 1))}" ;;
  h0e) do_h0e ;;
  s2b) do_s2b "${SHARD:?set SHARD=0..$((S2B_SHARDS - 1))}" ;;
  *) echo "set ROLE=slot (SLOT=0..4), or s2a, h0, h0e, s2b (see KAGGLE_STEPS.md)"; exit 1 ;;
esac
rm -rf $H/__pycache__ $S/__pycache__
