#!/bin/bash
# Stage 3 (P3) of the human arm: Kaggle driver (P3_PLAN.md, KAGGLE_STEPS.md). ROLE=pilot: the records of P3_pilot.tsv, one per
# technology: download (P3_fetch.py), pre-processing and sample checks (P3_preprocess.R). No differential expression.
# Pushed to git: per-record log, sample table, feature table, QC table, file hashes. Not pushed to git (size): the expression
# matrices; they are kept in /kaggle/working/p3 (notebook output) and uploaded as assets of the draft release "p3-data".
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
T=analysis/human/stage3; BRANCH=${BRANCH:-claude/optimistic-wright-0ydy29}; ROLE=${ROLE:-pilot}
RAW=${RAW:-/kaggle/temp/p3_raw}; OUT=$T/$ROLE; WORK=/kaggle/working/p3; JOBS=${JOBS:-$(nproc)}  # records at a time: R is single-threaded, so one record per CPU
export P3_LOCKDIR=/kaggle/temp  # shared by the R processes (package installs one at a time)
NSLOTS=${NSLOTS:-1}; SLOT=${SLOT:-0}; SFX=""; [ "$NSLOTS" -gt 1 ] && SFX=".slot$SLOT"  # row k of the table (of the REDO list, if there is one) goes to slot k mod NSLOTS
KEEP_RAW=${KEEP_RAW:-0}  # 0: the downloaded files of a record are deleted after it is processed (their hashes are kept)
mkdir -p "$RAW" "$OUT" "$WORK" $T/env
git config user.name "Hossein Omidi"; git config user.email "343078013+omidiz@users.noreply.github.com"
step() { echo; echo "=== $(date -u '+%Y-%m-%d %H:%M UTC') $1"; }
push() {
  local msg=$1; shift; for p in "$@"; do git add -A -- "$p"; done
  git diff --cached --quiet && return 0; git commit -qm "$msg"
  for i in 1 2 3 4 5 6; do git pull -q --rebase --autostash origin "$BRANCH" && git push -q origin "HEAD:$BRANCH" && { echo "pushed: $msg"; return 0; }; sleep $((15 * i)); done
  echo "PUSH FAILED: $msg"
}
TOKEN=$(git remote get-url origin | sed -nE 's#https://x-access-token:([^@]+)@.*#\1#p'); API=https://api.github.com/repos/omidiz/AD-STZ-NC
release_id() {  # the draft release p3-data (created once; a draft makes no tag)
  local id; id=$(curl -s -H "Authorization: Bearer $TOKEN" "$API/releases?per_page=100" | python3 -I -c "import json,sys; print(next((r['id'] for r in json.load(sys.stdin) if r['name']=='p3-data'),''))")
  [ -z "$id" ] && id=$(curl -s -H "Authorization: Bearer $TOKEN" -X POST "$API/releases" -d "{\"tag_name\":\"p3-data\",\"name\":\"p3-data\",\"draft\":true,\"target_commitish\":\"$BRANCH\",\"body\":\"P3 expression matrices (hashes in analysis/human/stage3). Not for direct use: see P3_PLAN.md.\"}" | python3 -I -c "import json,sys; print(json.load(sys.stdin).get('id',''))")
  echo "$id"
}
upload() {  # upload <file>: replace the asset of the same name
  local f=$1 n; n=$(basename "$f")
  local old; old=$(curl -s -H "Authorization: Bearer $TOKEN" "$API/releases/$RID/assets?per_page=100" | python3 -I -c "import json,sys; print(next((a['id'] for a in json.load(sys.stdin) if a['name']=='$n'),''))")
  [ -n "$old" ] && curl -s -o /dev/null -H "Authorization: Bearer $TOKEN" -X DELETE "$API/releases/assets/$old"
  curl -s -o /dev/null -w "%{http_code}" -H "Authorization: Bearer $TOKEN" -H "Content-Type: application/gzip" --data-binary @"$f" \
    "https://uploads.github.com/repos/omidiz/AD-STZ-NC/releases/$RID/assets?name=$n"
}

step "environment"
EL=$T/env/p3_env_log$SFX.txt  # one file per slot: notebooks running at the same time do not write the same file
P3_ENV_LOG=$T/env/p3_env_explicit$SFX.txt source $T/p3_env.sh > $EL 2>&1; st=$?; cat $EL
for f in /kaggle/temp/mm/preprocessCore_build_*.log; do [ -e "$f" ] && cp "$f" "$T/env/$(basename "$f" .log)$SFX.log"; done
[ $st -ne 0 ] && { push "Human stage 3 (Kaggle): $ROLE environment failed (logs)" $T/env; echo "STAGE 3 $ROLE STOPPED: environment"; exit 1; }
finish() {  # finish <id>: matrix to the notebook output and the release, then push this record's files
  local id=$1 e=$OUT/${1}_expr.tsv.gz b code=none
  ( flock 9
    if [ -e "$e" ]; then
      mv "$e" "$WORK/"; b=$WORK/$(basename "$e"); [ -n "$RID" ] && code=$(upload "$b")
      grep -v "^$(basename "$b")"$'\t' "$OUT/matrices.hashes$SFX.tsv" > "$OUT/m$SFX.tmp" 2>/dev/null; mv "$OUT/m$SFX.tmp" "$OUT/matrices.hashes$SFX.tsv"
      printf "%s\t%s\t%s\trelease upload HTTP %s\n" "$(basename "$b")" "$(stat -c %s "$b")" "$(sha256sum "$b" | cut -d' ' -f1)" "$code" >> "$OUT/matrices.hashes$SFX.tsv"
      echo "$id: matrix upload $code"
    fi
    push "Human stage 3 (Kaggle): $ROLE${SFX} $id" "$OUT"
  ) 9> /kaggle/temp/p3_push.lock
}
one() {  # one <id> <method> <files> [<sample filter>]
  local id=$1 m=$2 f=$3 sf=${4:--} d=$RAW/$1 fetch=P3_fetch.py
  [[ $id == E-* ]] && fetch=P3_fetch_ae.py
  [ "$m" = salmon ] && fetch=P3_fetch_salmon.py  # batch 3: the salmon files of run_fastq.sh
  rm -f "$OUT/$id".* "$OUT/${id}"_*  # a re-run replaces the outputs of the record
  python3 -I $T/$fetch "$id" "$f" "$d" "$OUT/$id.hashes.tsv" > "$OUT/$id.run.txt" 2>&1 || { echo "$id: download failed"; finish "$id"; return; }
  local lk=-s  # rows listed in $OUT/HEAVY (e.g. exon arrays) run alone: they wait for the running rows, and the others wait for them
  [ -s "$OUT/HEAVY" ] && grep -qx "$id" "$OUT/HEAVY" && lk=-x
  flock $lk /kaggle/temp/p3_heavy.lock "$P3_R" $T/P3_preprocess.R "$id" "$m" "$d" "$OUT" analysis/human/stage2/S2b_samples.tsv.gz "$f" "$sf" >> "$OUT/$id.run.txt" 2>&1 \
    && echo "$id: done" || echo "$id: R step failed (see $OUT/$id.run.txt)"
  [ "$KEEP_RAW" = 1 ] || rm -rf "$d"
  finish "$id"
}
RID=$(release_id); echo "release id: ${RID:-none}"; touch "$OUT/matrices.hashes$SFX.tsv"
export P3_SALMON_TARS=/kaggle/temp/salmon_tars
if cut -f2 $T/P3_$ROLE.tsv | grep -qx salmon; then  # batch 3 gather: the slot tars of run_fastq.sh, once for all records
  step "salmon slot tars from the release"; mkdir -p "$P3_SALMON_TARS"
  for p in 1 2 3 4 5 6 7 8 9 10; do
    curl -s -H "Authorization: Bearer $TOKEN" "$API/releases/$RID/assets?per_page=100&page=$p" | python3 -I -c "import json,sys; d=json.load(sys.stdin); d=d if isinstance(d,list) else []; [print(a['id'], a['name']) for a in d if a['name'].startswith('salmon_fastq_')]"
  done | while read -r aid an; do
    curl -sL -H "Authorization: Bearer $TOKEN" -H "Accept: application/octet-stream" -o "$P3_SALMON_TARS/$an" "$API/releases/assets/$aid" && echo "$an: $(stat -c %s "$P3_SALMON_TARS/$an") bytes"
  done
fi
step "records ($ROLE, $JOBS at a time; each record is pushed when it is done)"
REDO=$OUT/REDO  # optional: only the records listed there are run again; the others keep their outputs
k=-1
while IFS=$'\t' read -r id m f note sf; do
  [ -s "$REDO" ] && ! grep -qx "$id" "$REDO" && continue  # with a REDO list, the listed rows are split evenly over the slots
  k=$((k + 1)); [ $((k % NSLOTS)) -ne "$SLOT" ] && continue
  [ "$f" = "-" ] && f=""  # "-": no supplementary file (bash read merges empty tab-separated fields)
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 5; done
  echo "start $id ($m)"; one "$id" "$m" "$f" "${sf:--}" &
done < <(tail -n +2 $T/P3_$ROLE.tsv); wait
step "summary"
[ "$NSLOTS" -eq 1 ] && { cat "$OUT"/*_log.txt > "$OUT/SUMMARY.txt" 2>/dev/null; rm -f "$REDO"; }
push "Human stage 3 (Kaggle): $ROLE${SFX} pre-processing and sample checks" "$OUT" $T/env
step "STAGE 3 $ROLE${SFX} COMPLETE"
