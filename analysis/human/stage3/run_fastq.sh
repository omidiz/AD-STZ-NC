#!/bin/bash
# Stage 3 (P3) batch 3 of the human arm: FASTQ -> salmon on Kaggle (P3_PLAN.md, KAGGLE_STEPS.md). No differential expression.
# The samples of P3_fastq_samples.tsv are split over NSLOTS notebooks by size (largest first, each to the lightest slot), so the
# slots end at about the same time. In each notebook all 4 CPUs work all the time: salmon uses every core (-p $(nproc)) while the
# next sample downloads in the background. Per sample: FASTQ from ENA (https, then ftp, md5 checked), else the SRA file from the
# NCBI open-data bucket + fasterq-dump; salmon quant against Ensembl 112 cDNA + ncRNA; the FASTQ files are then deleted.
# Kept: quant.sf.gz, meta_info.json, lib_format_counts.json and the salmon log of each sample, in one tar per slot, uploaded to
# the draft release "p3-data" every few samples (a slot that is stopped resumes from its tar). Pushed to git: a stats table
# (reads, mapping rate, library type, source) and the log. The gene counts are made afterwards by run_stage3.sh (ROLE=tierA3,
# method salmon: tximport with the Ensembl 112 map) together with the sample checks.
# Usage: NSLOTS=19 SLOT=k bash run_fastq.sh
set -u
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"; cd "$REPO"
T=analysis/human/stage3; BRANCH=${BRANCH:-claude/optimistic-wright-0ydy29}; NSLOTS=${NSLOTS:-1}; SLOT=${SLOT:-0}
FQ_K=${FQ_K:-31}; FQ_RECORDS=${FQ_RECORDS:-}  # k 19 for short reads (GSE243743: 2 x 38 bp), on the records listed (comma-separated)
NCPU=$(nproc); OUT=$T/fastq; TMP=${TMP_FQ:-/kaggle/temp/fq}; Q=$TMP/quant; RAW=$TMP/raw; IDX=$TMP/salmon_ens112; [ "$FQ_K" != 31 ] && IDX=${IDX}_k$FQ_K
ROUND=${ROUND:-$(cat $T/fastq/ROUND 2>/dev/null || echo 1)}  # round 2+: only the samples that no earlier round finished, split again
TAG=slot${SLOT}of${NSLOTS}; [ "$ROUND" -gt 1 ] && TAG=r${ROUND}_$TAG
[ "$FQ_K" != 31 ] && { TAG=k${FQ_K}_slot${SLOT}of${NSLOTS}; ROUND=1; }  # a re-quantification: all samples of FQ_RECORDS, no earlier rounds
TAR=$TMP/salmon_fastq_$TAG.tar; STATS=$OUT/fastq_stats.$TAG.tsv; LOG=$OUT/fastq_log.$TAG.txt
EVERY=${EVERY:-1}  # upload the tar and push the stats after this many samples
PREFETCH=${PREFETCH:-3}  # samples downloading ahead of salmon (round 1: downloads were the bottleneck, salmon idle half the time)
STOP_H=${STOP_H:-11.3}  # hours: no new sample after this (Kaggle stops a session at 12 hours); a re-run resumes
read -ra PROTO <<< "${FQ_PROTOS:-https ftp}"; DRYRUN=${DRYRUN:-0}  # DRYRUN=1: no push, no upload (tests)
T0=$(date +%s)
mkdir -p "$OUT" "$Q" "$RAW" $T/env
exec > >(tee -a "$LOG") 2>&1
git config user.name "Hossein Omidi"; git config user.email "343078013+omidiz@users.noreply.github.com"
step() { echo; echo "=== $(date -u '+%Y-%m-%d %H:%M UTC') $1"; }
push() {
  [ "$DRYRUN" = 1 ] && return 0
  local msg=$1; shift; for p in "$@"; do git add -A -- "$p"; done
  git diff --cached --quiet && return 0; git commit -qm "$msg"
  for i in 1 2 3 4 5 6 7 8; do git pull -q --rebase --autostash origin "$BRANCH" && git push -q origin "HEAD:$BRANCH" && { echo "pushed: $msg"; return 0; }; sleep $((10 * i + RANDOM % 20)); done
  echo "PUSH FAILED: $msg"
}
TOKEN=$(git remote get-url origin | sed -nE 's#https://x-access-token:([^@]+)@.*#\1#p'); API=https://api.github.com/repos/omidiz/AD-STZ-NC
gh() { curl -s -H "Authorization: Bearer $TOKEN" "$@"; }
RID=$(gh "$API/releases?per_page=100" | python3 -I -c "import json,sys; d=json.load(sys.stdin); d=d if isinstance(d,list) else []; print(next((r['id'] for r in d if r['name']=='p3-data'),''))" 2>/dev/null)
asset_id() { gh "$API/releases/$RID/assets?per_page=100&page=$2" | python3 -I -c "import json,sys; d=json.load(sys.stdin); d=d if isinstance(d,list) else []; print(next((a['id'] for a in d if a['name']=='$1'),''))" 2>/dev/null; }
find_asset() { local p id; for p in 1 2 3 4 5 6 7 8 9 10; do id=$(asset_id "$1" $p); [ -n "$id" ] && { echo "$id"; return; }; done; }
upload() {
  local f=$1 n old code; n=$(basename "$f"); old=$(find_asset "$n")
  [ -n "$old" ] && gh -o /dev/null -X DELETE "$API/releases/assets/$old"
  code=$(gh -o /dev/null -w "%{http_code}" -H "Content-Type: application/octet-stream" --data-binary @"$f" "https://uploads.github.com/repos/omidiz/AD-STZ-NC/releases/$RID/assets?name=$n")
  echo "upload $n ($(stat -c %s "$f") bytes): HTTP $code"
}

step "environment (salmon 1.10, sra-tools, pigz; $NCPU CPUs)"
MM=${MM:-/kaggle/temp/mm}; export MAMBA_ROOT_PREFIX=$MM/root; FQ=$MAMBA_ROOT_PREFIX/envs/fq
if [ ! -x "$FQ/bin/aria2c" ]; then
  mkdir -p "$MM"; [ -x "$MM/bin/micromamba" ] || curl -sL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$MM" bin/micromamba
  "$MM/bin/micromamba" create -y -q -n fq -c conda-forge -c bioconda salmon=1.10 sra-tools pigz aria2 >/dev/null || { echo "ENV FAILED"; push "Human stage 3 (Kaggle): fastq $TAG environment failed" "$OUT"; exit 1; }
fi
export PATH="$FQ/bin:$PATH"
"$MM/bin/micromamba" env export -n fq --explicit > $T/env/fq_env_explicit.$TAG.txt 2>/dev/null
echo "stack limit: $(ulimit -s)"
# The conda salmon crashed on Kaggle (segmentation fault at "salmon --version", 2026-12-31), like the threaded preprocessCore
# before: threads get the "unlimited" stack size. A finite stack first; then the official salmon 1.10.0 binary (GitHub release).
[ "$(ulimit -s)" = unlimited ] && ulimit -s 8192 && echo "stack limit set to 8192 KB"
ok_salmon() {  # a version call and a small index + quant with 4 threads
  local x=$1 d=$TMP/smoke; rm -rf "$d"; mkdir -p "$d"
  python3 -I -c "
import random; random.seed(3); t=[''.join(random.choice('ACGT') for _ in range(800)) for _ in range(4)]
open('$d/t.fa','w').write(''.join(f'>t{i}\n{s}\n' for i,s in enumerate(t)))
open('$d/r.fq','w').write(''.join(f'@r{i}\n{t[i%4][i%500:i%500+100]}\n+\n'+'I'*100+'\n' for i in range(2000)))"
  "$x" --version > /dev/null 2>&1 && "$x" index -t "$d/t.fa" -i "$d/i" -k 31 -p "$NCPU" > "$d/log" 2>&1 \
    && "$x" quant -i "$d/i" -l A -r "$d/r.fq" -p "$NCPU" -o "$d/q" >> "$d/log" 2>&1 && [ -s "$d/q/quant.sf" ]
}
SALMON=$FQ/bin/salmon
if ! ok_salmon "$SALMON"; then
  echo "conda salmon fails here: $(tail -2 "$TMP/smoke/log" 2>/dev/null | tr '\n' ' ')"
  curl -sfL --retry 5 -o "$TMP/salmon.tgz" https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz \
    && tar -xzf "$TMP/salmon.tgz" -C "$TMP" && SALMON=$(ls "$TMP"/salmon-*/bin/salmon | head -1)
  sha256sum "$TMP/salmon.tgz" 2>/dev/null | sed 's#  .*# salmon-1.10.0_linux_x86_64.tar.gz#' > "$OUT/salmon_binary.sha256.$TAG.txt"
  ok_salmon "$SALMON" || { echo "SALMON FAILED: $(tail -3 "$TMP/smoke/log" | tr '\n' ' ')"; push "Human stage 3 (Kaggle): fastq $TAG salmon failed" "$OUT" $T/env; exit 1; }
fi
echo "salmon: $SALMON ($("$SALMON" --version 2>&1))"; fasterq-dump --version 2>/dev/null | grep -m1 version

step "salmon index (Ensembl 112 cDNA + ncRNA, k 31, no decoys), built while the first sample downloads"
E=https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens
build_index() {
  [ -s "$IDX/versionInfo.json" ] && return 0
  for f in cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz; do
    curl -sfL --retry 8 --retry-delay 20 -o "$TMP/$(basename $f)" "$E/$f" || { echo "INDEX DOWNLOAD FAILED $f"; return 1; }
  done
  ( cd "$TMP" && sha256sum Homo_sapiens.GRCh38.cdna.all.fa.gz Homo_sapiens.GRCh38.ncrna.fa.gz ) > "$OUT/ensembl112_fasta.sha256.$TAG.txt"
  cat "$TMP/Homo_sapiens.GRCh38.cdna.all.fa.gz" "$TMP/Homo_sapiens.GRCh38.ncrna.fa.gz" > "$TMP/tx.fa.gz"
  "$SALMON" index -t "$TMP/tx.fa.gz" -i "$IDX" -k "$FQ_K" -p "$NCPU" > "$TMP/index.log" 2>&1 || { tail -5 "$TMP/index.log"; return 1; }
  rm -f "$TMP"/*.fa.gz; echo "index ready: $(du -sh "$IDX" | cut -f1)"
}

# samples finished in earlier rounds (their slot tars in the release): not done again
: > "$TMP/done_before.txt"
if [ "$ROUND" -gt 1 ] && [ -n "$RID" ]; then
  mkdir -p "$TMP/prev"
  for p in 1 2 3 4 5 6 7 8 9 10; do
    gh "$API/releases/$RID/assets?per_page=100&page=$p" | python3 -I -c "
import json, re, sys
d = json.load(sys.stdin); d = d if isinstance(d, list) else []
for a in d:
    m = re.match(r'salmon_fastq_(?:r([0-9]+)_)?slot', a['name'])
    if m and int(m.group(1) or 1) < $ROUND: print(a['id'], a['name'])" 2>/dev/null
  done | while read -r aid an; do
    curl -sL -H "Authorization: Bearer $TOKEN" -H "Accept: application/octet-stream" -o "$TMP/prev/$an" "$API/releases/assets/$aid"
    tar -tf "$TMP/prev/$an" | sed -nE 's#^(\./)?([^/]+)/quant\.sf\.gz$#\2#p' >> "$TMP/done_before.txt"
  done
  sort -u -o "$TMP/done_before.txt" "$TMP/done_before.txt"; rm -rf "$TMP/prev"
  echo "round $ROUND: $(wc -l < "$TMP/done_before.txt") samples finished in earlier rounds"
fi
# this slot's samples: largest first, each to the slot with the fewest bytes so far
python3 -I - "$T/P3_fastq_samples.tsv" "$NSLOTS" "$SLOT" "$TMP/done_before.txt" "$FQ_RECORDS" > "$TMP/mine.tsv" <<'EOF'
import csv, sys
done = set(open(sys.argv[4]).read().split()); recs = set(filter(None, sys.argv[5].split(",")))
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["sample"] not in done and (not recs or r["record"] in recs)]; n, me = int(sys.argv[2]), int(sys.argv[3])
load = [0] * n; out = []
for r in sorted(rows, key=lambda r: (-int(r["bytes"]), r["sample"])):
    k = min(range(n), key=lambda i: (load[i], i)); load[k] += int(r["bytes"])
    if k == me: out.append(r)
for r in out:
    print("\t".join([r["record"], r["sample"], r["runs"], r["layout"], r["fq1"], r["fq2"], r["md5_1"], r["md5_2"], r["bytes"]]))
EOF
df -h "$TMP" | tail -1 | awk '{print "disk for the FASTQ files: " $4 " free"}'
echo "slot $TAG: $(wc -l < "$TMP/mine.tsv") samples, $(awk -F'\t' '{s += $9} END {printf "%.0f", s / 1e9}' "$TMP/mine.tsv") GB"

# resume: the tar this slot uploaded before
[ -s "$STATS" ] || printf "record\tsample\truns\tsource\tnum_processed\tnum_mapped\tpercent_mapped\tlibrary_type\tstatus\tutc\n" > "$STATS"
old=$(find_asset "$(basename "$TAR")")
if [ -n "$old" ]; then
  curl -sL -H "Authorization: Bearer $TOKEN" -H "Accept: application/octet-stream" -o "$TAR" "$API/releases/assets/$old" && tar -xf "$TAR" -C "$Q" && echo "resumed: $(ls "$Q" | wc -l) samples from the release"
fi

fetch() {  # fetch <sample> <runs> <layout> <fq1> <fq2> <md5_1> <md5_2>: FASTQ files to $RAW/<sample>/, echo the source
  local s=$1 runs=$2 lay=$3 d=$RAW/$1 ok=1 u m i src=ena
  rm -rf "$d"; mkdir -p "$d"
  IFS=';' read -ra U <<< "$4;$5"; IFS=';' read -ra M <<< "$6;$7"
  local pids=()
  for i in "${!U[@]}"; do  # the files of a sample (R1, R2, ...) download at the same time
    u=${U[$i]}; m=${M[$i]:-}; [ -z "$u" ] && continue
    ( for k in 1 2 3 4; do  # 4 connections per file: EBI refuses connections when loaded (P3 batch 2), so not more
        p=${PROTO[$(( (k - 1) % ${#PROTO[@]} ))]}
        if aria2c -q -x 4 -s 4 -k 4M --max-tries=3 --retry-wait=15 --connect-timeout=60 --allow-overwrite=true --auto-file-renaming=false \
             -d "$d" -o "$(basename "$u")" "$p://$u"; then
          [ -z "$m" ] || [ "$(md5sum < "$d/$(basename "$u")" | cut -d' ' -f1)" = "$m" ] && exit 0
          echo "  $s $(basename "$u"): md5 differs from ENA ($p, try $k)"
        else
          rc=$?; echo "  $s $(basename "$u"): aria2c exit $rc ($p, try $k)"
        fi
        sleep $((20 * k))
      done; exit 1 ) & pids+=($!)
  done
  for i in "${pids[@]}"; do wait "$i" || ok=0; done
  for i in "${!U[@]}"; do u=${U[$i]}; [ -n "$u" ] && [ ! -s "$d/$(basename "$u")" ] && ok=0; done
  if [ $ok -eq 0 ]; then  # NCBI SRA open-data bucket (AWS), then fasterq-dump
    echo "  $s: not from ENA; SRA open-data bucket + fasterq-dump"
    rm -rf "$d"; mkdir -p "$d"; src=sra; ok=1
    for r in ${runs//;/ }; do
      aria2c -q -x 8 -s 8 -k 4M --max-tries=6 --retry-wait=20 --allow-overwrite=true --auto-file-renaming=false -d "$d" -o "$r.sra" \
          "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r" \
        && fasterq-dump --split-3 -e 2 -t "$d/tmp" -O "$d" "$d/$r.sra" > /dev/null 2>&1 || ok=0  # 2 threads: salmon keeps the CPUs
      rm -rf "$d/$r.sra" "$d/tmp"
    done
    [ $ok -eq 1 ] || src=failed
  fi
  echo "$src" > "$d/.source"
}
quant() {  # quant <record> <sample> <runs> <layout>
  local rec=$1 s=$2 d=$RAW/$2 o=$Q/$2 src st=done; src=$(cat "$d/.source" 2>/dev/null || echo failed)
  rm -rf "$TMP/q_$s"
  if [ "$src" = failed ]; then st=download_failed
  else
    local r1 r2; r1=$(ls "$d"/*_1.fastq* 2>/dev/null | tr '\n' ' '); r2=$(ls "$d"/*_2.fastq* 2>/dev/null | tr '\n' ' ')
    if [ "$4" = PAIRED ] && [ -n "$r1" ] && [ -n "$r2" ]; then
      "$SALMON" quant -i "$IDX" -l A -1 $r1 -2 $r2 -p "$NCPU" --validateMappings -o "$TMP/q_$s" > "$TMP/q_$s.log" 2>&1 || st=salmon_failed
    else
      "$SALMON" quant -i "$IDX" -l A -r $(ls "$d"/*.fastq* | tr '\n' ' ') -p "$NCPU" --validateMappings -o "$TMP/q_$s" > "$TMP/q_$s.log" 2>&1 || st=salmon_failed
    fi
  fi
  local np=NA nm=NA pm=NA lt=NA
  if [ $st = done ]; then
    mkdir -p "$o"; pigz -p "$NCPU" -c "$TMP/q_$s/quant.sf" > "$o/quant.sf.gz"
    cp "$TMP/q_$s/aux_info/meta_info.json" "$TMP/q_$s/lib_format_counts.json" "$o/" 2>/dev/null; cp "$TMP/q_$s/logs/salmon_quant.log" "$o/" 2>/dev/null
    read -r np nm pm lt < <(python3 -I -c "import json,sys; m=json.load(open(sys.argv[1])); l=json.load(open(sys.argv[2])); print(m['num_processed'], m['num_mapped'], round(m['percent_mapped'],2), l.get('expected_format','NA'))" "$o/meta_info.json" "$o/lib_format_counts.json")
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$rec" "$s" "$3" "$src" "$np" "$nm" "$pm" "$lt" "$st" "$(date -u '+%Y-%m-%d %H:%M')" >> "$STATS"
  echo "$s ($rec): $st, source $src, reads $np, mapped $pm%"
  rm -rf "$d" "$TMP/q_$s" "$TMP/q_$s.log"
}
save() { ( cd "$Q" && tar -cf "$TAR" . ); [ -n "$RID" ] && [ "$DRYRUN" != 1 ] && upload "$TAR"; push "Human stage 3 (Kaggle): fastq $TAG ($1)" "$OUT" $T/env; }

step "samples: $PREFETCH downloading ahead while salmon quantifies the current one"
mapfile -t L < <(awk -F'\t' -v q="$Q" '{ if (system("test -s " q "/" $2 "/quant.sf.gz") != 0) print }' "$TMP/mine.tsv")
echo "to do: ${#L[@]} samples"
declare -A FP
start_fetch() {  # start_fetch <index>
  local rec s runs lay f1 f2 m1 m2 b; [ "$1" -lt ${#L[@]} ] || return 0
  IFS=$'\t' read -r rec s runs lay f1 f2 m1 m2 b <<< "${L[$1]}"
  fetch "$s" "$runs" "$lay" "$f1" "$f2" "$m1" "$m2" & FP[$1]=$!
}
build_index & IP=$!
for ((j = 0; j < PREFETCH; j++)); do start_fetch $j; done
wait $IP || { echo "STOPPED: index"; tail -5 "$TMP/index.log"; push "Human stage 3 (Kaggle): fastq $TAG index failed" "$OUT" $T/env; exit 1; }
n=0
for i in "${!L[@]}"; do
  if awk -v t=$(( $(date +%s) - T0 )) -v h="$STOP_H" 'BEGIN { exit !(t > h * 3600) }'; then
    echo "time limit ($STOP_H h): stopping before sample $((i + 1)) of ${#L[@]}; run the notebook again to resume"; break
  fi
  IFS=$'\t' read -r rec s runs lay f1 f2 m1 m2 b <<< "${L[$i]}"
  wait "${FP[$i]}"
  start_fetch $((i + PREFETCH))
  quant "$rec" "$s" "$runs" "$lay"
  n=$((n + 1)); [ $((n % EVERY)) -eq 0 ] && save "$n of ${#L[@]}"
done
for p in "${FP[@]}"; do kill "$p" 2>/dev/null; wait "$p" 2>/dev/null; done  # no bare "wait": it would also wait for the tee of the log
save "$n of ${#L[@]}"
step "summary $TAG: $(awk -F'\t' 'NR > 1 {c[$9]++} END {for (k in c) printf "%s %d  ", k, c[k]}' "$STATS")"
if [ "$n" -lt ${#L[@]} ]; then step "FASTQ $TAG STOPPED AT THE TIME LIMIT: $n of ${#L[@]} done; run this notebook again"
else step "FASTQ $TAG COMPLETE"; fi
