#!/usr/bin/env bash
# STZ x Nicotine - M3 step 2: SRA FASTQ -> salmon transcript quantification -> gene-level counts.
# Resumable: a run whose quant/<run>/quant.sf exists is skipped. Each run's raw files are deleted after quantification.
#
# Usage:
#   bash run_fastq_to_counts.sh <runs.tsv> <species: rat|mouse> [layers, default "A"]
#   e.g. bash run_fastq_to_counts.sh runs_GSE47474_rat.tsv rat A
#        bash run_fastq_to_counts.sh runs_PRJNA1533848_mouse.tsv mouse A,B
# Env vars (optional): THREADS (default: all cores), WORK (default: ./work), DECOYS=1 to build a decoy-aware index (needs ~32 GB RAM).
set -euo pipefail

RUNS=$1; SPECIES=$2; LAYERS=${3:-A}
THREADS=${THREADS:-$(nproc)}
WORK=${WORK:-$PWD/work}
ENS=https://ftp.ensembl.org/pub/release-112
mkdir -p "$WORK"/{ref,index,tmp,quant,logs}
LOG="$WORK/logs/pipeline_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

for tool in prefetch fasterq-dump salmon; do
  command -v $tool >/dev/null || { echo "Missing $tool. Install: conda create -n m3 -c conda-forge -c bioconda sra-tools=3.1.1 "salmon>=1.10" && conda activate m3"; exit 1; }
done
echo "salmon: $(salmon --version)  sra-tools: $(fasterq-dump --version | grep -o '[0-9.]*' | head -1)  threads: $THREADS"

# ---------- reference (Ensembl release 112) ----------
if [ "$SPECIES" = rat ]; then
  SP=rattus_norvegicus; PFX=Rattus_norvegicus.mRatBN7.2; DNA=dna/$PFX.dna.toplevel.fa.gz
else
  SP=mus_musculus; PFX=Mus_musculus.GRCm39; DNA=dna/$PFX.dna.primary_assembly.fa.gz
fi
REF="$WORK/ref/$SPECIES"; IDX="$WORK/index/$SPECIES"; mkdir -p "$REF"
cd "$REF"
for f in cdna/$PFX.cdna.all.fa.gz ncrna/$PFX.ncrna.fa.gz; do [ -s "$(basename $f)" ] || wget -q "$ENS/fasta/$SP/$f"; done
[ -s $PFX.112.gtf.gz ] || wget -q "$ENS/gtf/$SP/$PFX.112.gtf.gz"
md5sum *.gz > md5_reference.txt
if [ ! -s "$IDX/versionInfo.json" ]; then
  cat $PFX.cdna.all.fa.gz $PFX.ncrna.fa.gz > transcripts.fa.gz
  if [ "${DECOYS:-0}" = 1 ]; then
    [ -s "$(basename $DNA)" ] || wget -q "$ENS/fasta/$SP/$DNA"
    zcat "$(basename $DNA)" | grep '^>' | cut -d' ' -f1 | sed 's/>//' > decoys.txt
    cat transcripts.fa.gz "$(basename $DNA)" > gentrome.fa.gz
    salmon index -t gentrome.fa.gz -d decoys.txt -i "$IDX" -k 31 -p "$THREADS"
  else
    salmon index -t transcripts.fa.gz -i "$IDX" -k 31 -p "$THREADS"
  fi
fi
# transcript -> gene map from the GTF
if [ ! -s tx2gene.tsv ]; then
  zcat $PFX.112.gtf.gz | awk -F'\t' '$3=="transcript"' | \
  perl -ne '($g)=/gene_id "([^"]+)"/; ($t)=/transcript_id "([^"]+)"/; ($v)=/transcript_version "([^"]+)"/; ($n)=/gene_name "([^"]+)"/; ($b)=/gene_biotype "([^"]+)"/; print "$t.$v\t$t\t$g\t".($n//$g)."\t$b\n"' > tx2gene.tsv
fi
cd - >/dev/null

# ---------- per-run loop ----------
tail -n +2 "$RUNS" | while IFS=$'\t' read -r run sample strain group rep layer layout; do
  [[ ",$LAYERS," == *",$layer,"* ]] || continue
  out="$WORK/quant/$run"
  if [ -s "$out/quant.sf" ]; then echo "[skip] $run $sample"; continue; fi
  echo "[$(date +%H:%M:%S)] $run $sample ($group, layer $layer)"
  t="$WORK/tmp/$run"; mkdir -p "$t"
  prefetch "$run" -O "$t" --max-size 60G
  fasterq-dump "$t/$run" -O "$t" --split-files --threads "$THREADS" --temp "$t"
  if [ -s "$t/${run}_2.fastq" ]; then
    salmon quant -i "$IDX" -l A -1 "$t/${run}_1.fastq" -2 "$t/${run}_2.fastq" -p "$THREADS" \
      --validateMappings --seqBias --gcBias -o "$out.part"
  else
    salmon quant -i "$IDX" -l A -r "$t/${run}"*.fastq -p "$THREADS" --validateMappings --seqBias -o "$out.part"
  fi
  mv "$out.part" "$out"
  grep -E '"percent_mapped"|"num_processed"|"library_types"' "$out/aux_info/meta_info.json" "$out/lib_format_counts.json" | tr -s ' ' | sed "s|^|  $run |" || true
  rm -rf "$t"
done

# ---------- aggregate to gene-level counts ----------
python3 - "$RUNS" "$WORK" "$SPECIES" "$LAYERS" <<'PY'
import sys, os, json, csv, collections
runs, work, species, layers = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")
tx = {}
for line in open(f"{work}/ref/{species}/tx2gene.tsv"):
    tv, t, g, n, b = line.rstrip("\n").split("\t")
    tx[tv] = tx[t] = (g, n, b)
meta = list(csv.DictReader(open(runs), delimiter="\t"))
meta = [m for m in meta if m["layer"] in layers and os.path.exists(f"{work}/quant/{m['run']}/quant.sf")]
counts = collections.defaultdict(lambda: collections.defaultdict(float)); info = {}
for m in meta:
    for row in csv.DictReader(open(f"{work}/quant/{m['run']}/quant.sf"), delimiter="\t"):
        g = tx.get(row["Name"]) or tx.get(row["Name"].split(".")[0])
        if g: counts[g][m["run"]] += float(row["NumReads"])
    mi = json.load(open(f"{work}/quant/{m['run']}/aux_info/meta_info.json"))
    info[m["run"]] = (mi["num_processed"], mi["percent_mapped"])
tag = os.path.basename(runs).replace("runs_", "").replace(".tsv", "") + "_" + "".join(layers)
with open(f"{work}/{tag}_gene_counts.tsv", "w") as f:
    f.write("gene_id\tgene_name\tbiotype\t" + "\t".join(m["sample"] + "|" + m["run"] for m in meta) + "\n")
    for g in sorted(counts):
        f.write("\t".join(g) + "\t" + "\t".join(str(int(round(counts[g][m["run"]]))) for m in meta) + "\n")
with open(f"{work}/{tag}_sample_info.tsv", "w") as f:
    f.write("run\tsample\tgroup\trep\tlayer\treads_processed\tpercent_mapped\n")
    for m in meta: f.write("\t".join([m["run"], m["sample"], m["group"], m["rep"], m["layer"], str(info[m["run"]][0]), "%.2f" % info[m["run"]][1]]) + "\n")
print("wrote", f"{work}/{tag}_gene_counts.tsv", len(counts), "genes x", len(meta), "samples")
PY
echo "Done. Send back: work/*_gene_counts.tsv, work/*_sample_info.tsv, work/ref/*/md5_reference.txt, work/logs/"
