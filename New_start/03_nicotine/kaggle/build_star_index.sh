#!/bin/bash
# STAR genome index: mouse GRCm39 primary assembly + Ensembl 112 gene annotation (GTF), 4 threads.
# A full mouse index needs about 32 GB of memory; a Kaggle notebook has about 30 GB. The suffix array is therefore sparse
# (--genomeSAsparseD 2, about 18 GB to build and to map; mapping is slightly slower, the alignments are the same).
# If the build fails or the index does not fit the 19.5 GB Output, it is built again with --genomeSAsparseD 3.
# Output (/kaggle/working/star_index): the index, the GTF (used by featureCounts) and genes.tsv.gz (gene id, name, biotype, chromosome).
set -u
export PATH=/kaggle/temp/tools/bin:/kaggle/temp/tenv/bin:$PATH
E=https://ftp.ensembl.org/pub/release-112
W=/kaggle/temp/ref; O=/kaggle/working/star_index; mkdir -p $W $O
cd $W
[ -s genome.fa ] || { curl -sSL --retry 5 $E/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz | pigz -dc > genome.fa; }
[ -s $O/genes.gtf ] || { curl -sSL --retry 5 $E/gtf/mus_musculus/Mus_musculus.GRCm39.112.gtf.gz | pigz -dc > $O/genes.gtf; }
ls -la genome.fa $O/genes.gtf
python - <<'EOF'
import re, gzip
out = gzip.open("/kaggle/working/star_index/genes.tsv.gz", "wt"); out.write("gene_id\tgene_name\tgene_biotype\tchrom\n")
for line in open("/kaggle/working/star_index/genes.gtf"):
    if line.startswith("#"): continue
    f = line.split("\t")
    if f[2] != "gene": continue
    g = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
    out.write(f"{g.get('gene_id','')}\t{g.get('gene_name', g.get('gene_id',''))}\t{g.get('gene_biotype','')}\t{f[0]}\n")
out.close()
EOF
build() {
  rm -rf $O/idx; mkdir -p $O/idx
  STAR --runMode genomeGenerate --runThreadN 4 --genomeDir $O/idx --genomeFastaFiles $W/genome.fa --sjdbGTFfile $O/genes.gtf \
       --sjdbOverhang 100 --genomeSAsparseD "$1" --limitGenomeGenerateRAM 28000000000 --outTmpDir $W/star_tmp_$1 --outFileNamePrefix $W/star_$1_
}
SPARSE=2
if ! build 2 || [ "$(du -sb $O | cut -f1)" -gt 19000000000 ]; then
  echo "sparse 2 failed or too large: building with sparse 3"; SPARSE=3; build 3
fi
echo "genomeSAsparseD = $SPARSE" > $O/README.txt
echo "GRCm39 primary assembly + Ensembl 112 GTF; STAR 2.7.11b; sjdbOverhang 100" >> $O/README.txt
du -sh $O $O/idx; ls $O/idx | head -20
