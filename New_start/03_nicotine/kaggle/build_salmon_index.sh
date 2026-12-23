#!/bin/bash
# salmon index: Ensembl 112 mouse transcriptome (cDNA + ncRNA) with the GRCm39 genome as decoy (selective alignment), k = 31, 4 threads.
# Output (/kaggle/working/salmon_index): the index and tx2gene.tsv.gz (transcript id -> gene id, from the FASTA headers).
set -u
export PATH=/kaggle/temp/tools/bin:/kaggle/temp/tenv/bin:$PATH
E=https://ftp.ensembl.org/pub/release-112/fasta/mus_musculus
W=/kaggle/temp/sref; O=/kaggle/working/salmon_index; mkdir -p $W $O
cd $W
[ -s tx.fa.gz ] || { curl -sSL --retry 5 $E/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz > c.fa.gz; curl -sSL --retry 5 $E/ncrna/Mus_musculus.GRCm39.ncrna.fa.gz > n.fa.gz;
                     cat c.fa.gz n.fa.gz > tx.fa.gz; }
[ -s genome.fa.gz ] || curl -sSL --retry 5 $E/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz > genome.fa.gz
pigz -dc genome.fa.gz | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > decoys.txt
cat tx.fa.gz genome.fa.gz > gentrome.fa.gz
pigz -dc tx.fa.gz | grep '^>' | sed -E 's/^>([^ ]+).* gene:([^ ]+).*/\1\t\2/' | gzip > $O/tx2gene.tsv.gz
rm -rf $O/idx
salmon index -t gentrome.fa.gz -d decoys.txt -i $O/idx -k 31 -p 4 > $W/salmon_index.log 2>&1; rc=$?; echo "salmon index (decoys) exit $rc"
tail -5 $W/salmon_index.log
if [ $rc -ne 0 ] || [ "$(du -sb $O | cut -f1)" -gt 19000000000 ]; then   # out of memory or too large for the Output: no decoys
  echo "decoy index failed or too large: transcriptome-only index"; rm -rf $O/idx
  salmon index -t tx.fa.gz -i $O/idx -k 31 -p 4 > $W/salmon_index_nodecoy.log 2>&1; echo "salmon index exit $?"
  echo "Ensembl 112 cDNA + ncRNA, no decoys (the decoy index did not fit); salmon 1.10.0; k = 31" > $O/README.txt
else
  echo "Ensembl 112 cDNA + ncRNA, GRCm39 genome as decoy; salmon 1.10.0; k = 31" > $O/README.txt
fi
du -sh $O $O/idx; zcat $O/tx2gene.tsv.gz | head -3
