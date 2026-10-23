# M3 Step 2: FASTQ → gene counts (GSE47474 rat, PRJNA1533848 mouse)

## What to check on the university server
| Need | Minimum | Comfortable |
|---|---|---|
| OS | Linux x86_64 | — |
| CPU cores | 4 | 8–16 |
| RAM | 16 GB (no decoys) | 32 GB (with `DECOYS=1`) |
| Free disk in the work folder | 60 GB (the script deletes each run after quantification) | 150 GB |
| Internet | outbound HTTPS to `ftp.ensembl.org`, `*.ncbi.nlm.nih.gov` (SRA) | — |
| Software | conda/mamba, **or** permission to download binaries into your home directory | — |
| Runtime | can run for several hours (`screen`/`tmux`, `nohup`, or a SLURM job) | — |

## Install (choose one)
```bash
# A) conda / mamba
conda create -n m3 -c conda-forge -c bioconda sra-tools=3.1.1 "salmon>=1.10" python=3.11 -y
conda activate m3

# B) no conda: prebuilt binaries in your home directory
wget https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz
wget https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.1.1/sratoolkit.3.1.1-ubuntu64.tar.gz
tar xzf salmon-1.10.0_linux_x86_64.tar.gz && tar xzf sratoolkit.3.1.1-ubuntu64.tar.gz
export PATH=$PWD/salmon-latest_linux_x86_64/bin:$PWD/sratoolkit.3.1.1-ubuntu64/bin:$PATH
```

## Run (Layer A first)
```bash
cd fastq_pipeline
THREADS=8 bash run_fastq_to_counts.sh runs_GSE47474_rat.tsv rat A            # 24 runs (12 Nic v 12 Sal), ~50-60 GB downloaded
THREADS=8 bash run_fastq_to_counts.sh runs_PRJNA1533848_mouse.tsv mouse A    # 10 runs (5 N v 5 S), ~42 GB downloaded
# later, Layer B:
THREADS=8 bash run_fastq_to_counts.sh runs_GSE47474_rat.tsv rat B            # HIV-1Tg 12 v 12
THREADS=8 bash run_fastq_to_counts.sh runs_PRJNA1533848_mouse.tsv mouse B    # withdrawal 5 NW v 6 SW
```
- The script is **resumable**. If it stops, run the same command again; finished runs are skipped.
- On a SLURM cluster, wrap each command in `sbatch --cpus-per-task=8 --mem=32G --time=12:00:00 --wrap "..."`.

## Send back
- `work/*_gene_counts.tsv` (gene × sample integer counts)
- `work/*_sample_info.tsv` (reads processed, % mapped)
- `work/ref/*/md5_reference.txt`
- `work/logs/`

Do **not** send the `quant/` folders. They are large and not needed.

## Fixed settings (for the SAP/provenance)
- **Reference:** Ensembl release 112 cDNA + ncRNA. Rat mRatBN7.2; mouse GRCm39.
- **Index:** salmon k = 31; decoys optional (`DECOYS=1`).
- **Quantification:** `salmon quant -l A --validateMappings --seqBias --gcBias`.
- **Gene counts:** NumReads summed over transcripts per Ensembl gene and rounded. This is the standard input for DESeq2/edgeR, equivalent to tximport `countsFromAbundance="no"`.
- **Not done here:** no filtering or normalisation, and no DE.
