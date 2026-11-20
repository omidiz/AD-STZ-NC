# Trimming and read quality (fastp 1.4.0), per project

Command per sample (Kaggle, 4 threads): `fastp -w 4 -i R1 [-I R2 --detect_adapter_for_pe] -o ... -j fastp.json`.
Settings = fastp defaults: adapters detected automatically (single-end: by sequence analysis of the first reads; paired-end: by the overlap
of the two reads plus `--detect_adapter_for_pe`); a read is discarded if > 40 % of its bases are below Q15, if it has > 5 N, or if it is
shorter than 15 bases after trimming; poly-G tails trimmed automatically for NovaSeq / NextSeq data. No hard clipping of read ends.
Per-sample values: `fastp_trimming_per_sample.tsv` (from the fastp.json of every sample in results/samples/).

| Project | Samples | Layout | Reads (median, M) | Reads kept (min / median) | Q30 before -> after | Reads with adapter trimmed (median / max) | Adapter detected | Duplication | GC |
|---|---|---|---|---|---|---|---|---|---|
| PRJDB17923 | 12 | single-end 101 bp | 23.7 | 99.85 / 99.88 % | 95.6 -> 95.6 % | 2.6 / 5.7 % | Illumina TruSeq (AGATCGGAAGAGCACACGTCTGAACTCCAGTCA) | 57 % (single-end) | 51 % |
| PRJNA1175674 (smokingMouse) | 47 | paired-end 151 bp | 76.5 | 96.8 / 99.1 % | 94.1 -> 95.0 % | 39.5 / 45.7 % | Illumina TruSeq (R1 ...CACGTCTGAACTCCAGTCA, R2 ...CGTCGTGTAGGGAAAGAGTGT) | 17 % | 49 % |
| PRJNA1533848 | 42 | paired-end 150 bp | 44.4 | 100.0 / 100.0 % | 90.2 -> 90.3 % | 5.3 / 6.9 % | MGI/BGI (AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA) | 2 % | 49 % |
| PRJNA342656 | 12 | paired-end 100-102 bp | 62.1 | 94.8 / 97.0 % | 91.1 -> 92.6 % | 1.0 / 2.1 % | Illumina TruSeq (5 samples); overlap-based, no sequence named (7) | 8 % | 51 % |
| PRJNA873087 | 15 | paired-end 150 bp (mean 141) | 47.7 | 99.99 / 99.99 % | 100 -> 100 % | 4.4 / 5.1 % | overlap-based, no sequence named | 21 % | 50 % |

Notes:
- Adapters were present in every project; the largest share in smokingMouse (about 40 % of the reads, i.e. many inserts shorter than
  151 bp; mean length 151 -> 139 bp after trimming). Trimming removed few reads (0-5 %), so it did not discard a large part of any library.
- PRJNA873087: Q30 = 100 % and a mean read length below 150 before trimming: the deposited reads were already filtered and trimmed
  ("clean data" of the sequencing provider). Every base has quality 30, i.e. the quality values were replaced by one fixed value
  before the upload, so the per-position quality of this project cannot be judged.
- PRJNA1533848 carries MGI/BGI adapters although the instrument in SRA is "Illumina NovaSeq 6000"; fastp detected and removed them.
- Lowest retention: PRJNA342656 (oldest data, HiSeq 2000): 94.8-97.7 % of reads kept.
