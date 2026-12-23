# Read quality and trimming reports, one per project (nicotine side, 2026-11-20)

Made for the supervisor's request of 2026-11-20 ("FastQC results for every project; trimming details; did the data have adapters?").

| File | Content |
|---|---|
| `<project>_QC_report.pdf` | Page 1: before v after trimming (figure below). Pages 2 on: the MultiQC report of the fastp output (general statistics per sample, filtered reads, insert size, per-position quality, GC and N content). The PDF shows the first tab of each MultiQC plot (read 1, before filtering). |
| `<project>_fastp_QC.html` | The same MultiQC report, interactive (open in a browser; every plot has tabs for read 1 / read 2, before / after filtering). |
| `<project>_before_after_trim.png` | Page 1 as an image. |

Projects: PRJDB17923 (12 runs), PRJNA1175674 = smokingMouse (47), PRJNA1533848 (42), PRJNA342656 (12), PRJNA873087 (15).

How they were made (from the fastp JSON saved for every sample in `results/samples/<run>/fastp.json`; no new run on the reads):
- Page 1: `python New_start/03_nicotine/kaggle/fastp_before_after.py` (writes `<project>_before_after_trim.pdf/.png`).
- MultiQC 1.35 on the fastp JSON of each project (sample names = "Sample (Run)"), printed to PDF with Chromium (A4 landscape).
- `<project>_QC_report.pdf` = page 1 followed by the MultiQC PDF (pypdf).

fastp computes, on the raw reads and again on the trimmed reads, the same per-position metrics that FastQC reports (mean quality,
base / GC / N content, duplication, overrepresented sequences, adapters). FastQC itself was not run. To run it, the raw FASTQ
(about 610 GB) would have to be downloaded again on Kaggle.

Main points (details: `../fastp_trimming_summary.md`, per sample: `../fastp_trimming_per_sample.tsv`):
- Adapters were found in every project and cut by fastp. Reads with an adapter cut (median): PRJDB17923 2.6 %, smokingMouse 39.5 %,
  PRJNA1533848 5.3 %, PRJNA342656 1.0 %, PRJNA873087 4.4 %.
- Adapter type: Illumina TruSeq (PRJDB17923, smokingMouse, PRJNA342656); MGI/BGI (PRJNA1533848); PRJNA873087 no sequence named
  (cut by read-pair overlap analysis).
- Reads kept after trimming and filtering: 95-100 % in every sample. Lowest: PRJNA342656 (HiSeq 2000, oldest data), 94.8-97.7 %.
- Quality before trimming: mean Phred above 28 along the whole read in every project; the 3' end of the reads of PRJNA342656 is the
  weakest (about 30-33) and improves after trimming.
- PRJNA873087: every base has quality 30 in the deposited files (the quality values were replaced by one fixed value before the
  upload), so the per-position quality of this project cannot be judged; GC and N content are normal.
