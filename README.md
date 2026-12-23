# STZ × Nicotine: hippocampal transcriptomic signatures (pre-registered systematic review with re-analysis)

This project compares hippocampal transcriptomic signatures of ICV-streptozotocin (a sporadic AD model) with those of direct repeated nicotine exposure in mouse and rat. The protocol is v5.2, and the step-by-step guide is Steps-P v1.2.

**Current stage:** M3 (technical audit and SAP). No differential expression, meta-analysis or F1/F2 result has been produced. The SAP is not locked.

## Layout
| Path | Content |
|---|---|
| `protocol/` | Master Protocol v5.2 and Steps-P v1.2 (PDF), the consistency review, and HTML sources with the renderer (`node render.js master.html out.pdf "<footer>"`) |
| `inventory/M2a_Dataset_Inventory_19.xlsx` | **Current** dataset inventory. Sheets: Candidate_Datasets (layers A/B/C/Exclude/Pending), Search_Log, Contact_Log, Feasibility_Matrix, Decision_Log, Change_Log |
| `inventory/archive/` | Inventory versions v10–v18 (v16 was renamed v17) |
| `contacts/` | Author data-request texts (`Author_Emails_*.md`) and the live contact log `contact_log.tsv` (C-01 to C-22), written to the Contact_Log sheet of `inventory/ND-AD_Inventory_v1.xlsx` by `build_contact_log.py` |
| `M2b/` | Search and verification scripts, raw search exports, and evidence files (e.g. the PRJNA910147 tissue-marker check) |
| `M3/` | Step-1 QC report, D-10 decision, QC script (`m3_qc.py`), design files, QC JSON, the public count matrices used (`data/`), and the FASTQ → counts pipeline (`fastq_pipeline/`) |
| `tools/` | Small helper scripts |
| `archive/user_inputs/` | Files supplied by the researcher during the work (earlier protocol drafts, search workbooks, audit package) |

## Reproduce M3 step-1 QC
```bash
pip install pandas numpy openpyxl
python3 -I M3/m3_qc.py GSE281803 M3/data/GSE281803/GSE281803_9FineRawcounts.txt.gz M3/design/GSE281803.json
python3 -I M3/m3_qc.py GSE137782 M3/data/GSE137782/GSE137782_wt-veh-vs-stz-protein-coding-gene-counts.csv.gz M3/design/GSE137782.json
python3 -I M3/m3_qc.py PMID39545064 M3/data/PMID39545064/Table4.XLSX M3/design/PMID39545064.json
```
Instructions for the FASTQ step (GSE47474, PRJNA1533848) are in `M3/fastq_pipeline/README.md`.

## Not in the repository
- FASTQ/SRA files, salmon indices and per-run quantification folders.
  - Their provenance is in the run lists and the pipeline logs.
- Gene-level count tables produced from FASTQ.
  - These will be added once generated.
