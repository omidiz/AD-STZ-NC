# Screen 3 (paper and files) — rodent arm (protocol v1.5)

What Screen 3 checks for each record (protocol 4.1, 4.3, 6.1, 7, 8.4):
- the paper and its methods; regimen (dose as free base or salt, route, frequency, duration) and the last-dose-to-tissue interval;
- ND_tier: R-1 dependence evidence in the same cohort (self-administration, measured withdrawal signs); R-2 at least daily for >= 7 d;
  R-3 acute, < 7 d, less than daily, or CPP only;
- independent units (animal or non-overlapping pool; regions of one animal are separate cells, never extra units);
- files: raw reads, counts or CEL files; FPKM/TPM tables are not counts and are re-processed from raw reads;
- RNA quality, randomisation and blinding as reported (SYRCLE items); funding, COI statement and tobacco-industry links;
- flags (codes in s3_g1.py: FLAGS).
No expression values are opened before OSF registration (P1). Only papers, file lists, sample sheets and header rows are read.

Decisions: INCL (to the data stage after OSF) | UNC (open issue, second reviewer) | PEND (author reply) | EXCL (+ code) | LINK.
Files: s3_*.py (decisions; cells=None keeps the Screen 2 cells) -> build_screen3.py -> Screen3_Rodent, Screen3_Cells, Screen3_Summary.
Tools (caches stay outside the repo): tools/s3_find_papers.py (accession search in Europe PMC and PubMed), tools/s3_fetch_papers.py
(PubMed XML, Europe PMC metadata and open full text), tools/s3_excerpt.py (methods, funding and COI excerpts).

## Group 1 — 33 records with a nicotine or smoke cell (2026-10-29)
Result: 27 include, 3 unclear, 3 pending. Roles after Screen 3: P 10, S 10, E 10, M 3. Cells: 73.
- Unclear: PRJCA024389 (rat PVN: regimen and linked paper unverified), GSE303257 (6-OHDA rats: regimen undocumented, no paper),
  CRA016632 (VTA snRNA: dissection done batch-wise by group, so group may be confounded with batch).
- Pending (C-05): PRJCA018156 (no nicotine-naive arm described), PRJNA1521358 and PRJNA1533848 (regimen, paper, animal overlap).
- Changes from Screen 2: GSE115188 exploratory -> primary (nicotine for 10 d, R-2); PMID:41903536 -> LINK to GSE319475 (same authors);
  PMID:30504847 n resolved to 12 v 12 from the supplement sample codes; PMID:39574597 uses the deposited n (11 v 12), not the authors'
  post-QC set; CRA016632 tier R-3 (CPP only); doses given as salts noted (PMID:39289039, GSE89899, GSE319475, GSE280738).
- Tobacco-industry links (affiliation or funding): 9 of 33 — PRJCA024389, PRJCA018156, CRA007157, PRJCA074229, GSE303257,
  PRJNA1521358, PRJNA1533848 (China National Tobacco Quality Supervision & Test Center / Beijing Life Science Academy),
  GSE211983 (Yunnan Academy of Tobacco Agricultural Science), CRA016632 (Joint Research Institute of Tobacco and Health funding).

Feasibility after group 1 (primary nicotine cells that passed Screen 3; AD = Screen 2-eligible primary studies, not yet Screen 3):
- mouse whole brain: nicotine k=2 (PRJNA910147, GSE115188) v 31 AD studies — the only overlap cell with k=2 on the nicotine side;
- mouse FCX 1 v 10; mouse PFC 1 v 6 (the only nicotine study is tobacco-linked); mouse mPFC 1 v 2; rat HIP 1 v 6;
- mouse NAc k=2 (repeated and withdrawal) but no primary AD study in mouse NAc.

## Open items
- [ ] Researcher: pre-specified sensitivity analysis without tobacco-industry-linked studies (proposal D-25). It removes the only
      mouse PFC nicotine study and the only rat self-administration (R-1) study.
- [ ] Researcher: tier rule for (a) < 7 d exposure with precipitated withdrawal (GSE280738) and (b) 5 d/wk schedules
      (PMID:39574597, GSE142400) (proposal D-26). Current labels are conservative.
- [ ] Contacts: ask the C-05 group about PRJCA024389; optional note to C-18 (GSE319475 found; withdrawal testing of the sequenced mice).
- [ ] Second reviewer: all group 1 decisions.
- [ ] Group 2: 55 AD records in tissues that also have a primary nicotine study; group 3: the remaining AD records.
