# Human arm, stage 2: how to run it on Kaggle

Three notebooks, run **one after the other**. Each must finish before the next one starts, because each one uses what the
previous one pushed. Every notebook uses these settings:

- **Accelerator:** None (CPU only).
- **Internet:** On.
- **Secrets:** `GITHUB_TOKEN` active (Add-ons → Secrets), as in the earlier notebooks.
- Run with **Save Version → Save & Run All (Commit)**, so the log is kept.

Results are pushed to the branch `claude/optimistic-wright-0ydy29`, authored as Hossein Omidi. No expression values are opened in
this stage: the scripts read only search hits, sample records, file lists and the header rows of matrix files.

## Cell 1 (the same in all three notebooks)

```python
import os, subprocess
from kaggle_secrets import UserSecretsClient
tok = UserSecretsClient().get_secret("GITHUB_TOKEN")
os.makedirs("/kaggle/temp", exist_ok=True)
subprocess.run(f"rm -rf /kaggle/temp/AD-STZ-NC && git clone -q --depth 50 -b claude/optimistic-wright-0ydy29 "
               f"https://x-access-token:{tok}@github.com/omidiz/AD-STZ-NC.git /kaggle/temp/AD-STZ-NC", shell=True, check=True)
print("repository ready")
```

## Cell 2

| Order | Notebook | Cell 2 | Time (about) | What it does |
|---|---|---|---|---|
| 1 | `human-s2-search` | `!ROLE=search bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | 2–3 h | Search completion (S2a): Europe PMC, Expression Atlas, OmicsDI, NGDC, CNGBdb, GEO SuperSeries, records handed over by the rodent screens |
| 2 | `human-s2-reclassify` | `!ROLE=reclassify bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | 3–6 h | Re-runs H0, H0e and H0c with the new accessions and the classification fixes; applies the Screen 1 rules |
| 3 | `human-s2-audit` | `!ROLE=audit bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | 1–3 h | Screen 2: sample sheets, file lists, donor overlap (S2b) |

If a notebook stops before the end (12-hour limit or a network failure), run the same notebook again. The steps that finished have
already been pushed.

## After the three notebooks

Tell Claude in the chat. Screen 2 is then reviewed by hand in the session (`S2b_cohorts.tsv`, `S2b_overlap.tsv`, `S2b_files.tsv`),
followed by Screen 3 (papers) and the stage-2 report.
