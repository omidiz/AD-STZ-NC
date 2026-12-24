# Human arm, stage 2: how to run it on Kaggle

The work is split into **14 notebooks**. All of them can be started at the same time, as many at once as Kaggle allows. Each notebook
waits by itself for the data it needs: it checks GitHub every 2 minutes. The last notebook of a group to finish merges the group's
parts. Results are pushed to the branch `claude/optimistic-wright-0ydy29`, authored as Hossein Omidi.

No expression values are opened in this stage. The scripts read only search hits, sample records, file lists and the header rows of
matrix files.

## Settings (every notebook)

- **Accelerator:** None (CPU, 4 cores).
- **Internet:** On.
- **Secrets** (Add-ons → Secrets):
  - `GITHUB_AD`, the GitHub token: required.
  - `NCBI_API_KEY`: optional but recommended. A free key from an NCBI account (Account settings → API Key Management) raises the NCBI limit from 3 to 10 requests per second.
- Run with **Save Version → Save & Run All (Commit)**.

Speed. The work is network-bound: the limit is how many requests per second each server allows, not the CPU. Inside a notebook:

- 8 requests run at a time (`WORKERS=8`), each host at its own allowed rate;
- the merged samples are classified on 4 processes (`CPUS=4`).

Running several notebooks at the same time is what shortens the run.

## Cell 1 (the same in all notebooks)

```python
import os, subprocess
from kaggle_secrets import UserSecretsClient
sec = UserSecretsClient()
tok = sec.get_secret("GITHUB_AD")
try:
    os.environ["NCBI_API_KEY"] = sec.get_secret("NCBI_API_KEY")
except Exception:
    print("no NCBI_API_KEY secret: NCBI at 3 requests per second")
os.makedirs("/kaggle/temp", exist_ok=True)
subprocess.run(f"rm -rf /kaggle/temp/AD-STZ-NC && git clone -q --depth 50 -b claude/optimistic-wright-0ydy29 "
               f"https://x-access-token:{tok}@github.com/omidiz/AD-STZ-NC.git /kaggle/temp/AD-STZ-NC", shell=True, check=True)
print("repository ready")
```

## Cell 2 (one line per notebook)

| Group | Notebook | Cell 2 | Waits for | Time (about) |
|---|---|---|---|---|
| 1 search | `hs2-s2a-smoking` | `!ROLE=s2a PART=epmc_smoking bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | nothing | 1–2 h |
| 1 search | `hs2-s2a-ad` | `!ROLE=s2a PART=epmc_ad bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | nothing | 1–2 h |
| 1 search | `hs2-s2a-sud` | `!ROLE=s2a PART=epmc_sud bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | nothing | < 1 h |
| 1 search | `hs2-s2a-other` | `!ROLE=s2a PART=other bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | nothing | < 1 h |
| 1 search | `hs2-s2a-georel` | `!ROLE=s2a PART=georel bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | nothing | < 1 h |
| 2 re-run | `hs2-h0-0` | `!ROLE=h0 SHARD=0 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 1 | 1–2 h |
| 2 re-run | `hs2-h0-1` | `!ROLE=h0 SHARD=1 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 1 | 1–2 h |
| 2 re-run | `hs2-h0-2` | `!ROLE=h0 SHARD=2 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 1 | 1–2 h |
| 2 re-run | `hs2-h0-3` | `!ROLE=h0 SHARD=3 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 1 | 1–2 h |
| 2 re-run | `hs2-h0e` | `!ROLE=h0e bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 1 | about 1 h |
| 3 audit | `hs2-s2b-0` | `!ROLE=s2b SHARD=0 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 2 | < 1 h |
| 3 audit | `hs2-s2b-1` | `!ROLE=s2b SHARD=1 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 2 | < 1 h |
| 3 audit | `hs2-s2b-2` | `!ROLE=s2b SHARD=2 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 2 | < 1 h |
| 3 audit | `hs2-s2b-3` | `!ROLE=s2b SHARD=3 bash /kaggle/temp/AD-STZ-NC/analysis/human/stage2/run_stage2.sh` | group 2 | < 1 h |

What happens on its own:

- The last group-1 notebook to finish merges the search parts.
- The last `h0` shard merges H0.
- Whichever finishes second, the H0 merge or `h0e`, runs H0c and the Screen 1 rules.
- The last `s2b` shard merges Screen 2.

The times include no waiting. A notebook that starts before its group's input is ready waits up to 11 hours; the Kaggle limit is
12 hours per run. If Kaggle runs fewer notebooks at once than you start, start a group when the group before it is running or has
finished.

The number of shards is 4 for `h0` and `s2b`. For more shards, add `NSHARDS=6` (for example) to **every** notebook of that group and
add notebooks with SHARD up to 5.

## If something stops

- Run the same notebook again (same ROLE and PART / SHARD). Parts already pushed are kept.
- The logs are in `analysis/human/stage2/logs/`. A failed step pushes its log with "failed" in the commit message.
- The progress is visible on GitHub in `analysis/human/stage2/parts/`. A `DONE` file means the merge of that group is pushed.

## After the last group

Tell Claude in the chat. Screen 2 is then reviewed by hand in the session (`S2b_cohorts.tsv`, `S2b_overlap.tsv`, `S2b_files.tsv`),
followed by Screen 3 (papers) and the stage-2 report.
