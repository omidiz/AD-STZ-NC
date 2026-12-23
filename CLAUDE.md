# Repository rules

- Everything in this repository is in English: code, comments, reports, tables, README files, commit messages, search queries,
  screening decisions, decision logs and notes. Farsi is used only in the chat with the user. (Rule set by the repository owner on
  2026-12-23. Files with `_FA` / `_fa` in their names predate this rule; see `TRANSLATION_TODO.md`.)
- Heavy or long-running work (bulk downloads, metadata harvesting over many records, FASTQ processing, DE and any other
  computation) runs in Kaggle notebooks, not in the Claude session. The session writes the scripts and an English step list
  (e.g. `analysis/human/stage2/KAGGLE_STEPS.md`); the notebook clones the branch, runs the script and pushes the outputs.
  Only short checks run in the session.
- Commits are authored by Hossein Omidi (also commits pushed from Kaggle); no AI attribution anywhere.
