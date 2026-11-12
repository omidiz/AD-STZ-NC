# Rodent arm, state after the run of 2026-11-11 (commit e10b243)

A frozen copy of the figures (`figures/`, open `figures/README.md`) and of the result tables (`tables/`) of that run, so that later
runs, which replace `analysis/rodent/report/` and the tables, do not remove it.

Contents: 272 differential-expression analyses; signatures and nicotine x AD pairs at level 1 (primary), level 2 (tissue families)
and level 3 (whole brain); F1 (gene-wise overlap), F2 (five axes, gene sets), H1 (rank-rank overlap, permutation test), audit table.

Summary of that run: no shared gene (F1) and no shared axis (F2) at any level; H1: one pair passes BH inside level 3
(rat, chronic nicotine x ICV-STZ, rho = +0.32, permutation p = 0.005), not significant in the primary level after correction.
Gene-level tables are not in the repository: they are in the Output of that version of the Kaggle notebook AD-NC-pipeline.
