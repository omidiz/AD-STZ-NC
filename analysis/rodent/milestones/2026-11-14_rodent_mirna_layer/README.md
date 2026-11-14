# Rodent arm, state after the run of 2026-11-14 (commit 2a634e5)

A frozen copy of the figures (`figures/`, open `figures/README.md`) and of the result tables (`tables/`) of that run.

New in this run: the miRNA layer (protocol 9.12).
- Layer A (C11: `tables/C11_mirna_targets.tsv`, `C11_mirna_calls.tsv`, `C11_mirna_summary.tsv`; figures 15): miRNAs whose
  experimentally supported targets (DIANA-TarBase v9) are over-represented in the modules of the AD-model networks, tested inside one
  target-mapping experiment. Outcome: 54 miRNA x module calls in 32,420 tests; 1 call in two experiments, 1 in a brain experiment.
  The first version of the test (pooled experiments, run of 2026-11-13) was replaced after its results were seen: its calls followed
  the cell type of the source experiment.
- Layer B (C4f, C12: `tables/C4f_mirna_cells.tsv`, `C12_mirna_cells.tsv`, `C12_mirna_signatures.tsv`, `C12_mirna_meta.tsv.gz`,
  `C12_mirna_pairs.tsv`, `C12_mirna_shared.tsv`, `C12_mirna_module_link.tsv`; figure 16): miRNA expression signatures from 34 cells
  (11 nicotine, 23 AD-model; 8 cells of the inventory have no processed table).
  Outcome: AD models - hippocampus family (k = 10) 71 miRNAs and cortex family (k = 7) 27 miRNAs at BH < 0.05, led by miR-146a-5p,
  miR-155-5p and miR-142a-5p (up) and miR-128-3p (down, amyloid). Nicotine - chronic 0 (k = 1), withdrawal 11 (k = 2).
  Nicotine x AD: 7 pairs, Spearman rho between -0.02 and +0.07, no shared miRNA.
  Link to layer A: of the 18 calls for AD-associated modules, 5 miRNAs change in the AD models in the direction opposite to their
  module (miR-23a-3p, miR-19b-3p, miR-26b-5p, miR-151-3p, miR-142a-5p; all higher, modules lower), 1 in the same direction, 12 not.
  One cell is flagged MANY_DE and kept (GSE129053__c1, rat).
- Module membership of every gene is now kept in the repository (`tables/network/`).
Everything else is as in `../2026-11-13_rodent_network_modules/`.
