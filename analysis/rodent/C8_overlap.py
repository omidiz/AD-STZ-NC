"""C8 - F1 gene-wise overlap of the nicotine and AD-model signatures in the same species and tissue (protocol 9.3).
For each pair (nicotine paradigm signature x AD model-class signature, same species and tissue code):
  conjunction p = max(P_nicotine, P_AD) (two-sided p of the C7 combined Z); BH over the genes in both signatures
  (primary), BY as the conservative sensitivity analysis. A gene with BH-FDR < 0.05 has evidence E1.
  Direction pattern from the two signs: up/up, down/down (concordant) or up/down, down/up (discordant).
  Spearman correlation of the two combined Z over all shared genes (descriptive).
  Fewer than about 10 E1 genes -> the pair is marked for the pre-specified module-level fallback (WGCNA, later step).
Run (Kaggle / server), from the repository root:   python analysis/rodent/C8_overlap.py            [--level 2 | --level 3]
  --level reads the level-2 / level-3 signatures of C7 and writes C8_overlap_L2.tsv, C8_E1_genes_L2.tsv (same for 3).
Outputs: ~/ndad_data/overlap/<pair>.tsv.gz ; analysis/rodent/C8_overlap.tsv and C8_E1_genes.tsv (commit both).
DESeq2 sensitivity (after C7 --de deseq2):           python analysis/rodent/C8_overlap.py --de deseq2
  -> analysis/rodent/C8_overlap_deseq2.tsv and C8_E1_genes_deseq2.tsv."""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
DE = sys.argv[sys.argv.index("--de") + 1] if "--de" in sys.argv else "voom"  # voom (primary) | deseq2 (sensitivity)
LEVEL = int(sys.argv[sys.argv.index("--level") + 1]) if "--level" in sys.argv else 1  # 2, 3: secondary levels of C7 (voom only)
SFX = ("" if DE == "voom" else "_" + DE) + ("" if LEVEL == 1 else f"_L{LEVEL}")
META = os.path.expanduser("~/ndad_data/meta" + SFX)
OUT = os.path.expanduser("~/ndad_data/overlap" + SFX)


def main():
    os.makedirs(OUT, exist_ok=True)
    S = pd.read_csv(HERE + f"C7_signatures{SFX}.tsv", sep="\t", dtype=str).fillna("")
    rows, e1 = [], []
    for (sp, tis), g in S.groupby(["Species", "Tissue"]):
        for n in g[g.Arm == "NIC"].itertuples():
            for a in g[g.Arm == "AD"].itertuples():
                N = pd.read_csv(os.path.join(META, n.Signature + ".tsv.gz"), sep="\t").dropna(subset=["FDR"])
                A = pd.read_csv(os.path.join(META, a.Signature + ".tsv.gz"), sep="\t").dropna(subset=["FDR"])
                M = N.merge(A, on="symbol", suffixes=("_nic", "_ad"))
                if not len(M):
                    continue
                M["human"] = M.human_nic.fillna(M.human_ad)
                M["P_conj"] = np.maximum(M.P_nic, M.P_ad)
                M["FDR_conj"] = stats.false_discovery_control(M.P_conj, method="bh")
                M["FDR_conj_BY"] = stats.false_discovery_control(M.P_conj, method="by")
                M["pattern"] = np.where(M.Z_nic > 0, "up", "down") + "/" + np.where(M.Z_ad > 0, "up", "down")
                M["concordant"] = np.sign(M.Z_nic) == np.sign(M.Z_ad)
                pair = f"{n.Signature}__x__{a.Class}".replace("/", "-")
                M[["symbol", "human", "Z_nic", "P_nic", "Z_ad", "P_ad", "P_conj", "FDR_conj", "FDR_conj_BY", "pattern", "concordant"]] \
                    .sort_values("P_conj").to_csv(os.path.join(OUT, pair + ".tsv.gz"), sep="\t", index=False, compression="gzip")
                hit = M[M.FDR_conj < 0.05]
                rho = stats.spearmanr(M.Z_nic, M.Z_ad).statistic if len(M) > 2 else np.nan
                rows.append({"Pair": pair, "Species": sp, "Tissue": tis, "Nicotine": n.Class, "AD_class": a.Class,
                             "k_nic": n.k, "k_ad": a.k, "Shared_genes": len(M), "E1_BH": len(hit),
                             "E1_concordant": int(hit.concordant.sum()), "E1_discordant": int((~hit.concordant).sum()),
                             "E1_BY": int((M.FDR_conj_BY < 0.05).sum()), "Spearman_Z": round(float(rho), 3),
                             "Fallback_module_level": len(hit) < 10})
                for r in hit.itertuples():
                    e1.append({"Pair": pair, "symbol": r.symbol, "human": r.human, "Z_nic": round(r.Z_nic, 3), "Z_ad": round(r.Z_ad, 3),
                               "FDR_conj": r.FDR_conj, "FDR_conj_BY": r.FDR_conj_BY, "pattern": r.pattern})
                print(f"{pair:70s} shared={len(M):6d}  E1={len(hit):4d}  rho={rho:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(HERE + f"C8_overlap{SFX}.tsv", sep="\t", index=False)
    pd.DataFrame(e1).to_csv(HERE + f"C8_E1_genes{SFX}.tsv", sep="\t", index=False)
    print(f"\nWritten: {HERE}C8_overlap{SFX}.tsv ({len(rows)} pairs) and C8_E1_genes{SFX}.tsv ({len(e1)} gene rows; DE = {DE})")


if __name__ == "__main__":
    sys.exit(main())
