"""C10b - module-level route (protocol 9.3: used when F1 finds fewer than about 10 shared genes in a pair; reported under this
separate label): are the AD-model co-expression modules of C10 shifted in the nicotine signatures?
Per tissue family of the mouse (HIPPOCAMPUS, CORTEX) and per module of its reference network:
  Nicotine signatures tested: level 1 signatures of the family's tissues, the family's level-2 signatures (chronic, withdrawal)
      and the whole-brain level-3 signatures.
  Statistic: mean combined Z of the module's genes minus mean Z of all other genes of the signature (competitive).
  Test: the same statistic in the permuted nicotine signatures of C5c / C8c (nicotine labels permuted inside the covariate
      blocks, so the gene-gene correlation inside a module is kept); two-sided p = (1 + permuted |stat| >= observed) / (B + 1);
      BH over modules x signatures inside a family and level.
  AD side (from C10): eigengene difference AD model v control in the reference cohort (BH over modules), preservation in the
      test cohorts. Descriptive: the module's mean Z in the family's 'AD-all' signature of level 2.
  Shared module = AD-associated (BH < 0.05) and preserved, and nicotine BH < 0.05; direction pattern from the two signs.
  Annotation: KEGG pathways and hallmark sets over-represented in the module (hypergeometric, universe = network genes, BH).
Run (Kaggle / server), from the repository root, after C10 and C5c:   python analysis/rodent/C10b_module_overlap.py
Outputs (commit): analysis/rodent/C10b_module_overlap.tsv and C10b_module_annotation.tsv."""
import importlib.util, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.argv = [a for a in sys.argv if a != "--level"]
spec = importlib.util.spec_from_file_location("c8c", HERE + "C8c_rrho.py"); C8c = importlib.util.module_from_spec(spec); spec.loader.exec_module(C8c)
C7 = C8c.C7
NET = os.path.expanduser("~/ndad_data/network")
NIC_TISSUES = {f: C7.FAMILY[f]["NIC"] for f in ("HIPPOCAMPUS", "CORTEX")}


def main():
    Mo = pd.read_csv(HERE + "C10_modules.tsv", sep="\t")
    sets = pd.read_csv(HERE + "genesets/sets_mouse.tsv.gz", sep="\t", dtype=str)
    sets = sets[sets.collection.isin(["KEGG", "HALLMARK"])]
    rows, ann = [], []
    for fam in Mo.Family.unique():
        G = pd.read_csv(os.path.join(NET, fam + "_genes.tsv.gz"), sep="\t")
        G = G[G.module != 0]
        members = {f"{fam}_M{m}": set(g.gene) for m, g in G.groupby("module")}
        universe = set(pd.read_csv(os.path.join(NET, fam + "_genes.tsv.gz"), sep="\t").gene)
        # annotation of the modules
        for mod, genes in members.items():
            res = []
            for (col, sid, name), s in sets.groupby(["collection", "set_id", "name"]):
                S = set(s.symbol) & universe
                if len(S) < 10:
                    continue
                k = len(S & genes)
                res.append((col, name, k, len(S), stats.hypergeom.sf(k - 1, len(universe), len(S), len(genes))))
            A = pd.DataFrame(res, columns=["collection", "name", "overlap", "set_size", "P"])
            A["FDR"] = stats.false_discovery_control(A.P, method="bh")
            A = A[A.FDR < 0.05].sort_values("P").head(5)
            ann.append({"Family": fam, "Module": mod, "Genes": len(genes),
                        "Top_sets": "; ".join(f"{r.name} ({r.overlap}/{r.set_size})" for r in A.itertuples()) or "(no set at BH < 0.05)"})
        # nicotine signatures of the three levels
        for L, sfx in ((1, ""), (2, "_L2"), (3, "_L3")):
            if not os.path.exists(HERE + f"C7_signatures{sfx}.tsv"):
                continue
            S = pd.read_csv(HERE + f"C7_signatures{sfx}.tsv", sep="\t", dtype=str).fillna("")
            K = pd.read_csv(HERE + f"C7_cells{sfx}.tsv", sep="\t", dtype=str).fillna("")
            meta = os.path.expanduser("~/ndad_data/meta" + sfx)
            S = S[S.Species == "mouse"]
            nic = S[(S.Arm == "NIC") & (S.Tissue.isin(NIC_TISSUES[fam]) if L == 1 else S.Tissue == (fam if L == 2 else "BRAIN"))]
            adall = None
            if L == 2 and len(S[(S.Signature == f"mouse__{fam}__AD__AD-all")]):
                adall = pd.read_csv(os.path.join(meta, f"mouse__{fam}__AD__AD-all.tsv.gz"), sep="\t").dropna(subset=["FDR"]).set_index("symbol").Z
            block = []
            for n in nic.itertuples():
                z = pd.read_csv(os.path.join(meta, n.Signature + ".tsv.gz"), sep="\t").dropna(subset=["FDR"]).set_index("symbol").Z
                ZP, _ = C8c.perm_signature(K[(K.Signature == n.Signature) & (K.Used == "yes")], "mouse", list(z.index))
                zv = z.values
                for mod, genes in members.items():
                    inm = z.index.isin(genes)
                    if inm.sum() < 20:
                        continue
                    stat = zv[inm].mean() - zv[~inm].mean()
                    row = {"Family": fam, "Module": mod, "Level": L, "Nicotine_signature": n.Signature, "k_nic": n.k, "Genes_in_signature": int(inm.sum()),
                           "Diff_meanZ": round(float(stat), 4)}
                    if ZP is not None:
                        sp = np.nanmean(ZP[inm], axis=0) - np.nanmean(ZP[~inm], axis=0)
                        sp = sp[~np.isnan(sp)]
                        row.update({"n_perm": len(sp), "Perm_q025": round(float(np.quantile(sp, 0.025)), 4), "Perm_q975": round(float(np.quantile(sp, 0.975)), 4),
                                    "P_perm": (1 + int((np.abs(sp) >= abs(stat)).sum())) / (len(sp) + 1)})
                    block.append(row)
            B = pd.DataFrame(block)
            if len(B) and "P_perm" in B:
                ok = B.P_perm.notna()
                B.loc[ok, "FDR"] = stats.false_discovery_control(B.loc[ok, "P_perm"], method="bh")
            rows.append(B)
            print(f"{fam} level {L}: {nic.shape[0]} nicotine signatures x {len(members)} modules; permutation p < 0.05: "
                  f"{int((B.get('P_perm', pd.Series(dtype=float)) < 0.05).sum())}; BH < 0.05: {int((B.get('FDR', pd.Series(dtype=float)) < 0.05).sum())}", flush=True)
        if adall is not None:  # descriptive: where the module lies in the family's AD-all signature
            for a in ann:
                if a["Family"] == fam:
                    inm = adall.index.isin(members[a["Module"]])
                    a["AD_all_meanZ"] = round(float(adall.values[inm].mean()), 3) if inm.sum() else np.nan
    R = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    R = R.merge(Mo[["Module", "Genes", "t_ref", "FDR_ref", "AD_associated", "Preserved", "Preserved_in", "Tests"]], on="Module", how="left")
    if len(R) and "FDR" in R:
        R["Shared"] = np.where(R.AD_associated & R.Preserved & (R.FDR < 0.05), np.where(np.sign(R.Diff_meanZ) == np.sign(R.t_ref), "same direction", "opposite"), "")
    R.to_csv(HERE + "C10b_module_overlap.tsv", sep="\t", index=False)
    pd.DataFrame(ann).merge(Mo[["Module", "t_ref", "FDR_ref", "AD_associated", "Preserved"]], on="Module", how="left") \
        .to_csv(HERE + "C10b_module_annotation.tsv", sep="\t", index=False)
    n_sh = int((R.get("Shared", pd.Series(dtype=str)) != "").sum()) if len(R) else 0
    print(f"\nmodule x nicotine-signature tests: {len(R)}; shared modules (AD-associated, preserved, nicotine BH < 0.05): {n_sh}")
    print(f"Written: {HERE}C10b_module_overlap.tsv and C10b_module_annotation.tsv")


if __name__ == "__main__":
    sys.exit(main())
