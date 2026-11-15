"""C4e - gene symbol of every row of every cell table, written next to the data, for the gene-set tests of C5 (camera needs the
gene sets as rows of the expression table). Same mapping as C7 (C7_signatures.to_symbol: symbols, synonyms, Ensembl, Entrez,
accessions, composite IDs). Run after C4a-C4d and before C5.
Run (Kaggle / server), from the repository root:   python analysis/rodent/C4e_gene_symbols.py
Output per cell: ~/ndad_data/cells/<cell>/symbols.tsv (gene, symbol; unmapped rows left out) and species.txt (mouse / rat)."""
import importlib.util, os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
spec = importlib.util.spec_from_file_location("c7", HERE + "C7_signatures.py"); C7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C7)


def main():
    C = C7.cell_table(); sp_of = dict(zip(C.Cell_id, C.Sp))
    n = 0
    for cid in sorted(os.listdir(C7.CELLS)):
        d = os.path.join(C7.CELLS, cid)
        f = next((os.path.join(d, x) for x in ("counts.tsv.gz", "values.tsv.gz") if os.path.exists(os.path.join(d, x))), None)
        if f is None or cid not in sp_of:
            continue
        ids = pd.read_csv(f, sep="\t", usecols=[0], dtype=str).iloc[:, 0].dropna().astype(str)
        T = pd.DataFrame({"gene": ids.values, "symbol": C7.to_symbol(ids.values, C7.gene_map(sp_of[cid])[0])}).dropna()
        T.to_csv(os.path.join(d, "symbols.tsv"), sep="\t", index=False)
        with open(os.path.join(d, "species.txt"), "w") as h:
            h.write(sp_of[cid] + "\n")
        n += 1
    print(f"symbols written for {n} cells")


if __name__ == "__main__":
    sys.exit(main())
