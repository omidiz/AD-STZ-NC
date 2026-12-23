"""miRNA-target table for the miRNA layer (protocol 9.12, layer A), kept in the repository so that a run needs no download.
Source: DIANA-TarBase v9, mouse (experimentally supported miRNA-gene interactions;
https://dianalab.e-ce.uth.gr/tarbasev9/data/Mus_musculus_TarBase-v9.tsv.gz, downloaded 2026-11-13).
The protocol names multiMiR with miRTarBase / TarBase; miRTarBase now needs a sign-in, so TarBase is read directly (change recorded
2026-11-13). Rows kept: confidence = 1, negative regulation (the miRNA lowers its target), primary interaction group.
One row per miRNA x gene symbol (gene map of ref/): number of supporting rows, whether an experiment in brain tissue or neurons
supports it, and whether a low-throughput method (reporter assay, Western blot, qPCR, ELISA) supports it.
Second table (added 2026-11-13, after the first run of C11): the pairs of every high-throughput experiment that covers at least
MIN_MIR miRNAs and MIN_GENES genes, one row per experiment x miRNA x gene, with the experiment's tissue and cell type. C11 tests
inside an experiment, because pooled target lists carry the cell type of the experiment that supplied them.
Run:  python analysis/rodent/mirna/build_targets.py <folder with the downloaded file>
Output: targets_mouse_tarbase9.tsv.gz, targets_mouse_tarbase9_by_experiment.tsv.gz, experiments_mouse_tarbase9.tsv and MANIFEST.tsv."""
import gzip, hashlib, os, sys
from datetime import date
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
MIN_MIR, MIN_GENES = 20, 500


def main():
    d = pd.read_csv(os.path.join(sys.argv[1], "Mus_musculus_TarBase-v9.tsv.gz"), sep="\t", low_memory=False)
    n0 = len(d)
    d = d[(d.confidence == 1) & (d.regulation == "Negative") & (d.interaction_group == "primary")]
    m = pd.read_csv(HERE + "../ref/gene_map_mouse.tsv.gz", sep="\t", dtype=str).fillna("")
    key2sym = dict(zip(m.key, m.symbol))
    sym = d.gene_id.astype(str).str.upper().map(key2sym.get)
    d["symbol"] = sym.where(sym.notna(), d.gene_name.astype(str).str.upper().map(key2sym.get))
    d = d.dropna(subset=["symbol"])
    d["brain"] = d.tissue.eq("Brain") | d.cell_type.astype(str).str.contains("neuron", case=False)
    d["low"] = d.experimental_method.isin(["Luciferase Reporter Assay", "Western Blot", "qPCR", "ELISA"])
    T = d.groupby(["mirna_name", "symbol"]).agg(rows=("gene_id", "size"), brain=("brain", "max"), low_throughput=("low", "max"),
                                                 studies=("article_pubmed_id", "nunique")).reset_index().rename(columns={"mirna_name": "mirna"})
    T[["brain", "low_throughput"]] = T[["brain", "low_throughput"]].astype(int)
    out = HERE + "targets_mouse_tarbase9.tsv.gz"
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(T.sort_values(["mirna", "symbol"]).to_csv(sep="\t", index=False).encode())
    key = ["article_pubmed_id", "experimental_method", "tissue", "cell_line", "cell_type"]
    d[key[1:]] = d[key[1:]].fillna(""); d["article_pubmed_id"] = d.article_pubmed_id.fillna(0).astype(int)
    E = d.groupby(key).agg(miRNAs=("mirna_name", "nunique"), Genes=("symbol", "nunique"), brain=("brain", "max")).reset_index()
    E = E[(E.miRNAs >= MIN_MIR) & (E.Genes >= MIN_GENES)].sort_values("Genes", ascending=False).reset_index(drop=True)
    E.insert(0, "exp", ["E%02d" % (i + 1) for i in range(len(E))]); E["brain"] = E.brain.astype(int)
    X = d.merge(E[["exp"] + key], on=key)[["exp", "mirna_name", "symbol"]].drop_duplicates().rename(columns={"mirna_name": "mirna"})
    out2 = HERE + "targets_mouse_tarbase9_by_experiment.tsv.gz"
    with gzip.GzipFile(out2, "wb", mtime=0) as h:
        h.write(X.sort_values(["exp", "mirna", "symbol"]).to_csv(sep="\t", index=False).encode())
    E.to_csv(HERE + "experiments_mouse_tarbase9.tsv", sep="\t", index=False)
    print(E.to_string(index=False))
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    pd.DataFrame([{"File": os.path.basename(out), "Source": "DIANA-TarBase v9, Mus musculus", "Rows_source": n0, "Pairs": len(T), "miRNAs": T.mirna.nunique(),
                   "Genes": T.symbol.nunique(), "Pairs_brain": int(T.brain.sum()), "Pairs_low_throughput": int(T.low_throughput.sum()),
                   "Built": str(date.today()), "SHA256": sha(out)},
                  {"File": os.path.basename(out2), "Source": f"the same; {len(E)} experiments with >= {MIN_MIR} miRNAs and >= {MIN_GENES} genes", "Rows_source": n0,
                   "Pairs": len(X), "miRNAs": X.mirna.nunique(), "Genes": X.symbol.nunique(), "Pairs_brain": int(X.exp.isin(E.exp[E.brain == 1]).sum()),
                   "Pairs_low_throughput": 0, "Built": str(date.today()), "SHA256": sha(out2)}]).to_csv(HERE + "MANIFEST.tsv", sep="\t", index=False)
    print(pd.read_csv(HERE + "MANIFEST.tsv", sep="\t").T.to_string())
    print(T.groupby("mirna").size().describe().round(0).to_string())


if __name__ == "__main__":
    sys.exit(main())
