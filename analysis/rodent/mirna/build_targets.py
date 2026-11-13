"""miRNA-target table for the miRNA layer (protocol 9.12, layer A), kept in the repository so that a run needs no download.
Source: DIANA-TarBase v9, mouse (experimentally supported miRNA-gene interactions;
https://dianalab.e-ce.uth.gr/tarbasev9/data/Mus_musculus_TarBase-v9.tsv.gz, downloaded 2026-11-13).
The protocol names multiMiR with miRTarBase / TarBase; miRTarBase now needs a sign-in, so TarBase is read directly (change recorded
2026-11-13). Rows kept: confidence = 1, negative regulation (the miRNA lowers its target), primary interaction group.
One row per miRNA x gene symbol (gene map of ref/): number of supporting rows, whether an experiment in brain tissue or neurons
supports it, and whether a low-throughput method (reporter assay, Western blot, qPCR, ELISA) supports it.
Run:  python analysis/rodent/mirna/build_targets.py <folder with the downloaded file>
Output: targets_mouse_tarbase9.tsv.gz and MANIFEST.tsv."""
import gzip, hashlib, os, sys
from datetime import date
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"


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
    pd.DataFrame([{"File": os.path.basename(out), "Source": "DIANA-TarBase v9, Mus musculus", "Rows_source": n0, "Pairs": len(T), "miRNAs": T.mirna.nunique(),
                   "Genes": T.symbol.nunique(), "Pairs_brain": int(T.brain.sum()), "Pairs_low_throughput": int(T.low_throughput.sum()),
                   "Built": str(date.today()), "SHA256": hashlib.sha256(open(out, "rb").read()).hexdigest()}]).to_csv(HERE + "MANIFEST.tsv", sep="\t", index=False)
    print(pd.read_csv(HERE + "MANIFEST.tsv", sep="\t").T.to_string())
    print(T.groupby("mirna").size().describe().round(0).to_string())


if __name__ == "__main__":
    sys.exit(main())
