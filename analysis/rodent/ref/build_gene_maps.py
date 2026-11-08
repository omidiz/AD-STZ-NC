"""Gene-ID maps for the rodent DE tables (C6/C7): any gene ID seen in a count / array table -> the species' official symbol ->
the human one-to-one orthologue (protocol 9.7: one-to-one orthologues only).

Sources (downloaded 2026-11-07; re-run this script to refresh):
  MGI  HOM_AllOrganism.rpt  (orthology classes: mouse, rat, human), MRK_ENSEMBL.rpt (MGI -> Ensembl gene),
       MGI_EntrezGene.rpt   (MGI -> official symbol, Entrez Gene ID, synonyms),
       MRK_Sequence.rpt     (MGI -> RefSeq / Ensembl transcript and GenBank accessions; for array probes annotated by accession)
  RGD  GENES_RAT.txt        (rat symbol, NCBI Gene ID, Ensembl gene, old symbols, GenBank/RefSeq nucleotide accessions)
Keys are matched case-insensitively (upper case). A synonym or old symbol is kept only when it points to one gene and is
not itself an official symbol. Output: gene_map_mouse.tsv.gz and gene_map_rat.tsv.gz (key, key_type, symbol, human)."""
import os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
SRC = sys.argv[1] if len(sys.argv) > 1 else HERE + "src"


def one_to_one(hom, taxon):
    h = hom[hom["NCBI Taxon ID"] == "9606"]; r = hom[hom["NCBI Taxon ID"] == taxon]
    nh = h.groupby("DB Class Key").size(); nr = r.groupby("DB Class Key").size()
    keys = nh[nh == 1].index.intersection(nr[nr == 1].index)
    return dict(zip(r[r["DB Class Key"].isin(keys)].set_index("DB Class Key").loc[keys, "Symbol"],
                    h.set_index("DB Class Key").loc[keys, "Symbol"]))


def finish(rows, official, human, out):
    M = pd.DataFrame(rows, columns=["key", "key_type", "symbol"]).dropna()
    M["key"] = M.key.astype(str).str.strip().str.upper().str.replace(r"\.\d+$", "", regex=True)
    M = M[M.key != ""]
    syn = M.key_type.isin(["synonym", "old_symbol", "accession"])
    amb = M[syn].groupby("key").symbol.nunique()
    M = M[~syn | (~M.key.isin(amb[amb > 1].index) & ~M.key.isin({s.upper() for s in official}))]
    M = M.drop_duplicates(["key", "symbol"])
    M = M[~M.duplicated("key", keep=False) | M.key_type.eq("symbol")].drop_duplicates("key")
    M["human"] = M.symbol.map(human).fillna("")
    M.to_csv(HERE + out, sep="\t", index=False, compression="gzip")
    print(out, len(M), "keys;", M.symbol.nunique(), "genes;", (M.drop_duplicates("symbol").human != "").sum(), "with a 1:1 human orthologue")


def main():
    hom = pd.read_csv(f"{SRC}/HOM_AllOrganism.rpt", sep="\t", dtype=str).fillna("")
    # mouse
    eg = pd.read_csv(f"{SRC}/MGI_EntrezGene.rpt", sep="\t", header=None, dtype=str).fillna("")
    eg = eg[eg[2] == "O"]  # official markers
    ens = pd.read_csv(f"{SRC}/MRK_ENSEMBL.rpt", sep="\t", header=None, dtype=str).fillna("")
    rows = [(s, "symbol", s) for s in eg[1]]
    rows += [(e, "entrez", s) for e, s in zip(eg[8], eg[1]) if e]
    rows += [(e, "ensembl", s) for e, s in zip(ens[5], ens[1]) if e.startswith("ENSMUSG")]
    rows += [(y, "synonym", s) for ys, s in zip(eg[9], eg[1]) for y in ys.split("|") if y]
    sq = pd.read_csv(f"{SRC}/MRK_Sequence.rpt", sep="\t", dtype=str).fillna("")
    sq = sq[(sq.Status == "O") & sq["Marker Symbol"].isin(set(eg[1]))]
    for c in ("RefSeq transcript IDs", "Ensembl transcript IDs", "GenBank IDs"):
        rows += [(a, "accession", s) for ids, s in zip(sq[c], sq["Marker Symbol"]) for a in ids.split("|") if a]
    finish(rows, set(eg[1]), one_to_one(hom, "10090"), "gene_map_mouse.tsv.gz")
    # rat
    rg = pd.read_csv(f"{SRC}/GENES_RAT.txt", sep="\t", comment="#", dtype=str).fillna("")
    rows = [(s, "symbol", s) for s in rg.SYMBOL]
    rows += [(e, "entrez", s) for e, s in zip(rg.NCBI_GENE_ID, rg.SYMBOL) if e]
    rows += [(e, "ensembl", s) for es, s in zip(rg.ENSEMBL_ID, rg.SYMBOL) for e in es.split(";") if e.startswith("ENSRNOG")]
    rows += [(o, "old_symbol", s) for os_, s in zip(rg.OLD_SYMBOL, rg.SYMBOL) for o in os_.split(";") if o]
    rows += [(a, "accession", s) for ids, s in zip(rg.GENBANK_NUCLEOTIDE, rg.SYMBOL) for a in ids.split(";") if a]
    finish(rows, set(rg.SYMBOL), one_to_one(hom, "10116"), "gene_map_rat.tsv.gz")


if __name__ == "__main__":
    sys.exit(main())
