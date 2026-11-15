"""Gene sets for the pathway step (protocol 9.4: F2 five axes; GSEA on other pathways is exploratory).
Made once and kept in the repository, so a pipeline run does not depend on a download.

Collections (one table per species, gene symbols of ref/gene_map_*.tsv.gz):
  AXIS     the five axes of protocol Appendix C, as the species' own KEGG pathway (mmu / rno; the protocol lists the human maps:
           04725 cholinergic synapse, 04910 insulin signalling, 04668 TNF signalling, 00190 oxidative phosphorylation,
           04720 long-term potentiation). Rodent-only arm: the species' own map is used instead of human genes moved by
           one-to-one orthology, which loses gene families and mitochondrial genes (change recorded 2026-11-11).
  AXIS_SP  sensitivity sets: each axis without the genes it shares with another axis ('axis-specific members').
  KEGG     all KEGG pathways of the species (exploratory); global overview maps (011xx, 012xx) left out.
  HALLMARK MSigDB hallmark sets (exploratory): mouse = MSigDB mouse collection MH; rat = human collection H moved to rat by
           the one-to-one orthologues of ref/gene_map_rat.tsv.gz.
Sources: KEGG REST (rest.kegg.jp: link/pathway/<org>, list/pathway/<org>), MSigDB 2024.1 (data.broadinstitute.org).
Run:  python analysis/rodent/genesets/build_genesets.py <folder with the downloaded files>
Output: sets_mouse.tsv.gz, sets_rat.tsv.gz (collection, set_id, name, symbol) and MANIFEST.tsv (sizes, date, SHA-256)."""
import gzip, hashlib, os, sys
from datetime import date
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
SRC = sys.argv[1]
AXES = {"04725": "Cholinergic synapse", "04910": "Insulin signalling", "04668": "TNF (inflammatory) signalling",
        "00190": "Oxidative phosphorylation", "04720": "Long-term potentiation"}


def kegg(org, key2sym):
    names = pd.read_csv(f"{SRC}/list_pathway_{org}.txt", sep="\t", header=None, names=["pid", "name"], dtype=str)
    names["name"] = names.name.str.replace(r" - [A-Z][a-z]+ [a-z]+ \(.*\)$", "", regex=True)
    L = pd.read_csv(f"{SRC}/link_pathway_{org}.txt", sep="\t", header=None, names=["gene", "pid"], dtype=str)
    L["pid"] = L.pid.str.replace("path:", ""); L["symbol"] = L.gene.str.replace(org + ":", "").map(key2sym)
    L = L.dropna(subset=["symbol"]).drop_duplicates(["pid", "symbol"]).merge(names, on="pid")
    return L[~L.pid.str.contains(r"^[a-z]+01[12]\d\d$")]


def main():
    man = []
    for sp, org in (("mouse", "mmu"), ("rat", "rno")):
        m = pd.read_csv(HERE + f"../ref/gene_map_{sp}.tsv.gz", sep="\t", dtype=str).fillna("")
        key2sym = dict(zip(m.key, m.symbol))
        K = kegg(org, key2sym)
        rows = [K.assign(collection="KEGG", set_id=K.pid)[["collection", "set_id", "name", "symbol"]]]
        A = K[K.pid.str[3:].isin(AXES)].copy()
        A["name"] = A.pid.str[3:].map(AXES); A["set_id"] = "AXIS_" + A.pid.str[3:]
        rows.append(A.assign(collection="AXIS")[["collection", "set_id", "name", "symbol"]])
        shared = A.groupby("symbol").set_id.nunique()
        B = A[A.symbol.map(shared) == 1].copy(); B["set_id"] = B.set_id.str.replace("AXIS_", "AXISSP_")
        rows.append(B.assign(collection="AXIS_SP", name=B.name + " (axis-specific genes)")[["collection", "set_id", "name", "symbol"]])
        H = []
        if sp == "mouse":
            for ln in open(f"{SRC}/mh.all.v2024.1.Mm.symbols.gmt"):
                f = ln.rstrip("\n").split("\t")
                H += [(f[0], key2sym.get(g.upper())) for g in f[2:]]
        else:
            hs2rat = {h: s for s, h in zip(m.symbol, m.human) if h}
            for ln in open(f"{SRC}/h.all.v2024.1.Hs.symbols.gmt"):
                f = ln.rstrip("\n").split("\t")
                H += [(f[0], hs2rat.get(g)) for g in f[2:]]
        H = pd.DataFrame(H, columns=["set_id", "symbol"]).dropna().drop_duplicates()
        rows.append(H.assign(collection="HALLMARK", name=H.set_id.str.replace("HALLMARK_", "").str.replace("_", " ").str.capitalize())
                    [["collection", "set_id", "name", "symbol"]])
        T = pd.concat(rows).sort_values(["collection", "set_id", "symbol"])
        out = HERE + f"sets_{sp}.tsv.gz"
        with gzip.GzipFile(out, "wb", mtime=0) as h:  # fixed time stamp: the same content gives the same file
            h.write(T.to_csv(sep="\t", index=False).encode())
        n = T.groupby("collection").set_id.nunique()
        for c in n.index:
            sz = T[T.collection == c].groupby("set_id").size()
            man.append({"File": os.path.basename(out), "Species": sp, "Collection": c, "Sets": int(n[c]), "Genes_median": int(sz.median()),
                        "Genes_min": int(sz.min()), "Genes_max": int(sz.max()), "Built": str(date.today()),
                        "SHA256": hashlib.sha256(open(out, "rb").read()).hexdigest()})
        print(sp, dict(n), "\n", T[T.collection == "AXIS"].groupby(["set_id", "name"]).size().to_string(),
              "\n", T[T.collection == "AXIS_SP"].groupby("set_id").size().to_string())
    pd.DataFrame(man).to_csv(HERE + "MANIFEST.tsv", sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())
