"""PRJNA873087, step G4: protein-protein interaction network (STRING, mouse 10090, combined score >= 0.4) of the reversal genes,
hub genes (degree, betweenness), and files for Cytoscape (File > Import > Network from File: string_edges_<set>.tsv,
then File > Import > Table from File: string_nodes_<set>.tsv).
Gene sets: results/genes_Reversal_strict_.txt and results/genes_Reversal_lenient_.txt (written by run_reversal.R); a set with
fewer than 3 genes is skipped.
Run (Kaggle, after run_reversal.R; needs internet):  python New_start/04_PRJNA873087_reversal/string_network.py"""
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
import requests

D = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(D, "results"); FIG = os.path.join(OUT, "figures")
API = "https://string-db.org/api/tsv/network"
rows = []
for name in ("Reversal_strict_", "Reversal_lenient_"):
    p = os.path.join(OUT, f"genes_{name}.txt")
    genes = [g for g in open(p).read().split() if g] if os.path.exists(p) else []
    tag = name.strip("_")
    if len(genes) < 3:
        rows.append(dict(Set=tag, Genes=len(genes), Nodes_in_network=0, Edges=0, Hubs="(fewer than 3 genes)")); continue
    for i in range(4):
        try:
            r = requests.post(API, data={"identifiers": "\r".join(genes), "species": 10090, "required_score": 400,
                                         "caller_identity": "ndad_analysis"}, timeout=120)
            r.raise_for_status(); break
        except Exception as e:
            print("STRING attempt", i + 1, "failed:", e); time.sleep(10 * (i + 1))
    else:
        rows.append(dict(Set=tag, Genes=len(genes), Nodes_in_network=0, Edges=0, Hubs="STRING not reachable")); continue
    lines = [l.split("\t") for l in r.text.strip().split("\n") if l]
    E = pd.DataFrame(lines[1:], columns=lines[0]) if len(lines) > 1 else pd.DataFrame(columns=["preferredName_A", "preferredName_B", "score"])
    E = E[["preferredName_A", "preferredName_B", "score"]].drop_duplicates() if len(E) else E
    E.to_csv(os.path.join(OUT, f"string_edges_{tag}.tsv"), sep="\t", index=False)
    Gx = nx.Graph(); Gx.add_nodes_from(genes)
    Gx.add_weighted_edges_from((a, b, float(s)) for a, b, s in E[["preferredName_A", "preferredName_B", "score"]].itertuples(index=False))
    N = pd.DataFrame({"gene": list(Gx.nodes), "degree": [Gx.degree(n) for n in Gx.nodes]})
    bc = nx.betweenness_centrality(Gx); N["betweenness"] = N.gene.map(bc).round(4)
    N = N.sort_values(["degree", "betweenness"], ascending=False)
    N.to_csv(os.path.join(OUT, f"string_nodes_{tag}.tsv"), sep="\t", index=False)
    hubs = N[N.degree > 0].head(10)
    rows.append(dict(Set=tag, Genes=len(genes), Nodes_in_network=int((N.degree > 0).sum()), Edges=len(E),
                     Hubs=", ".join(f"{g} ({d})" for g, d in zip(hubs.gene, hubs.degree)) or "(no interactions)"))
    H = Gx.subgraph([n for n in Gx.nodes if Gx.degree(n) > 0])
    if H.number_of_nodes():
        fig, ax = plt.subplots(figsize=(8, 7))
        pos = nx.spring_layout(H, seed=1, k=0.6)
        nx.draw_networkx_edges(H, pos, alpha=0.4, ax=ax)
        nx.draw_networkx_nodes(H, pos, node_size=[80 + 60 * H.degree(n) for n in H.nodes], node_color="#ff7f0e", ax=ax)
        nx.draw_networkx_labels(H, pos, font_size=7, ax=ax)
        ax.set_title(f"STRING network, {tag} reversal genes ({H.number_of_nodes()} connected of {len(genes)})"); ax.axis("off")
        fig.tight_layout(); fig.savefig(os.path.join(FIG, f"string_{tag}.png"), dpi=150); plt.close(fig)
S = pd.DataFrame(rows); S.to_csv(os.path.join(OUT, "string_summary.tsv"), sep="\t", index=False); print(S.to_string(index=False))
