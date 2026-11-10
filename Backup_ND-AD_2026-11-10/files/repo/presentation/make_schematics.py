"""Schematic (simulated) example plots for the 'expected outputs' slide.
All data are randomly generated; these are NOT results."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, networkx as nx, os

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "schematic")
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(7)
BLUE, RED, GREY, ORANGE, GREEN = "#2b7a9e", "#c0504d", "#b8c2cc", "#d9822b", "#3d7d5a"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5d6b78", "axes.labelcolor": "#1c2731"})

def save(fig, name):
    fig.savefig(os.path.join(out, name), dpi=200, bbox_inches="tight")
    plt.close(fig)

# 1 volcano
n = 4000
lfc = rng.normal(0, 0.6, n); p = 10 ** -(np.abs(lfc) * rng.gamma(2, 1.6, n))
y = -np.log10(p); sig = (np.abs(lfc) > 0.8) & (y > 3)
fig, ax = plt.subplots(figsize=(3.6, 2.8))
ax.scatter(lfc[~sig], y[~sig], s=4, c=GREY, lw=0)
ax.scatter(lfc[sig & (lfc > 0)], y[sig & (lfc > 0)], s=6, c=RED, lw=0)
ax.scatter(lfc[sig & (lfc < 0)], y[sig & (lfc < 0)], s=6, c=BLUE, lw=0)
ax.set_xlabel("log2 fold change"); ax.set_ylabel("-log10 p")
save(fig, "volcano.png")

# 2 RRHO map
x = np.linspace(-1, 1, 60); X, Y = np.meshgrid(x, x)
Z = 9 * np.exp(-((X - 0.7) ** 2 + (Y - 0.7) ** 2) / 0.12) + 6 * np.exp(-((X + 0.7) ** 2 + (Y + 0.7) ** 2) / 0.12) \
    + 3 * np.exp(-((X - 0.7) ** 2 + (Y + 0.7) ** 2) / 0.1) + rng.normal(0, 0.2, X.shape)
fig, ax = plt.subplots(figsize=(3.2, 2.8))
im = ax.imshow(Z, origin="lower", cmap="RdYlBu_r", extent=[-1, 1, -1, 1])
ax.axhline(0, c="k", lw=0.6); ax.axvline(0, c="k", lw=0.6)
ax.set_xlabel("AD signature rank"); ax.set_ylabel("Smoking signature rank")
ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(im, ax=ax, fraction=0.046, label="-log10 p")
save(fig, "rrho.png")

# 3 four-quadrant scatter
a = rng.normal(0, 1, n); b = 0.35 * a + rng.normal(0, 1, n)
k = 30; a[:k] = rng.normal(2.8, 0.4, k) * np.where(np.arange(k) % 2, 1, -1); b[:k] = -np.sign(a[:k]) * rng.normal(2.6, 0.4, k)
shared = (np.abs(a) > 2.2) & (np.abs(b) > 2.0)
fig, ax = plt.subplots(figsize=(3.4, 2.8))
ax.scatter(a[~shared], b[~shared], s=4, c=GREY, lw=0)
conc = shared & (np.sign(a) == np.sign(b))
ax.scatter(a[conc], b[conc], s=10, c=ORANGE, lw=0, label="concordant")
ax.scatter(a[shared & ~conc], b[shared & ~conc], s=10, c=GREEN, lw=0, label="discordant")
ax.axhline(0, c="k", lw=0.6); ax.axvline(0, c="k", lw=0.6)
ax.set_xlabel("Effect in AD (z)"); ax.set_ylabel("Effect in smoking (z)")
ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
save(fig, "quadrant.png")

# 4 PPI network with hubs
G = nx.barabasi_albert_graph(45, 2, seed=3)
deg = dict(G.degree()); hubs = sorted(deg, key=deg.get, reverse=True)[:5]
pos = nx.spring_layout(G, seed=4, k=0.35)
fig, ax = plt.subplots(figsize=(3.4, 2.8))
nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#c9d3db", width=0.8)
nx.draw_networkx_nodes(G, pos, ax=ax, nodelist=[v for v in G if v not in hubs],
                       node_size=[20 + 12 * deg[v] for v in G if v not in hubs], node_color=BLUE)
nx.draw_networkx_nodes(G, pos, ax=ax, nodelist=hubs, node_size=[60 + 25 * deg[v] for v in hubs], node_color=ORANGE)
nx.draw_networkx_labels(G, pos, labels={h: f"Hub{i+1}" for i, h in enumerate(hubs)}, font_size=7, ax=ax)
ax.axis("off")
save(fig, "ppi.png")

# 5 axes x conditions heatmap
axes_ = ["Cholinergic", "Insulin", "Inflammatory", "OXPHOS", "LTP"]
cond = ["AD", "Smoking"]
M = np.array([[-1.8, -0.9], [-1.2, -0.4], [2.1, 1.3], [-2.4, -1.1], [-1.5, 0.6]])
fig, ax = plt.subplots(figsize=(3.0, 2.8))
im = ax.imshow(M, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
ax.set_xticks(range(2)); ax.set_xticklabels(cond); ax.set_yticks(range(5)); ax.set_yticklabels(axes_)
for i in range(5):
    for j in range(2):
        ax.text(j, i, "*" if abs(M[i, j]) > 1.0 else "", ha="center", va="center", fontsize=14)
fig.colorbar(im, ax=ax, fraction=0.05, label="direction score")
save(fig, "axes.png")

# 6 ROC
fpr = np.linspace(0, 1, 100)
fig, ax = plt.subplots(figsize=(3.0, 2.8))
for auc_like, col, lab in [(0.78, ORANGE, "Cohort T1"), (0.72, BLUE, "Cohort T2")]:
    k = auc_like / (1 - auc_like); tpr = 1 - (1 - fpr) ** k
    ax.plot(fpr, tpr, c=col, lw=2, label=lab)
ax.plot([0, 1], [0, 1], ls="--", c=GREY)
ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity"); ax.legend(frameon=False, fontsize=8)
save(fig, "roc.png")
print("ok", sorted(os.listdir(out)))
