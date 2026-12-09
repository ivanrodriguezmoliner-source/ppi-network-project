"""Versions of the figures with large text, for the presentation."""
import json

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from config import FIGURES, RESULTS
from network_io import largest_component, load_human
from plot_style import AQUA, BLUE, GREY, LIGHT, ORANGE, plt

BG = "#F7F8F5"
plt.rcParams.update({"font.size": 18, "axes.titlesize": 20, "figure.facecolor": BG,
                     "axes.facecolor": BG, "savefig.facecolor": BG, "grid.color": "#e2e3de"})


def save(fig, name):
    fig.savefig(FIGURES / "slides" / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


r = json.loads((RESULTS / "04_global_properties.json").read_text())
null = pd.read_csv(RESULTS / "04_random_networks.csv")
G = load_human()
C = largest_component(G)
hub = pd.read_csv(RESULTS / "06_hubs.csv", dtype={"entrez_id": str})
bot = pd.read_csv(RESULTS / "08_bottlenecks.csv", dtype={"entrez_id": str})

# Degree distribution
deg = np.sort([d for _, d in G.degree()])
k = np.unique(deg)
fig, ax = plt.subplots(figsize=(8, 5.8))
ax.loglog(k, 1 - np.searchsorted(deg, k) / len(deg), "o", ms=5, color=BLUE, label="Interactome")
x = np.arange(1, 100)
y = stats.poisson.sf(x - 1, deg.mean())
ax.loglog(x[y > 2e-5], y[y > 2e-5], "--", lw=3, color=GREY, label="Random, same mean")
ax.set(xlabel="Degree k", ylabel="Proteins with degree ≥ k", ylim=(3e-5, 1.6))
ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, fontsize=16)
save(fig, "degree")

# Real against random
real = {"average_distance": r["average_distance"],
        "average_clustering": r["average_clustering"],
        "modularity": r["louvain"][0]["modularity"]}
fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
for ax, (key, v), title in zip(axes, real.items(),
                               ("Average distance", "Clustering", "Modularity")):
    b = ax.bar([0, 1], [v, null[key].mean()], color=[BLUE, "#b9bab5"], width=.62)
    ax.bar_label(b, fmt="%.2f", fontsize=20)
    ax.set(title=title, xticks=[0, 1], xticklabels=["Interactome", "Random"], yticks=[])
    ax.spines["left"].set_visible(False)
    ax.margins(y=.18)
    ax.grid(False)
fig.tight_layout()
save(fig, "random")

# Essential genes by degree
tenth = pd.qcut(hub["degree"].rank(method="first"), 10, labels=range(1, 11))
f = 100 * hub.groupby(tenth, observed=True)["core_essential"].mean()
fig, ax = plt.subplots(figsize=(8, 5.6))
b = ax.bar(f.index.astype(int), f, color=BLUE, width=.75)
ax.bar_label(b, [f"{v:.1f}%" if i in (0, 9) else "" for i, v in enumerate(f)], fontsize=18)
ax.set(xlabel="Degree decile (10 = most partners)", ylabel="Core-essential genes (%)",
       xticks=range(1, 11))
ax.margins(y=.1)
ax.grid(axis="x", visible=False)
save(fig, "essential")

# Betweenness
fig, ax = plt.subplots(figsize=(8, 5.6))
x = bot[bot["betweenness"] > 0]
ax.loglog(x["degree"], x["betweenness"], ".", ms=4, color="#c4c5c0")
for s, dx, dy, ha in (("APP", 10, 8, "left"), ("NTRK1", 10, -16, "left"),
                      ("ELAVL1", -10, 8, "right"),
                      ("GRB2", -10, 6, "right")):
    z = bot[bot["symbol"] == s].iloc[0]
    ax.plot(z["degree"], z["betweenness"], "o", ms=10, color=BLUE)
    ax.annotate(s, (z["degree"], z["betweenness"]), xytext=(dx, dy),
                textcoords="offset points", ha=ha)
ax.set(xlabel="Degree", ylabel="Betweenness (estimated)", xlim=(.8, 12000), ylim=(1e-8, .6))
save(fig, "betweenness")

H = bot[bot["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
H["fifth"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False) + 1
f = 100 * H.groupby(["fifth", "class"])["core_essential"].mean().unstack()
fig, ax = plt.subplots(figsize=(8, 5.6))
for shift, name, text, color in ((-.2, "hub, not bottleneck", "Hub, not bottleneck", ORANGE),
                                 (.2, "hub-bottleneck", "Hub and bottleneck", BLUE)):
    b = ax.bar(f.index + shift, f[name], width=.37, color=color, label=text)
    ax.bar_label(b, fmt="%.0f", fontsize=17)
ax.set(xlabel="Hubs grouped by degree (5 = highest)", ylabel="Core-essential genes (%)",
       xticks=range(1, 6))
ax.grid(axis="x", visible=False)
ax.legend(loc="upper left")
save(fig, "bridges")

# Communities. Short names summarise the top Reactome pathways of each one.
com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                  ).set_index("entrez_id")["community_r1"]
enriched = pd.read_csv(RESULTS / "07_enrichment.csv")
short = {0: ("Cell signalling", "RAF/MAP"), 1: ("Respiration", "Respiratory"),
         2: ("Keratinization", "Keratinization"), 3: ("Chromatin", "HATs"),
         4: ("Protein degradation", "Ubiquitination"), 5: ("RNA and ribosome", "Splicing"),
         6: ("Centrosome", "basal body"), 7: ("Mitochondrial\nribosome", "Mitochondrial ribosome")}
for c, (_, word) in short.items():    # stop if the communities ever change
    e = enriched[(enriched["resolution"] == 1) & (enriched["community"] == c)
                 & (enriched["source"] == "Reactome")].iloc[0]["set_name"]
    assert word in e, (c, e)
size = com.value_counts()
Q = nx.Graph()
for u, v in C.edges():
    i, j = com[u], com[v]
    if i != j and i in short and j in short:
        Q.add_edge(i, j, n=Q.get_edge_data(i, j, {"n": 0})["n"] + 1)
w = {(i, j): d["n"] / np.sqrt(size[i] * size[j]) for i, j, d in Q.edges(data=True)}
pos = nx.circular_layout(sorted(short))
fig, ax = plt.subplots(figsize=(9.4, 6))
nx.draw_networkx_edges(Q, pos, edgelist=list(w), ax=ax, edge_color=GREY, alpha=.5,
                       width=[9 * x / max(w.values()) for x in w.values()])
nx.draw_networkx_nodes(Q, pos, nodelist=list(short), ax=ax, node_color=BLUE, edgecolors=BG,
                       node_size=[size[c] * .75 + 80 for c in short])
for c, (name, _) in short.items():
    p = pos[c]
    ax.text(*(p * [1.36, 1.52]), f"{name}\n{size[c]:,}", ha="center" if abs(p[0]) < .4 else
            ("left" if p[0] > 0 else "right"), va="center", fontsize=18)
ax.set(xlim=(-2.5, 2.5), ylim=(-1.8, 1.8))
ax.axis("off")
save(fig, "communities")

# Link prediction
auc = pd.read_csv(RESULTS / "09_auc.csv")
fig, ax = plt.subplots(figsize=(8.4, 5.6))
for shift, col, text, color in ((-.2, "auc_random", "vs random pairs", BLUE),
                                (.2, "auc_degree", "vs pairs of similar degree", ORANGE)):
    b = ax.bar(np.arange(4) + shift, auc[col], width=.37, color=color, label=text)
    ax.bar_label(b, fmt="%.2f", fontsize=17)
ax.axhline(.5, color="black", lw=1.5, ls="--")
ax.set(xticks=range(4), xticklabels=["Jaccard", "Adamic-\nAdar", "L3\npaths", "Degree\nonly"],
       ylim=(0, 1.25), ylabel="AUC (0.5 = chance)")
ax.grid(axis="x", visible=False)
ax.legend(loc="upper center", ncol=2, fontsize=16)
save(fig, "auc")

# Complex III
names = ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "UQCR10", "UQCR11",
         "CYC1", "CYTB"]
node = {C.nodes[v]["symbol"]: v for v in C}
p = pd.read_csv(RESULTS / "09_predictions.csv")
p = p[(p["scope"] == "restricted") & (p["method"] == "adamic_adar") & (p["rank"] <= 500)
      & p["symbol_a"].isin(names) & p["symbol_b"].isin(names)]
known = [(u, v) for i, u in enumerate(names) for v in names[:i] if C.has_edge(node[u], node[v])]
pairs = lambda q: list(zip(q["symbol_a"], q["symbol_b"]))
pos = nx.circular_layout(names)
K = nx.complete_graph(names)
fig, ax = plt.subplots(figsize=(8.4, 6.4))
for e, color, style, text in (
        (known, "#b0b1ac", "-", "In our network"),
        (pairs(p[p["biogrid_papers"] > 0]), BLUE, "-", "Predicted, now in BioGRID"),
        (pairs(p[p["biogrid_papers"] == 0]), ORANGE, "--", "Predicted, not in BioGRID")):
    nx.draw_networkx_edges(K, pos, edgelist=e, ax=ax, edge_color=color, width=3, style=style)
    ax.plot([], [], color=color, ls=style, lw=4, label=f"{text} ({len(e)})")
nx.draw_networkx_nodes(K, pos, ax=ax, node_color="white", edgecolors="black", node_size=500)
for s in names:
    ax.text(*(pos[s] * [1.42, 1.22]), s, ha="center", va="center", fontsize=18)
ax.set(xlim=(-1.8, 1.8), ylim=(-1.35, 1.35))
ax.axis("off")
ax.legend(loc="upper center", bbox_to_anchor=(.5, .02), fontsize=17)
save(fig, "complex3")
