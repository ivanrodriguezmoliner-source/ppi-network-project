"""Figures for analyses B (bottlenecks), C (communities) and D (link prediction)."""
import matplotlib.colors as mcolors
import networkx as nx
import numpy as np
import pandas as pd

from config import RESULTS, SEED
from network_io import largest_component, load_human
from plot_style import AQUA, BLUE, GREY, LIGHT, ORANGE, annotate, plt, save

C = largest_component(load_human())
com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                  ).set_index("entrez_id")["community_r1"]
enriched = pd.read_csv(RESULTS / "07_enrichment.csv")


def label(c):
    """Most significant Reactome pathway of a community."""
    x = enriched[(enriched["resolution"] == 1) & (enriched["community"] == c)
                 & (enriched["source"] == "Reactome")]
    return "" if x.empty else x.iloc[0]["set_name"]


# Figure 5: bottlenecks
t = pd.read_csv(RESULTS / "08_bottlenecks.csv", dtype={"entrez_id": str})
fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.9), gridspec_kw={"width_ratios": [1.3, 1]})
x = t[t["betweenness"] > 0]
a.loglog(x["degree"], x["betweenness"], ".", ms=2.5, color=LIGHT, rasterized=True)
place = {"APP": (6, -3), "ELAVL1": (-44, 2), "NTRK1": (6, -6), "GRB2": (-30, 4),
         "CUL3": (6, -8), "BAG3": (5, -10)}
for s, (dx, dy) in place.items():
    y = t[t["symbol"] == s].iloc[0]
    a.plot(y["degree"], y["betweenness"], "o", ms=5, color=BLUE)
    annotate(a, y["degree"], y["betweenness"], s, dx, dy)
a.set(xlabel="Degree", ylabel="Betweenness (estimated)", title="a  Betweenness and degree",
      ylim=(1e-8, .3), xlim=(.8, 8000))
H = t[t["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
H["fifth"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False) + 1
f = 100 * H.groupby(["fifth", "class"])["core_essential"].mean().unstack()
for shift, (name, color) in zip((-.2, .2), (("hub, not bottleneck", ORANGE),
                                           ("hub-bottleneck", BLUE))):
    bars = b.bar(f.index + shift, f[name], width=.36, color=color, label=name.capitalize())
    b.bar_label(bars, fmt="%.0f", fontsize=8)
b.set(xlabel="Hubs grouped by degree (5 = highest)", ylabel="Core-essential genes (%)",
      title="b  Essential genes at similar degree", xticks=range(1, 6))
b.grid(axis="x", visible=False)
b.legend(fontsize=8)
fig.tight_layout()
save(fig, "fig5_bottlenecks")

# Figure 6: network of communities
size = com.value_counts()
big = [c for c in size.index if size[c] >= 100]
Q = nx.Graph()
for u, v in C.edges():
    i, j = com[u], com[v]
    if i != j and i in big and j in big:
        Q.add_edge(i, j, n=Q.get_edge_data(i, j, {"n": 0})["n"] + 1)
for i, j, d in Q.edges(data=True):
    d["w"] = d["n"] / np.sqrt(size[i] * size[j])
pos = nx.circular_layout(sorted(big))
fig, ax = plt.subplots(figsize=(7.4, 5.6))
wmax = max(d["w"] for *_, d in Q.edges(data=True))
nx.draw_networkx_edges(Q, pos, ax=ax, edge_color=GREY, alpha=.55,
                       width=[7 * d["w"] / wmax for *_, d in Q.edges(data=True)])
nx.draw_networkx_nodes(Q, pos, ax=ax, nodelist=big, node_color=BLUE,
                       node_size=[size[c] * .7 + 60 for c in big], edgecolors="white")
for c in big:
    top = t[t["entrez_id"].isin(com.index[com == c])].nlargest(3, "degree")["symbol"]
    p = pos[c]
    ax.text(*(p * [1.45, 1.38]), f"{label(c)}\n{size[c]:,} proteins: {', '.join(top)}", fontsize=8,
            ha="center" if abs(p[0]) < .4 else ("left" if p[0] > 0 else "right"),
            va="center", wrap=False)
ax.set(xlim=(-2.9, 2.9), ylim=(-1.6, 1.6))
ax.axis("off")
save(fig, "fig6_communities")

# Figure 7: respiratory complex III, recorded and predicted interactions
names = ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "UQCR10", "UQCR11",
         "CYC1", "CYTB"]
node = {C.nodes[v]["symbol"]: v for v in C}
names = [s for s in names if s in node]
p = pd.read_csv(RESULTS / "09_predictions.csv")
p = p[(p["scope"] == "restricted") & (p["method"] == "adamic_adar") & (p["rank"] <= 500)
      & p["symbol_a"].isin(names) & p["symbol_b"].isin(names)]
pos = nx.circular_layout(names)
fig, ax = plt.subplots(figsize=(5.6, 4.6))
known = [(u, v) for i, u in enumerate(names) for v in names[:i] if C.has_edge(node[u], node[v])]
new = [(r.symbol_a, r.symbol_b) for r in p.itertuples() if r.biogrid_papers > 0]
open_ = [(r.symbol_a, r.symbol_b) for r in p.itertuples() if r.biogrid_papers == 0]
K = nx.complete_graph(names)
for e, color, style, text in ((known, GREY, "-", "In our network"),
                              (new, BLUE, "-", "Predicted, now in BioGRID"),
                              (open_, ORANGE, "--", "Predicted, not in BioGRID")):
    nx.draw_networkx_edges(K, pos, edgelist=e, ax=ax, edge_color=color, width=2, style=style)
    ax.plot([], [], color=color, ls=style, lw=2, label=f"{text} ({len(e)})")
nx.draw_networkx_nodes(K, pos, ax=ax, node_color="white", edgecolors="black", node_size=350)
for s in names:
    ax.text(*(pos[s] * [1.36, 1.2]), s, ha="center", va="center", fontsize=9)
ax.set(xlim=(-1.6, 1.6), ylim=(-1.35, 1.35))
ax.axis("off")
ax.legend(loc="upper center", bbox_to_anchor=(.5, 0), fontsize=8)
save(fig, "fig7_complex_iii")
print("Complex III:", len(names), "proteins;", len(known), "known,", len(new),
      "predicted and confirmed,", len(open_), "predicted and open")

# Figure 8: link prediction
auc = pd.read_csv(RESULTS / "09_auc.csv")
prec = pd.read_csv(RESULTS / "09_precision.csv")
nice = {"jaccard": "Jaccard", "adamic_adar": "Adamic-Adar", "l3": "L3 paths",
        "degree": "Degree only"}
color = {"jaccard": ORANGE, "adamic_adar": BLUE, "l3": AQUA, "degree": GREY}
fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6))
for i, r in enumerate(auc.itertuples()):
    for shift, v, fill in ((-.2, r.auc_random, BLUE), (.2, r.auc_degree, ORANGE)):
        bar = a.bar(i + shift, v, width=.36, color=fill)
        a.bar_label(bar, fmt="%.2f", fontsize=8)
a.axhline(.5, color="black", lw=1, ls="--")
a.text(-.48, .51, "chance = 0.5", fontsize=8, ha="left", color="white")
a.set(xticks=range(4), xticklabels=[nice[m] for m in auc["method"]], ylim=(.4, 1.05),
      ylabel="AUC", title="a  Recovering hidden interactions")
for fill, text in ((BLUE, "against random pairs"), (ORANGE, "against pairs of similar degree")):
    a.plot([], [], "s", color=fill, label=text)
a.legend(fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.1), ncol=2)
a.grid(axis="x", visible=False)
sub = prec[(prec["scope"] == "restricted") & (prec["target"] == "now")]
for m in nice:
    z = sub[sub["method"] == m]
    b.semilogx(z["k"], 100 * z["precision"], "o-", lw=2, ms=5, color=color[m], label=nice[m])
b.set(xlabel="Number of predictions taken (best first)", ylim=(0, 24),
      ylabel="Now reported in BioGRID (%)", title="b  Predictions confirmed later (no hubs)")
b.legend(fontsize=8)
fig.tight_layout()
save(fig, "fig8_link_prediction")
