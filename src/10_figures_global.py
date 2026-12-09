"""Figures for Task 2 and for analysis A (hubs)."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from config import RESULTS
from network_io import load_human
from plot_style import AQUA, BLUE, GREY, LIGHT, ORANGE, annotate, plt, save

r = json.loads((RESULTS / "04_global_properties.json").read_text())
null = pd.read_csv(RESULTS / "04_random_networks.csv")
G = load_human()

# Figure 1: degree distribution
deg = np.sort([d for _, d in G.degree()])
k = np.unique(deg)
ccdf = 1 - np.searchsorted(deg, k) / len(deg)
fig, ax = plt.subplots(figsize=(5.6, 3.8))
ax.loglog(k, ccdf, "o", ms=3, color=BLUE, label="Human interactome")
x = np.arange(1, 100)
y = stats.poisson.sf(x - 1, deg.mean())
ax.loglog(x[y > 1e-5], y[y > 1e-5], "--", lw=2, color=GREY,
          label="Random network with the same mean degree")
ax.axvline(deg.mean(), color=LIGHT, lw=1, zorder=0)
ax.text(deg.mean() * .93, 2.5e-5, f"mean {deg.mean():.1f}", fontsize=8, ha="right")
for v, dx, dy, align in (("351", -8, 4, "right"), ("4914", -8, 6, "right")):
    d = G.degree(v)
    annotate(ax, d, (deg >= d).mean(), G.nodes[v]["symbol"], dx, dy - 4, ha=align)
ax.set(xlabel="Degree k (number of interaction partners)",
       ylabel="Fraction of proteins with degree ≥ k", ylim=(2e-5, 1.5))
ax.legend(loc="upper center", bbox_to_anchor=(.5, 1.2), fontsize=8)
save(fig, "fig1_degree_distribution")

# Figure 2: distances
h = np.array(r["distance_histogram"]) / sum(r["distance_histogram"])
fig, ax = plt.subplots(figsize=(5.2, 3.2))
b = ax.bar(range(1, len(h)), 100 * h[1:], width=.75, color=BLUE)
ax.bar_label(b, [f"{100 * v:.1f}%" if v > .0005 else "<0.1%" for v in h[1:]], fontsize=8)
ax.grid(axis="x", visible=False)
ax.set(xlabel="Distance (edges in the shortest path)", ylabel="Pairs of proteins (%)",
       xticks=range(1, len(h)))
save(fig, "fig2_distances")

# Figure 3: real network against random networks with the same degrees
real = {"average_clustering": r["average_clustering"],
        "average_distance": r["average_distance"],
        "modularity": r["louvain"][0]["modularity"]}
titles = ["Average clustering", "Average distance", "Modularity (Louvain)"]
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9))
for ax, (key, value), title in zip(axes, real.items(), titles):
    b = ax.bar([0, 1], [value, null[key].mean()], color=[BLUE, LIGHT], width=.6)
    ax.bar_label(b, fmt="%.3f" if value < 1 else "%.2f", fontsize=8)
    ax.set(title=title, xticks=[0, 1], xticklabels=["Interactome", "Random,\nsame degrees"])
    ax.margins(y=.15)
    ax.grid(axis="x", visible=False)
fig.tight_layout()
save(fig, "fig3_real_vs_random")

# Figure 4: hubs
t = pd.read_csv(RESULTS / "06_hubs.csv", dtype={"entrez_id": str})
fig, (a, c) = plt.subplots(1, 2, figsize=(9, 3.9), gridspec_kw={"width_ratios": [1.5, 1]})
o, e = t[~t["core_essential"]], t[t["core_essential"]]
a.loglog(o["degree"], o["eigenvector"], ".", ms=2.5, color=LIGHT,
         label="Other proteins", rasterized=True)
a.loglog(e["degree"], e["eigenvector"], ".", ms=4, color=ORANGE,
         label="Core-essential genes", rasterized=True)
place = {"APP": (5, -10), "NTRK1": (4, 5), "CUL3": (-8, 7),
         "TP53": (-4, -13), "DHX9": (-32, 5), "KRTAP10-3": (6, -3), "MDFI": (-8, -12),
         "MEOX2": (6, -3)}
for s, (dx, dy) in place.items():
    x = t[t["symbol"] == s].iloc[0]
    a.plot(x["degree"], x["eigenvector"], "o", ms=5, mfc="none", mec="black")
    annotate(a, x["degree"], x["eigenvector"], s, dx, dy)
a.set(xlabel="Degree", ylabel="Eigenvector centrality", title="a  Two ways of being a hub",
      ylim=(1e-7, .3), xlim=(.8, 5000))
a.legend(loc="lower right", fontsize=8, markerscale=2)
tenth = pd.qcut(t["degree"].rank(method="first"), 10, labels=range(1, 11))
f = 100 * t.groupby(tenth, observed=True)["core_essential"].mean()
b = c.bar(f.index.astype(int), f, color=BLUE, width=.75)
c.bar_label(b, [f"{v:.1f}" if i in (0, 9) else "" for i, v in enumerate(f)], fontsize=8)
base = 100 * t["core_essential"].mean()
c.axhline(base, color=GREY, ls="--", lw=1)
c.text(.6, base + .4, f"all proteins: {base:.1f}%", fontsize=8)
c.set(xlabel="Degree decile (10 = highest degree)", ylabel="Core-essential genes (%)",
      title="b  Essential genes by degree", xticks=range(1, 11))
c.grid(axis="x", visible=False)
fig.tight_layout()
save(fig, "fig4_hubs")
