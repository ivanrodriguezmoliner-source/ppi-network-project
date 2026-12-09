"""Task 4: combined insights and Figure 9."""
import networkx as nx
import numpy as np
import pandas as pd

from config import DATA, RESULTS, SEED
from network_io import largest_component, load_human
from plot_style import BLUE, LIGHT, ORANGE, plt, save

C = largest_component(load_human())
hub = pd.read_csv(RESULTS / "06_hubs.csv", dtype={"entrez_id": str}).set_index("entrez_id")
bot = pd.read_csv(RESULTS / "08_bottlenecks.csv", dtype={"entrez_id": str}
                  ).set_index("entrez_id")
t = hub.join(bot[["betweenness", "community", "participation", "class"]])
t["rank_betweenness"] = t["betweenness"].rank(ascending=False).astype(int)
t["clustering"] = pd.Series(nx.clustering(C))
cx = pd.read_csv(DATA / "reference/complexes.csv", dtype=str)
large = cx.groupby("set_id")["entrez_id"].transform("nunique") >= 10
t["large_complex"] = t.index.isin(cx[large]["entrez_id"])
lines = []

n = int(np.ceil(len(t) / 100))
top = {m: set(t.nsmallest(n, f"rank_{m}").index)
       for m in ("degree", "eigenvector", "betweenness")}
all3 = set.intersection(*top.values())
lines += [f"Top 1% = {n}; in all three lists: {len(all3)}; core-essential among them: "
          f"{t.loc[list(all3), 'core_essential'].mean():.1%}"]
for m, s in top.items():
    lines.append(f"  top 1% by {m}: core-essential {t.loc[list(s), 'core_essential'].mean():.1%}")
x = t.loc[list(all3)].nlargest(15, "degree_2papers")
lines += ["All three lists, by number of interactions in >= 2 papers:",
          x[["symbol", "degree", "rank_degree", "rank_eigenvector", "rank_betweenness",
             "degree_2papers", "community", "core_essential"]].to_string(), ""]

H = t[t["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
H["fifth"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False) + 1
lines += ["Hubs of similar degree:", H.groupby(["fifth", "class"]).agg(
    proteins=("degree", "size"), essential=("core_essential", "mean"),
    clustering=("clustering", "median"), large_complex=("large_complex", "mean"),
    participation=("participation", "mean")).round(3).to_string()]
for c, s in H.groupby("class"):
    lines.append(f"{c}: median clustering {s['clustering'].median():.3f}, "
                 f"in a complex of >= 10: {s['large_complex'].mean():.1%}")
within = [(k, s) for k, s in H.groupby("large_complex")]
for k, s in within:
    lines.append(f"large complex = {k}: essential " + ", ".join(
        f"{c} {g['core_essential'].mean():.1%} (n={len(g)})" for c, g in s.groupby("class")))
e = t["core_essential"]
lines += [f"Essential genes in a complex of >= 10: {t.loc[e, 'large_complex'].mean():.1%}; "
          f"other proteins: {t.loc[~e, 'large_complex'].mean():.1%}", ""]

g = t.groupby("community").agg(proteins=("degree", "size"), essential=("core_essential", "sum"))
g["share"] = g["essential"] / g["proteins"]
g["share_of_all_essential"] = g["essential"] / e.sum()
lines += ["Essential genes by community:", g.head(11).round(3).to_string()]
text = "\n".join(lines) + "\n"
print(text)
(RESULTS / "12_insights.txt").write_text(text)
t.drop(columns="withdrawn_id").to_csv(RESULTS / "12_all_proteins.csv")

s = t.nlargest(40, "degree_2papers")
K = C.subgraph(list(s.index))
L = nx.Graph()
L.add_nodes_from(sorted(K, key=int))
L.add_edges_from(sorted(tuple(sorted(e, key=int)) for e in K.edges()))
pos = nx.spring_layout(L, k=1.6, seed=SEED, iterations=300)
fig, ax = plt.subplots(figsize=(7.4, 6.2))
nx.draw_networkx_edges(L, pos, ax=ax, edge_color=LIGHT, width=.6)
for flag, color, name in ((False, BLUE, "Other hubs"), (True, ORANGE, "Core-essential genes")):
    v = s.index[s["core_essential"] == flag]
    nx.draw_networkx_nodes(L, pos, nodelist=list(v), ax=ax, node_color=color,
                           edgecolors="white", node_size=s.loc[v, "degree_2papers"] * 1.4)
    ax.plot([], [], "o", color=color, label=f"{name} ({len(v)})")
for v in s.index:
    ax.annotate(s.loc[v, "symbol"], pos[v], xytext=(0, 5 + .35 * np.sqrt(s.loc[v, "degree_2papers"])),
                textcoords="offset points", fontsize=8, ha="center",
                bbox={"fc": "white", "ec": "none", "alpha": .7, "pad": .3})
ax.axis("off")
ax.legend(loc="upper center", bbox_to_anchor=(.5, 0), ncol=2, fontsize=8)
save(fig, "fig9_hub_network")
print(L.number_of_edges(), "edges among the 40 hubs", nx.density(L))
