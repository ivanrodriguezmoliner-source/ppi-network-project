"""Task 3, analysis A: degree and eigenvector centrality.

Question: which proteins are the hubs of the human interactome?
"""
import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from config import DATA, RESULTS
from network_io import largest_component, load_genes, load_human
from stats_tools import auc

C = largest_component(load_human())
genes = load_genes()
ids = list(C)

t = pd.DataFrame({"entrez_id": ids,
                  "symbol": [C.nodes[v]["symbol"] for v in ids],
                  "withdrawn_id": [genes.loc[v, "ncbi_status"] != "" for v in ids],
                  "degree": [C.degree(v) for v in ids]}).set_index("entrez_id")
t["degree_centrality"] = pd.Series(nx.degree_centrality(C))
t["eigenvector"] = pd.Series(
    nx.eigenvector_centrality(C, max_iter=1000, tol=1e-9))
essential = set(pd.read_csv(DATA / "reference/essential.csv", dtype=str)["entrez_id"])
t["core_essential"] = t.index.isin(essential)
t["rank_degree"] = t["degree"].rank(ascending=False, method="min").astype(int)
t["rank_eigenvector"] = t["eigenvector"].rank(ascending=False, method="min").astype(int)

# How many of our interactions does BioGRID report in two or more papers?
bg = pd.read_csv(DATA / "reference/biogrid.csv", dtype={"a": str, "b": str})
twice = nx.Graph()
twice.add_nodes_from(ids)
twice.add_edges_from((a, b) for a, b, n in zip(bg["a"], bg["b"], bg["papers"])
                     if n >= 2 and C.has_edge(a, b))
t["degree_2papers"] = [twice.degree(v) for v in ids]
t["share_2papers"] = t["degree_2papers"] / t["degree"]
t["rank_degree_2papers"] = t["degree_2papers"].rank(
    ascending=False, method="min").astype(int)
t = t.sort_values(["degree", "eigenvector"], ascending=False)
t.to_csv(RESULTS / "06_hubs.csv")

n_hub = int(np.ceil(len(t) / 100))          # hubs: top 1% by degree
hubs = t.iloc[:n_hub]
a, K = hubs["core_essential"].sum(), t["core_essential"].sum()
neighbour_degree = pd.Series(nx.average_neighbor_degree(C))
lines = [
    f"Vertices {len(t)}, edges {C.number_of_edges()}",
    f"Spearman degree/eigenvector: {stats.spearmanr(t['degree'], t['eigenvector'])[0]:.3f}",
    f"Top 20 overlap: {len(set(t.nlargest(20, 'degree').index) & set(t.nlargest(20, 'eigenvector').index))}",
    f"Hubs (top 1%): {n_hub}, degree >= {hubs['degree'].min()}",
    f"Core-essential among hubs: {a}/{n_hub} ({a / n_hub:.1%}); "
    f"all proteins {K}/{len(t)} ({K / len(t):.1%}); "
    f"hypergeometric p = {stats.hypergeom.sf(a - 1, len(t), K, n_hub):.2e}",
]
for column in ("degree", "eigenvector", "degree_2papers"):
    e = t.loc[t["core_essential"], column]
    o = t.loc[~t["core_essential"], column]
    lines.append(f"AUC of {column} for core-essential genes: {auc(e, o):.3f} "
                 f"(medians {e.median():.4g} vs {o.median():.4g})")
tenth = pd.qcut(t["degree"].rank(method="first"), 10, labels=range(1, 11))
lines += ["Core-essential fraction by degree decile (1 = lowest): " + ", ".join(
    f"{x:.1%}" for x in t.groupby(tenth, observed=True)["core_essential"].mean()),
    f"Edges reported in >= 2 papers: {twice.number_of_edges()} "
    f"({twice.number_of_edges() / C.number_of_edges():.1%})",
    f"Edges found in current BioGRID at all: "
    f"{sum(C.has_edge(a, b) for a, b in zip(bg['a'], bg['b']))}",
    "", t.head(25).round(4).to_string(),
    "", "Top 15 by eigenvector:",
    t.nlargest(15, "eigenvector")[["symbol", "degree", "rank_degree", "eigenvector"]].to_string(),
    "", "Top 15 by degree, counting only interactions in >= 2 papers:",
    t.nlargest(15, "degree_2papers")[["symbol", "degree_2papers", "degree", "rank_degree"]].to_string(),
    "", "Degree top 200 with the lowest eigenvector rank:",
    t[t["rank_degree"] <= 200].nlargest(12, "rank_eigenvector")[
        ["symbol", "degree", "rank_degree", "rank_eigenvector"]].assign(
        mean_neighbour_degree=neighbour_degree.round(0)).to_string(),
    "", f"Mean neighbour degree, median over degree top 200: "
    f"{neighbour_degree[t.index[t['rank_degree'] <= 200]].median():.0f}"]
text = "\n".join(lines) + "\n"
print(text)
(RESULTS / "06_hubs.txt").write_text(text)
