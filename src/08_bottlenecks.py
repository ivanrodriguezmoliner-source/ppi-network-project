"""Task 3, analysis B: betweenness centrality.

Question: which proteins are bottlenecks between pathways?
Exact betweenness needs one BFS per vertex, so we estimate it from sampled
sources, in independent batches. Comparing the batches tells us whether the
sample is large enough.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from config import DATA, RESULTS, SEED
from network_io import largest_component, load_human
from stats_tools import auc

K_SOURCES = 2000
N_BATCHES = 4


def batch(seed):
    C = largest_component(load_human())
    b = nx.betweenness_centrality(C, k=K_SOURCES, seed=seed)
    return [b[v] for v in C]


def main():
    C = largest_component(load_human())
    ids = list(C)
    with ProcessPoolExecutor(4) as pool:
        B = np.array(list(pool.map(batch, [SEED + i for i in range(N_BATCHES)])))
    t = pd.DataFrame({"entrez_id": ids,
                      "symbol": [C.nodes[v]["symbol"] for v in ids],
                      "degree": [C.degree(v) for v in ids],
                      "betweenness": B.mean(0),
                      "batch_sd": B.std(0, ddof=1)}).set_index("entrez_id")
    # Estimates more than 3 standard errors above zero
    t["reliable"] = t["betweenness"] > 3 * t["batch_sd"] / np.sqrt(N_BATCHES)
    t["leaf_neighbours"] = [sum(C.degree(u) == 1 for u in C[v]) for v in ids]
    com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                      ).set_index("entrez_id")["community_r1"]
    t["community"] = com

    # Participation coefficient: 0 = all neighbours in one community
    t["participation"] = [1 - sum(
        (x / C.degree(v)) ** 2 for x in np.bincount([com[u] for u in C[v]]))
        for v in ids]
    essential = set(pd.read_csv(DATA / "reference/essential.csv",
                                dtype=str)["entrez_id"])
    t["core_essential"] = t.index.isin(essential)

    # Classes of Yu et al. (2007): top 20% by degree / by betweenness
    top = int(round(0.2 * len(t)))
    hub = t["degree"].rank(ascending=False, method="first") <= top
    bot = t["betweenness"].rank(ascending=False, method="first") <= top
    t["class"] = np.select([hub & bot, ~hub & bot, hub & ~bot],
                           ["hub-bottleneck", "non-hub bottleneck",
                            "hub, not bottleneck"], "neither")
    # Betweenness compared with proteins of similar degree
    x, y = np.log10(t["degree"]), np.log10(t["betweenness"].clip(lower=1e-9))
    multi = t["degree"] >= 10
    fit = stats.linregress(x[multi], y[multi])
    t["excess"] = (y - fit.intercept - fit.slope * x).where(multi)
    t = t.sort_values("betweenness", ascending=False)
    t.to_csv(RESULTS / "08_bottlenecks.csv")

    rho = [stats.spearmanr(a, b)[0] for a, b in combinations(B, 2)]
    top50 = [set(np.argsort(-b)[:50]) for b in B]
    over = [len(a & b) for a, b in combinations(top50, 2)]
    cls = t.groupby("class").agg(
        proteins=("degree", "size"), median_degree=("degree", "median"),
        participation=("participation", "mean"), essential=("core_essential", "mean"),
        essential_n=("core_essential", "sum"), leaf=("leaf_neighbours", "mean"))
    g = {k: v["core_essential"] for k, v in t.groupby("class")}

    def compare(a, b):
        r = stats.fisher_exact([[g[a].sum(), (~g[a]).sum()],
                                [g[b].sum(), (~g[b]).sum()]])
        return f"{a} vs {b}: odds ratio {r[0]:.2f}, p = {r[1]:.2e}"

    # The same comparison at similar degree (top 20% only, in 5 strata)
    H = t[t["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
    H["stratum"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False)
    strata = H.groupby(["stratum", "class"])["core_essential"].agg(["mean", "size"])
    columns = ["symbol", "degree", "betweenness", "batch_sd", "participation",
               "leaf_neighbours", "core_essential", "class"]
    lines = [f"Sources: {N_BATCHES} batches of {K_SOURCES}",
             f"Spearman between batches: {min(rho):.4f}-{max(rho):.4f}",
             f"Top 50 shared by two batches: {min(over)}-{max(over)}",
             f"Spearman degree/betweenness: "
             f"{stats.spearmanr(t['degree'], t['betweenness'])[0]:.3f}",
             *(f"AUC of {c} for core-essential genes: "
               f"{auc(t.loc[t['core_essential'], c], t.loc[~t['core_essential'], c]):.3f}"
               for c in ("betweenness", "degree")),
             f"Reliable estimates: {t['reliable'].sum()} proteins; in the top 20%: "
             f"{t.loc[bot, 'reliable'].mean():.1%}; top 100: {t['reliable'].head(100).mean():.1%}",
             f"Share of total betweenness in top 1%: "
             f"{t['betweenness'].head(165).sum() / t['betweenness'].sum():.1%}",
             f"Hub threshold degree {t['degree'][hub].min()}",
             "", cls.round(4).to_string(), "",
             compare("hub-bottleneck", "hub, not bottleneck"),
             compare("hub-bottleneck", "neither"),
             compare("hub, not bottleneck", "neither"),
             compare("non-hub bottleneck", "neither"), "",
             "Essential fraction at similar degree:", strata.round(4).to_string(), "",
             t.head(20)[columns].to_string(), "",
             "Reliable non-hub bottlenecks with highest betweenness:",
             t[(t["class"] == "non-hub bottleneck") & t["reliable"]].head(15)[columns].to_string(), "",
             "Highest betweenness for their degree (reliable, top 20% betweenness):",
             t[t["class"].str.endswith("bottleneck") & ~t["class"].str.startswith("hub,") & t["reliable"]].nlargest(15, "excess")[columns + ["excess"]].to_string()]
    text = "\n".join(lines) + "\n"
    print(text)
    (RESULTS / "08_bottlenecks.txt").write_text(text)


if __name__ == "__main__":
    main()
