"""Phase 3: global properties of the human network (Task 2).

Distances are estimated by BFS from sampled vertices. Each measure is compared
with random networks that keep the degree of every vertex, to separate what
the degrees alone explain from what is specific to the biological network.
"""
import json
import random
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np
import pandas as pd

from config import RESULTS, SEED
from network_io import largest_component, load_human

N_SOURCES = 1000      # BFS sources in the real network
N_SOURCES_NULL = 200  # BFS sources in each random network
N_NULL = 5            # random networks
N_LOUVAIN = 5         # Louvain runs, each with its own seed
N_SWEEPS = 20         # double-sweep starting points


def distance_sample(G, n_sources, seed):
    """BFS from random vertices. Returns mean, 95% margin and histogram."""
    sources = random.Random(seed).sample(list(G), n_sources)
    hist, means, ecc = np.zeros(50, dtype=int), [], []
    for s in sources:
        h = np.bincount(list(nx.single_source_shortest_path_length(G, s).values()))
        hist[:len(h)] += h
        means.append((h * np.arange(len(h))).sum() / (len(G) - 1))
        ecc.append(len(h) - 1)
    hist[0] = 0                       # distance from a vertex to itself
    margin = 1.96 * np.std(means, ddof=1) / np.sqrt(n_sources)
    return np.mean(means), margin, np.trim_zeros(hist, "b"), ecc


def double_sweep(G, seed):
    """BFS to the farthest vertex, then BFS again from it."""
    best, smallest = 0, len(G)
    for s in random.Random(seed).sample(list(G), N_SWEEPS):
        d = nx.single_source_shortest_path_length(G, s)
        far = max(d, key=d.get)
        smallest = min(smallest, d[far])
        best = max(best, max(nx.single_source_shortest_path_length(G, far).values()))
    return best, smallest


def louvain(G, seed):
    parts = nx.community.louvain_communities(G, seed=seed)
    return nx.community.modularity(G, parts), sorted(map(len, parts), reverse=True)


def louvain_real(seed):
    return louvain(largest_component(load_human()), seed)


def null_model(seed):
    """Random network with the same degrees, made by swapping edge ends."""
    G = largest_component(load_human())
    m = G.number_of_edges()
    nx.double_edge_swap(G, nswap=5 * m, max_tries=100 * m, seed=seed)
    G = largest_component(G)
    q, sizes = louvain(G, seed)
    return {"seed": seed, "nodes": len(G),
            "average_clustering": nx.average_clustering(G),
            "transitivity": nx.transitivity(G),
            "average_distance": distance_sample(G, N_SOURCES_NULL, seed)[0],
            "assortativity": nx.degree_assortativity_coefficient(G),
            "modularity": q, "communities": len(sizes)}


def main():
    G = load_human()
    C = largest_component(G)
    deg = np.array(sorted((d for _, d in G.degree()), reverse=True))
    n, m = len(G), G.number_of_edges()
    small = [sorted(G.nodes[v]["symbol"] for v in c)
             for c in sorted(nx.connected_components(G), key=len)[:-1]]

    mean_d, margin, hist, ecc = distance_sample(C, N_SOURCES, SEED)
    cumulative = np.cumsum(hist) / hist.sum()
    low, min_ecc = double_sweep(C, SEED)
    seeds = [SEED + i for i in range(N_LOUVAIN)]
    with ProcessPoolExecutor(4) as pool:
        real_l = pool.map(louvain_real, seeds)
        null = pool.map(null_model, [SEED + i for i in range(N_NULL)])
        real_l, null = list(real_l), pd.DataFrame(list(null))

    r = {
        "nodes": n, "edges": m, "density": nx.density(G),
        "degree_mean": deg.mean(), "degree_median": float(np.median(deg)),
        "degree_max": int(deg[0]), "degree_1_fraction": (deg == 1).mean(),
        "top1pct_vertices": int(np.ceil(n / 100)),
        "top1pct_share_of_edge_ends": deg[:int(np.ceil(n / 100))].sum() / (2 * m),
        "degree_above_mean_fraction": (deg > deg.mean()).mean(),
        "components": nx.number_connected_components(G),
        "largest_component_nodes": len(C),
        "largest_component_edges": C.number_of_edges(),
        "small_components": small,
        "average_distance": mean_d, "average_distance_95_margin": margin,
        "pairs_within_3": cumulative[3], "pairs_within_4": cumulative[4],
        "diameter_lower_bound": max(low, max(ecc)),
        "diameter_upper_bound": 2 * min(min_ecc, min(ecc)),
        "average_clustering": nx.average_clustering(C),
        "transitivity": nx.transitivity(C),
        "triangles": sum(nx.triangles(C).values()) // 3,
        "clustering_equal_density_random": nx.density(C),
        "assortativity": nx.degree_assortativity_coefficient(C),
        "louvain": [{"seed": s, "modularity": q, "communities": len(z),
                     "sizes": z} for s, (q, z) in zip(seeds, real_l)],
        "distance_histogram": hist.tolist(),
        "random_mean": null.drop(columns="seed").mean().to_dict(),
        "random_min": null.drop(columns="seed").min().to_dict(),
        "random_max": null.drop(columns="seed").max().to_dict(),
    }
    text = json.dumps(r, indent=1, default=float)
    (RESULTS / "04_global_properties.json").write_text(text)
    null.to_csv(RESULTS / "04_random_networks.csv", index=False)
    print(text)


if __name__ == "__main__":
    main()
