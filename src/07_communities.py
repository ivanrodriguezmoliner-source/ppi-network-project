"""Task 3, analysis C: Louvain community detection.

Question: do the communities match known protein complexes and pathways?
Runs before the betweenness analysis, which uses the communities.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from config import DATA, RESULTS, SEED
from network_io import largest_component, load_human
from stats_tools import fdr, nmi

RESOLUTIONS = [1, 5]     # 1 = standard modularity; 5 favours smaller groups
N_RUNS = 10
N_RANDOM = 1000


def run(args):
    resolution, seed = args
    C = largest_component(load_human())
    parts = nx.community.louvain_communities(C, resolution=resolution, seed=seed)
    parts = sorted(parts, key=lambda p: (-len(p), min(map(int, p))))
    label = {v: i for i, p in enumerate(parts) for v in p}
    return (np.array([label[v] for v in C]),
            nx.community.modularity(C, parts),
            nx.community.modularity(C, parts, resolution=resolution))


def load_sets(name):
    s = pd.read_csv(DATA / f"reference/{name}.csv", dtype=str)
    return s.groupby(["set_id", "set_name"])["entrez_id"].apply(set)


def main():
    C = largest_component(load_human())
    ids = list(C)
    pos = {v: i for i, v in enumerate(ids)}
    table = pd.DataFrame({"entrez_id": ids,
                          "symbol": [C.nodes[v]["symbol"] for v in ids]})
    sources = {"Reactome": load_sets("pathways"), "Complex": load_sets("complexes")}
    rng = np.random.default_rng(SEED)
    lines, rows = [], []
    jobs = [(g, SEED + i) for g in RESOLUTIONS for i in range(N_RUNS)]
    with ProcessPoolExecutor(5) as pool:
        out = list(pool.map(run, jobs))

    for k, g in enumerate(RESOLUTIONS):
        group = out[k * N_RUNS:(k + 1) * N_RUNS]
        best = int(np.argmax([x[2] for x in group]))
        lab, q = group[best][0], group[best][1]
        table[f"community_r{g}"] = lab
        size = np.bincount(lab)
        agree = [nmi(a[0], b[0]) for a, b in combinations(group, 2)]
        lines += [f"=== Resolution {g} (best seed {SEED + best})",
                  f"Modularity {q:.4f}; over {N_RUNS} seeds "
                  f"{min(x[1] for x in group):.4f}-{max(x[1] for x in group):.4f}",
                  f"Communities {len(size)} (over seeds "
                  f"{sorted(x[0].max() + 1 for x in group)}); sizes {size[:20].tolist()}; "
                  f"with >= 10 proteins: {(size >= 10).sum()}",
                  f"Agreement between seeds (NMI): mean {np.mean(agree):.3f}, "
                  f"min {min(agree):.3f}"]

        # Enrichment: hypergeometric test, background = annotated proteins
        for source, sets in sources.items():
            background = {v for s in sets for v in s if v in pos}
            in_bg = np.array([v in background for v in ids])
            found = []
            for c in range(len(size)):
                n = int(((lab == c) & in_bg).sum())
                if n < 5:
                    continue
                for (sid, name), s in sets.items():
                    s = s & background
                    if not 5 <= len(s) <= 500:
                        continue
                    x = sum(lab[pos[v]] == c for v in s)
                    if x >= 3:
                        p = stats.hypergeom.sf(x - 1, len(background), len(s), n)
                    else:
                        p = 1.0
                    found.append((g, c, int(size[c]), source, sid, name, x, len(s),
                                  n, len(background),
                                  x / n / (len(s) / len(background)), p))
            f = pd.DataFrame(found, columns=[
                "resolution", "community", "community_size", "source", "set_id",
                "set_name", "overlap", "set_size", "annotated_in_community",
                "background", "fold", "p"])
            f["fdr"] = fdr(f["p"])
            f = f[f["fdr"] < 0.05].sort_values(["community", "p"])
            rows.append(f)
            big = {c for c in range(len(size)) if size[c] >= 10}
            lines.append(f"{source}: {len(f)} enriched pairs; "
                         f"{len(set(f['community']) & big)} of {len(big)} communities "
                         f"with >= 10 proteins have at least one (FDR < 0.05)")

        # Are the members of a complex placed together more than by chance?
        members = [np.array([pos[v] for v in s if v in pos])
                   for s in sources["Complex"]]
        members = [m for m in {tuple(sorted(m)) for m in members} if len(m) >= 3]
        members = [np.array(m) for m in sorted(members)]

        def together(labels):
            whole = np.mean([len(set(labels[m])) == 1 for m in members])
            major = np.mean([np.bincount(labels[m]).max() / len(m) for m in members])
            return whole, major

        real = together(lab)
        null = np.array([together(rng.permutation(lab)) for _ in range(N_RANDOM)])
        lines += [f"Complexes with >= 3 proteins: {len(members)}",
                  f"Entirely in one community: {real[0]:.1%} (random "
                  f"{null[:, 0].mean():.1%}, max {null[:, 0].max():.1%})",
                  f"Mean share in the main community: {real[1]:.1%} (random "
                  f"{null[:, 1].mean():.1%}, max {null[:, 1].max():.1%}); "
                  f"p <= {1 / (N_RANDOM + 1):.4f}", ""]

    table["degree"] = [C.degree(v) for v in ids]
    table.to_csv(RESULTS / "07_communities.csv", index=False)
    e = pd.concat(rows)
    e.to_csv(RESULTS / "07_enrichment.csv", index=False)
    for g in RESOLUTIONS:
        lines.append(f"--- Top terms, resolution {g}")
        for c in range(12):
            sub = table[table[f"community_r{g}"] == c].nlargest(6, "degree")
            lines.append(f"C{c} n={(table[f'community_r{g}'] == c).sum()} "
                         f"hubs: {', '.join(sub['symbol'])}")
            x = e[(e["resolution"] == g) & (e["community"] == c)]
            for source in sources:
                for _, r in x[x["source"] == source].head(3).iterrows():
                    lines.append(f"    {source}: {r['set_name']} {r['overlap']}/"
                                 f"{r['set_size']} x{r['fold']:.1f} FDR {r['fdr']:.1e}")
    text = "\n".join(lines) + "\n"
    print(text)
    (RESULTS / "07_communities.txt").write_text(text)


if __name__ == "__main__":
    main()
