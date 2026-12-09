"""Phase 2, step 3: build the human network used in the analyses.

1. Remove non-human proteins.
2. Merge IDs that NCBI has replaced, so each gene is one vertex.
3. Remove vertices that NCBI does not classify as proteins (RNA genes,
   pseudogenes, unknown) and withdrawn IDs.
4. Remove self-loops.
5. Remove vertices left without edges.
"""
import networkx as nx
import pandas as pd

from config import GENE_TYPES, HUMAN_PPI, HUMAN_TAXID, RESULTS
from network_io import load_genes, load_human, load_raw

G = load_raw()
genes = load_genes()
raw_genes = genes.loc[list(G)]
out = ["Cleaning steps", "--------------"]


def log(label, H):
    out.append(f"{label}: {H.number_of_nodes()} nodes, {H.number_of_edges()} edges")


def mean_clustering(H):
    H = nx.Graph(H)
    H.remove_edges_from(list(nx.selfloop_edges(H)))
    return nx.average_clustering(H)


log("Original network", G)

# 1. Non-human proteins
is_human = genes["taxid"] == str(HUMAN_TAXID)
other = {v for v in G if not is_human[v]}
touching = sum((u in other) or (v in other) for u, v in G.edges())
both = sum((u in other) and (v in other) for u, v in G.edges())
H = G.subgraph(set(G) - other).copy()
log("1. Human proteins only", H)

# 2. Replaced IDs (follow the chain in case a replacement was also replaced)
def current(v):
    seen = {v}
    while genes.loc[v, "current_id"] not in ("", "0"):
        v = genes.loc[v, "current_id"]
        if v not in genes.index or v in seen:
            raise ValueError(f"Cannot resolve replaced ID {v}")
        seen.add(v)
    return v


new_id = {v: current(v) for v in H}
replaced = [v for v in H if new_id[v] != v]
assert all(is_human[v] for v in new_id.values())
H = nx.relabel_nodes(H, new_id)          # vertices with the same new ID merge
log("2. Replaced IDs merged", H)

# 3. Keep proteins. "other" holds immunoglobulin and T-cell receptor genes,
# which do produce proteins.
gene_type = pd.read_csv(GENE_TYPES, dtype=str).set_index("GeneID")["type_of_gene"]
types = pd.Series({v: gene_type.get(v, "withdrawn ID") for v in H})
H.remove_nodes_from(types.index[~types.isin(["protein-coding", "other"])])
log("3. Non-protein genes removed", H)

# 4. Self-loops (the course defines edges between different vertices)
H.remove_edges_from(list(nx.selfloop_edges(H)))
log("4. Self-loops removed", H)

# 5. Vertices without edges
isolated = list(nx.isolates(H))
H.remove_nodes_from(isolated)
log("5. Isolated vertices removed", H)

# Save with sorted edges so the file is identical in every run
edges = sorted(tuple(sorted(e, key=int)) for e in H.edges())
HUMAN_PPI.write_text("".join(f"{u}\t{v}\n" for u, v in edges))

K = load_human()
assert set(K) == set(H) and K.number_of_edges() == H.number_of_edges()
assert nx.number_of_selfloops(K) == 0

sizes = sorted((len(c) for c in nx.connected_components(K)), reverse=True)
deg1 = [sum(G.degree(v) == 1 for v in group) / len(group)
        for group in (other, set(G) - other)]
top = sorted(K, key=lambda v: (-K.degree(v), int(v)))[:15]
out += ["", f"Non-human nodes: {len(other)} ({len(other) / len(G):.1%})",
        f"Edges touching a non-human node: {touching} "
        f"({touching / G.number_of_edges():.1%})",
        f"Edges between two non-human nodes: {both}",
        f"Nodes with degree 1: non-human {deg1[0]:.1%}, human {deg1[1]:.1%}",
        f"Mean clustering: original {mean_clustering(G):.4f}, "
        f"clean {mean_clustering(K):.4f}",
        f"Replaced human IDs: {len(replaced)}",
        f"Isolated vertices removed: {len(isolated)}",
        f"Component sizes: {sizes}",
        "Repeated symbols: "
        f"{genes.loc[list(K), 'symbol'].duplicated(keep=False).sum()}",
        "Highest degree: " + ", ".join(
            f"{K.nodes[v]['symbol']} ({K.degree(v)})" for v in top),
        "", "Human vertices by gene type:", types.value_counts().to_string(),
        "", "Original nodes by species:",
        raw_genes["species"].value_counts().head(12).to_string()]
report = "\n".join(out) + "\n"
print(report)
(RESULTS / "03_cleaning.txt").write_text(report)
