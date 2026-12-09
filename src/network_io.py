"""Functions to load the networks, following the professor's example.py."""
import networkx as nx
import pandas as pd

from config import GENE_MAP, HUMAN_PPI, RAW_PPI


def load_raw():
    """Load the original SNAP file as an undirected, unweighted graph.

    The file has no header and ends its lines with a bare carriage return.
    Opening it in text mode makes Python translate '\\r' into '\\n';
    nx.read_edgelist opens files in binary mode and would see a single line.
    """
    with open(RAW_PPI, newline=None) as f:
        return nx.parse_edgelist(f, delimiter=",", nodetype=str, data=False)


def load_genes():
    """Load the gene table. keep_default_na=False stops pandas from reading
    a gene called "NA" or "NAN" as a missing value."""
    return pd.read_csv(GENE_MAP, dtype=str,
                       keep_default_na=False).set_index("entrez_id")


def load_human():
    """Load the cleaned human network, with gene symbols as node attribute."""
    G = nx.read_edgelist(HUMAN_PPI, delimiter="\t", nodetype=str, data=False)
    genes = load_genes()["symbol"]
    nx.set_node_attributes(G, {v: genes[v] for v in G}, "symbol")
    return G


def ordered_subgraph(G, vertices):
    """Subgraph that keeps the vertex order of G.

    G.subgraph(set) can list the vertices in a different order in each run,
    which would change the result of seeded random algorithms.
    """
    H = nx.Graph()
    H.add_nodes_from((v, d) for v, d in G.nodes(data=True) if v in vertices)
    H.add_edges_from((u, v) for u, v in G.edges() if u in vertices)
    return H


def largest_component(G):
    """Largest connected component of G, as an independent graph."""
    return ordered_subgraph(G, max(nx.connected_components(G), key=len))
