"""Loading the networks."""
import networkx as nx
import pandas as pd

from config import GENE_MAP, HUMAN_PPI, RAW_PPI


def load_raw():
    with open(RAW_PPI, newline=None) as f:
        return nx.parse_edgelist(f, delimiter=",", nodetype=str, data=False)


def load_genes():
    return pd.read_csv(GENE_MAP, dtype=str,
                       keep_default_na=False).set_index("entrez_id")


def load_human():
    G = nx.read_edgelist(HUMAN_PPI, delimiter="\t", nodetype=str, data=False)
    genes = load_genes()["symbol"]
    nx.set_node_attributes(G, {v: genes[v] for v in G}, "symbol")
    return G


def ordered_subgraph(G, vertices):
    H = nx.Graph()
    H.add_nodes_from((v, d) for v, d in G.nodes(data=True) if v in vertices)
    H.add_edges_from((u, v) for u, v in G.edges() if u in vertices)
    return H


def largest_component(G):
    return ordered_subgraph(G, max(nx.connected_components(G), key=len))
