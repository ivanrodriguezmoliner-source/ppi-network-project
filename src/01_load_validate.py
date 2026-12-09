"""Load the raw SNAP network and check it."""
import networkx as nx

from config import (RAW_PPI, RESULTS, SNAP_EDGES, SNAP_LARGEST_COMPONENT,
                    SNAP_NODES)
from network_io import load_raw

with open(RAW_PPI, newline=None) as f:
    lines = f.read().splitlines()
for number, line in enumerate(lines, 1):
    fields = line.split(",")
    if len(fields) != 2 or not all(x.isdigit() for x in fields):
        raise ValueError(f"Unexpected content in line {number}: {line!r}")

G = load_raw()
sizes = sorted((len(c) for c in nx.connected_components(G)), reverse=True)
loops = nx.number_of_selfloops(G)

assert G.number_of_nodes() == SNAP_NODES
assert G.number_of_edges() == SNAP_EDGES == len(lines)
assert sizes[0] == SNAP_LARGEST_COMPONENT

report = "\n".join([
    "Raw network validation",
    "----------------------",
    f"Lines in file: {len(lines)}",
    f"Number of nodes: {G.number_of_nodes()} (SNAP: {SNAP_NODES})",
    f"Number of edges: {G.number_of_edges()} (SNAP: {SNAP_EDGES})",
    f"Self-loops: {loops}",
    f"Edges between different proteins: {G.number_of_edges() - loops}",
    f"Connected components: {len(sizes)}",
    f"Component sizes: {sizes}",
]) + "\n"
print(report)
(RESULTS / "01_raw_validation.txt").write_text(report)
