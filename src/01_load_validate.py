"""Phase 2, step 1: load the raw network and check it against SNAP."""
import networkx as nx

from config import (RAW_PPI, RESULTS, SNAP_EDGES, SNAP_LARGEST_COMPONENT,
                    SNAP_NODES)
from network_io import load_raw

# File format check: every line must be two integers.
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
assert G.number_of_edges() == SNAP_EDGES == len(lines)  # so no duplicate edges
assert sizes[0] == SNAP_LARGEST_COMPONENT

report = f"""Raw network validation
----------------------
Lines in file: {len(lines)}
Number of nodes: {G.number_of_nodes()} (SNAP: {SNAP_NODES})
Number of edges: {G.number_of_edges()} (SNAP: {SNAP_EDGES})
Self-loops: {loops}
Edges between different proteins: {G.number_of_edges() - loops}
Connected components: {len(sizes)}
Component sizes: {sizes}
"""
print(report)
(RESULTS / "01_raw_validation.txt").write_text(report)
