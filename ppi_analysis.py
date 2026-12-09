"""Complete analysis of the human protein interaction network in one file.

Equivalent to running src/01 to src/13 in order. See README.md.
"""
import csv
import datetime
import gzip
import io
import json
import random
import re
import shutil
import tempfile
import time
import urllib.parse
import urllib.request
import zipfile
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats
from scipy import sparse

ROOT = Path(__file__).resolve().parent
RAW_PPI = ROOT / "PP-Pathways_ppi.csv"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
GENE_MAP = DATA / "gene_mapping.csv"
GENE_TYPES = DATA / "gene_types.csv"
HUMAN_PPI = DATA / "human_ppi_clean.tsv"
SEED = 42
HUMAN_TAXID = 9606
SNAP_NODES = 21557
SNAP_EDGES = 342353
SNAP_LARGEST_COMPONENT = 21521
for folder in (DATA, RESULTS, FIGURES / "slides"):
    folder.mkdir(parents=True, exist_ok=True)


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


def auc(positive, negative):
    p, n = len(positive), len(negative)
    ranks = stats.rankdata(np.concatenate([positive, negative]))
    return (ranks[:p].sum() - p * (p + 1) / 2) / (p * n)


def fdr(p):
    return stats.false_discovery_control(np.asarray(p), method="bh")


def nmi(a, b):
    t = np.zeros((a.max() + 1, b.max() + 1))
    np.add.at(t, (a, b), 1)
    t /= t.sum()
    pa, pb = t.sum(1), t.sum(0)
    nz = t > 0
    mi = (t[nz] * np.log(t[nz] / np.outer(pa, pb)[nz])).sum()
    h = -sum((x[x > 0] * np.log(x[x > 0])).sum() for x in (pa, pb))
    return 2 * mi / h


matplotlib.use("Agg")
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
GREY, LIGHT, INK = "#8a8984", "#d9d8d3", "#0b0b0b"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": GREY, "axes.grid": True,
    "grid.color": "#ecebe7", "axes.axisbelow": True, "legend.frameon": False,
    "svg.hashsalt": "ppi", "pdf.fonttype": 42})


def save(fig, name):
    fig.savefig(FIGURES / f"{name}.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIGURES / f"{name}.pdf", bbox_inches="tight",
                metadata={"CreationDate": None})
    plt.close(fig)


def annotate(ax, x, y, text, dx=5, dy=4, **kw):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=8, color=INK, **kw)


def load_validate():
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


def map_ids():
    TYPES_URL = ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
                 "Homo_sapiens.gene_info.gz")
    URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    BATCH = 300
    PAUSE = 0.5


    def fetch(ids):
        body = urllib.parse.urlencode(
            {"db": "gene", "retmode": "json", "id": ",".join(ids)}).encode()
        for attempt in range(5):
            try:
                with urllib.request.urlopen(URL, body, timeout=90) as r:
                    return json.load(r)["result"]
            except (OSError, ValueError, KeyError):
                time.sleep(3 * (attempt + 1))
        raise RuntimeError("NCBI did not answer after 5 attempts")


    def describe(ids, in_raw):
        today = datetime.date.today().isoformat()
        rows = []
        for i in range(0, len(ids), BATCH):
            batch = ids[i:i + BATCH]
            result = fetch(batch)
            for x in batch:
                g = result.get(x, {})
                if not g or "error" in g:
                    raise RuntimeError(f"NCBI has no record for ID {x}")
                rows.append({"entrez_id": x, "symbol": g["name"],
                             "description": g["description"],
                             "species": g["organism"]["scientificname"],
                             "taxid": str(g["organism"]["taxid"]),
                             "ncbi_status": g["status"],
                             "current_id": str(g["currentid"]),
                             "in_raw_network": in_raw, "retrieved": today})
            print(f"{len(rows)}/{len(ids)}", flush=True)
            time.sleep(PAUSE)
        return rows


    if GENE_MAP.exists():
        print(f"{GENE_MAP.name} already exists: nothing to download.")
    else:
        ids = sorted(load_raw(), key=int)
        rows = describe(ids, True)
        new = {r["current_id"] for r in rows} - set(ids) - {"", "0"}
        rows += describe(sorted(new, key=int), False)
        pd.DataFrame(rows).to_csv(GENE_MAP, index=False)
    if GENE_TYPES.exists():
        print(f"{GENE_TYPES.name} already exists: nothing to download.")
    else:
        with urllib.request.urlopen(TYPES_URL, timeout=180) as r:
            text = gzip.decompress(r.read()).decode()
        t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str, keep_default_na=False)
        t = t[t["GeneID"].isin(pd.read_csv(GENE_MAP, dtype=str)["entrez_id"])]
        t[["GeneID", "type_of_gene"]].to_csv(GENE_TYPES, index=False)


def clean():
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
    is_human = genes["taxid"] == str(HUMAN_TAXID)
    other = {v for v in G if not is_human[v]}
    touching = sum((u in other) or (v in other) for u, v in G.edges())
    both = sum((u in other) and (v in other) for u, v in G.edges())
    H = G.subgraph(set(G) - other).copy()
    log("1. Human proteins only", H)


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
    H = nx.relabel_nodes(H, new_id)
    log("2. Replaced IDs merged", H)
    gene_type = pd.read_csv(GENE_TYPES, dtype=str).set_index("GeneID")["type_of_gene"]
    types = pd.Series({v: gene_type.get(v, "withdrawn ID") for v in H})
    H.remove_nodes_from(types.index[~types.isin(["protein-coding", "other"])])
    log("3. Non-protein genes removed", H)
    H.remove_edges_from(list(nx.selfloop_edges(H)))
    log("4. Self-loops removed", H)
    isolated = list(nx.isolates(H))
    H.remove_nodes_from(isolated)
    log("5. Isolated vertices removed", H)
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


N_SOURCES = 1000
N_SOURCES_NULL = 200
N_NULL = 5
N_LOUVAIN = 5
N_SWEEPS = 20


def distance_sample(G, n_sources, seed):
    sources = random.Random(seed).sample(list(G), n_sources)
    hist, means, ecc = np.zeros(50, dtype=int), [], []
    for s in sources:
        h = np.bincount(list(nx.single_source_shortest_path_length(G, s).values()))
        hist[:len(h)] += h
        means.append((h * np.arange(len(h))).sum() / (len(G) - 1))
        ecc.append(len(h) - 1)
    hist[0] = 0
    margin = 1.96 * np.std(means, ddof=1) / np.sqrt(n_sources)
    return np.mean(means), margin, np.trim_zeros(hist, "b"), ecc


def double_sweep(G, seed):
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


def global_properties():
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


def download_reference():
    REF = DATA / "reference"
    URLS = {
        "pathways": "https://reactome.org/download/current/NCBI2Reactome.txt",
        "complexes": "https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv",
        "uniprot": "https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=tsv&fields=accession,xref_geneid",
        "essential": "https://raw.githubusercontent.com/hart-lab/bagel/master/CEGv2.txt",
        "biogrid": "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ORGANISM-LATEST.tab3.zip",
    }


    def request(name):
        return urllib.request.Request(
            URLS[name], headers={"User-Agent": "ppi-course-project/1.0"})


    def connect(name):
        for attempt in range(6):
            try:
                return urllib.request.urlopen(request(name), timeout=180)
            except OSError as error:
                print(f"{name}: {error}, retrying")
                time.sleep(15 * (attempt + 1))
        raise RuntimeError(f"Could not download {URLS[name]}")


    def get(name):
        with connect(name) as r:
            return r.read().decode("utf-8")


    genes = load_genes()
    replaced = {v: c for v, c in genes["current_id"].items() if c not in ("", "0")}
    network = set(load_human())


    def to_network(ids):
        return sorted({replaced.get(i, i) for i in ids} & network, key=int)


    def pathways():
        t = pd.read_csv(io.StringIO(get("pathways")), sep="\t", header=None, dtype=str,
                        names=["entrez", "set_id", "url", "name", "evidence", "species"])
        t = t[t["species"] == "Homo sapiens"]
        return [(k, n, v) for (k, n), g in t.groupby(["set_id", "name"])
                for v in to_network(g["entrez"])]


    def complexes():
        up = pd.read_csv(io.StringIO(get("uniprot")), sep="\t", dtype=str).fillna("")
        to_gene = {a: [x for x in g.split(";") if x]
                   for a, g in zip(up["Entry"], up["GeneID"])}
        t = pd.read_csv(io.StringIO(get("complexes")), sep="\t", dtype=str,
                        quoting=csv.QUOTE_NONE)
        rows = []
        for _, c in t.iterrows():
            members = re.findall(r"\b([A-Z][A-Z0-9]{5,9})(?:-\d+|-PRO_\d+)?\(",
                                 c["Expanded participant list"])
            ids = [g for m in members for g in to_gene.get(m, [])]
            rows += [(c["#Complex ac"], c["Recommended name"], v)
                     for v in to_network(ids)]
        return rows


    def essential():
        t = pd.read_csv(io.StringIO(get("essential")), sep="\t", dtype=str)
        return [("CEGv2", "Core-essential genes", v) for v in to_network(t["ENTREZ_ID"])]


    def biogrid():
        year_of = re.compile(r"\((\d{4})\)")
        pairs = {}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "biogrid.zip"
            with connect("biogrid") as r, \
                    open(path, "wb") as f:
                shutil.copyfileobj(r, f)
            with zipfile.ZipFile(path) as z:
                member = next(n for n in z.namelist() if "Homo_sapiens" in n)
                print("BioGRID file:", member)
                (REF / "biogrid_release.txt").write_text(member + "\n")
                with z.open(member) as f:
                    rows = csv.DictReader(io.TextIOWrapper(f, "utf-8"), delimiter="\t",
                                          quoting=csv.QUOTE_NONE)
                    for x in rows:
                        if x["Experimental System Type"] != "physical":
                            continue
                        a = x["Entrez Gene Interactor A"]
                        b = x["Entrez Gene Interactor B"]
                        a, b = replaced.get(a, a), replaced.get(b, b)
                        if a == b or a not in network or b not in network:
                            continue
                        key = tuple(sorted((a, b), key=int))
                        y = year_of.search(x["Author"])
                        p = pairs.setdefault(key, [set(), 9999])
                        p[0].add(x["Publication Source"])
                        if y:
                            p[1] = min(p[1], int(y.group(1)))
        return [(a, b, len(p), y) for (a, b), (p, y) in sorted(pairs.items())]


    REF.mkdir(exist_ok=True)
    for name, function, columns in [
            ("pathways", pathways, ["set_id", "set_name", "entrez_id"]),
            ("complexes", complexes, ["set_id", "set_name", "entrez_id"]),
            ("essential", essential, ["set_id", "set_name", "entrez_id"]),
            ("biogrid", biogrid, ["a", "b", "papers", "first_year"])]:
        out = REF / f"{name}.csv"
        if out.exists():
            print(out.name, "already exists")
            continue
        t = pd.DataFrame(function(), columns=columns)
        t.to_csv(out, index=False)
        with open(REF / "download_dates.txt", "a") as f:
            f.write(f"{name}\t{datetime.date.today()}\t{URLS[name]}\n")
        print(out.name, len(t), "rows", "" if name == "biogrid" else
              f"{t['set_id'].nunique()} sets, {t['entrez_id'].nunique()} proteins")


def hubs():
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
    n_hub = int(np.ceil(len(t) / 100))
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


RESOLUTIONS = [1, 5]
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


def communities():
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


K_SOURCES = 2000
N_BATCHES = 4


def batch(seed):
    C = largest_component(load_human())
    b = nx.betweenness_centrality(C, k=K_SOURCES, seed=seed)
    return [b[v] for v in C]


def bottlenecks():
    C = largest_component(load_human())
    ids = list(C)
    with ProcessPoolExecutor(4) as pool:
        B = np.array(list(pool.map(batch, [SEED + i for i in range(N_BATCHES)])))
    t = pd.DataFrame({"entrez_id": ids,
                      "symbol": [C.nodes[v]["symbol"] for v in ids],
                      "degree": [C.degree(v) for v in ids],
                      "betweenness": B.mean(0),
                      "batch_sd": B.std(0, ddof=1)}).set_index("entrez_id")
    t["reliable"] = t["betweenness"] > 3 * t["batch_sd"] / np.sqrt(N_BATCHES)
    t["leaf_neighbours"] = [sum(C.degree(u) == 1 for u in C[v]) for v in ids]
    com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                      ).set_index("entrez_id")["community_r1"]
    t["community"] = com

    t["participation"] = [1 - sum(
        (x / C.degree(v)) ** 2 for x in np.bincount([com[u] for u in C[v]]))
        for v in ids]
    essential = set(pd.read_csv(DATA / "reference/essential.csv",
                                dtype=str)["entrez_id"])
    t["core_essential"] = t.index.isin(essential)

    top = int(round(0.2 * len(t)))
    hub = t["degree"].rank(ascending=False, method="first") <= top
    bot = t["betweenness"].rank(ascending=False, method="first") <= top
    t["class"] = np.select([hub & bot, ~hub & bot, hub & ~bot],
                           ["hub-bottleneck", "non-hub bottleneck",
                            "hub, not bottleneck"], "neither")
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


def link_prediction():
    METHODS = ["jaccard", "adamic_adar", "l3", "degree"]
    TOP = 10000
    KS = [100, 500, 1000, 5000, 10000]
    MIN_DEGREE = 10
    MAX_PERCENTILE = 95
    rng = np.random.default_rng(SEED)
    C = largest_component(load_human())
    ids = list(C)
    n = len(ids)
    pos = {v: i for i, v in enumerate(ids)}
    symbol = [C.nodes[v]["symbol"] for v in ids]
    edges = np.array([sorted((pos[u], pos[v])) for u, v in C.edges()])


    def matrix(e):
        A = sparse.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), (n, n))
        return (A + A.T).tocsr()


    def weights(A):
        k = np.asarray(A.sum(1)).ravel()
        with np.errstate(divide="ignore"):
            aa = np.where(k > 1, 1 / np.log(np.maximum(k, 1.5)), 0)
            root = np.where(k > 0, 1 / np.sqrt(k), 0)
        D = sparse.diags(root)
        return k, aa, (A @ sparse.diags(aa)).tocsr(), (D @ A @ D).tocsr()


    def score_rows(A, w, rows):
        k, _, Aaa, M = w
        X = A[rows]
        common = (X @ A).toarray()
        return {"jaccard": common / np.maximum(k[rows][:, None] + k[None] - common, 1),
                "adamic_adar": (Aaa[rows] @ A).toarray(),
                "l3": (X @ M) .toarray() @ A,
                "degree": k[rows][:, None] * k[None]}


    def score_pairs(A, w, pairs):
        out = {m: np.empty(len(pairs)) for m in METHODS}
        first = np.unique(pairs[:, 0])
        for i in range(0, len(first), 500):
            rows = first[i:i + 500]
            where = np.flatnonzero(np.isin(pairs[:, 0], rows))
            local = np.searchsorted(rows, pairs[where, 0])
            s = score_rows(A, w, rows)
            for m in METHODS:
                out[m][where] = np.asarray(s[m])[local, pairs[where, 1]]
        return out


    def moderate(A):
        k = np.asarray(A.sum(1)).ravel()
        return (k >= MIN_DEGREE) & (k <= np.percentile(k, MAX_PERCENTILE))


    def top_candidates(A, w, allowed=None):
        allowed = np.ones(n, bool) if allowed is None else allowed
        best = {m: (np.empty(0), np.empty((0, 2), int)) for m in METHODS}
        for i in range(0, n, 500):
            rows = np.arange(i, min(i + 500, n))
            ok = (A[rows].toarray() == 0) & (np.arange(n)[None] > rows[:, None])
            ok &= allowed[rows][:, None] & allowed[None]
            for m, s in score_rows(A, w, rows).items():
                s = np.where(ok, np.asarray(s), -1)
                take = np.argpartition(-s.ravel(), TOP)[:TOP]
                r, c = np.unravel_index(take, s.shape)
                value = np.concatenate([best[m][0], s[r, c]])
                pair = np.vstack([best[m][1], np.c_[rows[r], c]])
                order = np.lexsort((pair[:, 1], pair[:, 0], -value))[:TOP]
                best[m] = (value[order], pair[order])
        return best


    def random_non_edges(A, size, degree_weighted, allowed=None):
        k = np.asarray(A.sum(1)).ravel()
        k = k if allowed is None else k * allowed
        p = k / k.sum() if degree_weighted else None
        if allowed is not None and not degree_weighted:
            p = allowed / allowed.sum()
        taken = {tuple(e) for e in edges}
        out = []
        while len(out) < size:
            for u, v in rng.choice(n, (size, 2), p=p):
                e = (min(u, v), max(u, v))
                if u != v and e not in taken and len(out) < size:
                    taken.add(e)
                    out.append(e)
        return np.array(out)


    lines = []
    mask = np.zeros(len(edges), bool)
    mask[rng.choice(len(edges), len(edges) // 10, replace=False)] = True
    hidden, train = edges[mask], edges[~mask]
    A = matrix(train)
    w = weights(A)
    T = nx.Graph()
    T.add_nodes_from(range(n))
    T.add_edges_from(train.tolist())
    check = hidden[:50]
    s = score_pairs(A, w, check)
    for name, f in (("jaccard", nx.jaccard_coefficient),
                    ("adamic_adar", nx.adamic_adar_index)):
        assert np.allclose(s[name], [x for *_, x in f(T, check.tolist())])
    positive = score_pairs(A, w, hidden)
    lines += [f"Test 1: {len(hidden)} hidden edges, {len(train)} kept",
              "method       AUC(random pairs)  AUC(pairs of similar degree)"]
    neg = [score_pairs(A, w, random_non_edges(A, len(hidden), d)) for d in (False, True)]
    auc_rows = []
    for m in METHODS:
        v = [auc(positive[m], x[m]) for x in neg]
        auc_rows.append((m, *v))
        lines.append(f"{m:12s} {v[0]:.3f}              {v[1]:.3f}")
    pd.DataFrame(auc_rows, columns=["method", "auc_random", "auc_degree"]).to_csv(
        RESULTS / "09_auc.csv", index=False)
    hidden_set = {tuple(e) for e in hidden.tolist()}
    prec = []
    for scope, allowed in (("all", None), ("restricted", moderate(A))):
        lines.append(f"Hidden edges among the k best predictions ({scope}):")
        for m, (v, pair) in top_candidates(A, w, allowed).items():
            hit = np.cumsum([tuple(p) in hidden_set for p in pair.tolist()])
            prec += [(scope, m, "hidden", k, hit[k - 1] / k) for k in KS]
            lines.append(f"{m:12s} " + "  ".join(f"k={k}: {hit[k - 1] / k:.1%}" for k in KS))
    A = matrix(edges)
    w = weights(A)
    bg = pd.read_csv(DATA / "reference/biogrid.csv", dtype={"a": str, "b": str})
    info = {}
    for a, b, papers, year in bg.itertuples(index=False):
        if a in pos and b in pos:
            info[tuple(sorted((pos[a], pos[b])))] = (papers, year)
    known = {tuple(x) for x in edges.tolist()}
    new = set(info) - known
    total = n * (n - 1) // 2 - len(edges)
    lines += ["", f"Test 2: {len(new)} pairs in current BioGRID and not in our network",
              f"Non-adjacent pairs {total}; chance level {len(new) / total:.2%}"]
    late = {e for e in new if 2018 <= info[e][1] < 9999}
    multi = {e for e in new if info[e][0] >= 2}
    member = {}
    for name in ("complexes", "pathways"):
        sets = pd.read_csv(DATA / f"reference/{name}.csv", dtype=str)
        member[name] = sets[sets["entrez_id"].isin(pos)].groupby("entrez_id")["set_id"].apply(set).to_dict()


    def shares(name, u, x):
        return bool(member[name].get(ids[u], set()) & member[name].get(ids[x], set()))


    mod = moderate(A)
    k_all = w[0]
    lines.append(f"Restricted test: {mod.sum()} proteins with degree "
                 f"{int(k_all[mod].min())}-{int(k_all[mod].max())}")
    rows = []
    for scope, allowed in (("all", None), ("restricted", mod)):
        lines += ["", f"=== {scope}"]
        for d, label in ((False, "random pairs"), (True, "pairs of similar degree")):
            r = random_non_edges(A, 20000, d, allowed).tolist()
            lines.append(f"{label}: reported now {np.mean([tuple(e) in new for e in r]):.2%}, "
                         f"share a complex {np.mean([shares('complexes', *e) for e in r]):.2%}, "
                         f"share a pathway {np.mean([shares('pathways', *e) for e in r]):.2%}")
        for m, (v, pair) in top_candidates(A, w, allowed).items():
            pair = pair.tolist()
            for label, target in (("now", new), ("first_2018_or_later", late),
                                  ("two_papers", multi)):
                hit = np.cumsum([tuple(p) in target for p in pair])
                prec += [(scope, m, label, k, hit[k - 1] / k) for k in KS]
                lines.append(f"{m:12s} {label:20s} " + "  ".join(
                    f"k={k}: {hit[k - 1] / k:.1%}" for k in KS))
            for rank, (value, (u, x)) in enumerate(zip(v[:1000], pair[:1000]), 1):
                papers, year = info.get((u, x), (0, 0))
                rows.append((scope, m, rank, ids[u], symbol[u], int(k_all[u]), ids[x],
                             symbol[x], int(k_all[x]), value, papers, year,
                             shares("complexes", u, x), shares("pathways", u, x)))
            last = rows[-1000:][:500]
            lines.append(f"{m:12s} top 500: share a complex {np.mean([z[-2] for z in last]):.1%}, "
                         f"share a pathway {np.mean([z[-1] for z in last]):.1%}")
    pd.DataFrame(prec, columns=["scope", "method", "target", "k", "precision"]).to_csv(
        RESULTS / "09_precision.csv", index=False)
    t = pd.DataFrame(rows, columns=["scope", "method", "rank", "id_a", "symbol_a", "degree_a",
                                    "id_b", "symbol_b", "degree_b", "score",
                                    "biogrid_papers", "biogrid_first_year",
                                    "share_complex", "share_pathway"])
    t.to_csv(RESULTS / "09_predictions.csv", index=False)
    for scope in ("all", "restricted"):
        for m in METHODS[:3]:
            x = t[(t["method"] == m) & (t["scope"] == scope)]
            lines += ["", f"Top 20 {m}, {scope}", x.head(20).drop(
                columns=["scope", "method", "id_a", "id_b"]).to_string(index=False)]
    text = "\n".join(lines) + "\n"
    print(text)
    (RESULTS / "09_link_prediction.txt").write_text(text)


def figures_global():
    r = json.loads((RESULTS / "04_global_properties.json").read_text())
    null = pd.read_csv(RESULTS / "04_random_networks.csv")
    G = load_human()
    deg = np.sort([d for _, d in G.degree()])
    k = np.unique(deg)
    ccdf = 1 - np.searchsorted(deg, k) / len(deg)
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    ax.loglog(k, ccdf, "o", ms=3, color=BLUE, label="Human interactome")
    x = np.arange(1, 100)
    y = stats.poisson.sf(x - 1, deg.mean())
    ax.loglog(x[y > 1e-5], y[y > 1e-5], "--", lw=2, color=GREY,
              label="Random network with the same mean degree")
    ax.axvline(deg.mean(), color=LIGHT, lw=1, zorder=0)
    ax.text(deg.mean() * .93, 2.5e-5, f"mean {deg.mean():.1f}", fontsize=8, ha="right")
    for v, dx, dy, align in (("351", -8, 4, "right"), ("4914", -8, 6, "right")):
        d = G.degree(v)
        annotate(ax, d, (deg >= d).mean(), G.nodes[v]["symbol"], dx, dy - 4, ha=align)
    ax.set(xlabel="Degree k (number of interaction partners)",
           ylabel="Fraction of proteins with degree ≥ k", ylim=(2e-5, 1.5))
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 1.2), fontsize=8)
    save(fig, "fig1_degree_distribution")
    h = np.array(r["distance_histogram"]) / sum(r["distance_histogram"])
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    b = ax.bar(range(1, len(h)), 100 * h[1:], width=.75, color=BLUE)
    ax.bar_label(b, [f"{100 * v:.1f}%" if v > .0005 else "<0.1%" for v in h[1:]], fontsize=8)
    ax.grid(axis="x", visible=False)
    ax.set(xlabel="Distance (edges in the shortest path)", ylabel="Pairs of proteins (%)",
           xticks=range(1, len(h)))
    save(fig, "fig2_distances")
    real = {"average_clustering": r["average_clustering"],
            "average_distance": r["average_distance"],
            "modularity": r["louvain"][0]["modularity"]}
    titles = ["Average clustering", "Average distance", "Modularity (Louvain)"]
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9))
    for ax, (key, value), title in zip(axes, real.items(), titles):
        b = ax.bar([0, 1], [value, null[key].mean()], color=[BLUE, LIGHT], width=.6)
        ax.bar_label(b, fmt="%.3f" if value < 1 else "%.2f", fontsize=8)
        ax.set(title=title, xticks=[0, 1], xticklabels=["Interactome", "Random,\nsame degrees"])
        ax.margins(y=.15)
        ax.grid(axis="x", visible=False)
    fig.tight_layout()
    save(fig, "fig3_real_vs_random")
    t = pd.read_csv(RESULTS / "06_hubs.csv", dtype={"entrez_id": str})
    fig, (a, c) = plt.subplots(1, 2, figsize=(9, 3.9), gridspec_kw={"width_ratios": [1.5, 1]})
    o, e = t[~t["core_essential"]], t[t["core_essential"]]
    a.loglog(o["degree"], o["eigenvector"], ".", ms=2.5, color=LIGHT,
             label="Other proteins", rasterized=True)
    a.loglog(e["degree"], e["eigenvector"], ".", ms=4, color=ORANGE,
             label="Core-essential genes", rasterized=True)
    place = {"APP": (5, -10), "NTRK1": (4, 5), "CUL3": (-8, 7),
             "TP53": (-4, -13), "DHX9": (-32, 5), "KRTAP10-3": (6, -3), "MDFI": (-8, -12),
             "MEOX2": (6, -3)}
    for s, (dx, dy) in place.items():
        x = t[t["symbol"] == s].iloc[0]
        a.plot(x["degree"], x["eigenvector"], "o", ms=5, mfc="none", mec="black")
        annotate(a, x["degree"], x["eigenvector"], s, dx, dy)
    a.set(xlabel="Degree", ylabel="Eigenvector centrality", title="a  Two ways of being a hub",
          ylim=(1e-7, .3), xlim=(.8, 5000))
    a.legend(loc="lower right", fontsize=8, markerscale=2)
    tenth = pd.qcut(t["degree"].rank(method="first"), 10, labels=range(1, 11))
    f = 100 * t.groupby(tenth, observed=True)["core_essential"].mean()
    b = c.bar(f.index.astype(int), f, color=BLUE, width=.75)
    c.bar_label(b, [f"{v:.1f}" if i in (0, 9) else "" for i, v in enumerate(f)], fontsize=8)
    base = 100 * t["core_essential"].mean()
    c.axhline(base, color=GREY, ls="--", lw=1)
    c.text(.6, base + .4, f"all proteins: {base:.1f}%", fontsize=8)
    c.set(xlabel="Degree decile (10 = highest degree)", ylabel="Core-essential genes (%)",
          title="b  Essential genes by degree", xticks=range(1, 11))
    c.grid(axis="x", visible=False)
    fig.tight_layout()
    save(fig, "fig4_hubs")


def figures_analyses():
    C = largest_component(load_human())
    com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                      ).set_index("entrez_id")["community_r1"]
    enriched = pd.read_csv(RESULTS / "07_enrichment.csv")


    def label(c):
        x = enriched[(enriched["resolution"] == 1) & (enriched["community"] == c)
                     & (enriched["source"] == "Reactome")]
        return "" if x.empty else x.iloc[0]["set_name"]


    t = pd.read_csv(RESULTS / "08_bottlenecks.csv", dtype={"entrez_id": str})
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.9), gridspec_kw={"width_ratios": [1.3, 1]})
    x = t[t["betweenness"] > 0]
    a.loglog(x["degree"], x["betweenness"], ".", ms=2.5, color=LIGHT, rasterized=True)
    place = {"APP": (6, -3), "ELAVL1": (-44, 2), "NTRK1": (6, -6), "GRB2": (-30, 4),
             "CUL3": (6, -8), "BAG3": (5, -10)}
    for s, (dx, dy) in place.items():
        y = t[t["symbol"] == s].iloc[0]
        a.plot(y["degree"], y["betweenness"], "o", ms=5, color=BLUE)
        annotate(a, y["degree"], y["betweenness"], s, dx, dy)
    a.set(xlabel="Degree", ylabel="Betweenness (estimated)", title="a  Betweenness and degree",
          ylim=(1e-8, .3), xlim=(.8, 8000))
    H = t[t["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
    H["fifth"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False) + 1
    f = 100 * H.groupby(["fifth", "class"])["core_essential"].mean().unstack()
    for shift, (name, color) in zip((-.2, .2), (("hub, not bottleneck", ORANGE),
                                               ("hub-bottleneck", BLUE))):
        bars = b.bar(f.index + shift, f[name], width=.36, color=color, label=name.capitalize())
        b.bar_label(bars, fmt="%.0f", fontsize=8)
    b.set(xlabel="Hubs grouped by degree (5 = highest)", ylabel="Core-essential genes (%)",
          title="b  Essential genes at similar degree", xticks=range(1, 6))
    b.grid(axis="x", visible=False)
    b.legend(fontsize=8)
    fig.tight_layout()
    save(fig, "fig5_bottlenecks")
    size = com.value_counts()
    big = [c for c in size.index if size[c] >= 100]
    Q = nx.Graph()
    for u, v in C.edges():
        i, j = com[u], com[v]
        if i != j and i in big and j in big:
            Q.add_edge(i, j, n=Q.get_edge_data(i, j, {"n": 0})["n"] + 1)
    for i, j, d in Q.edges(data=True):
        d["w"] = d["n"] / np.sqrt(size[i] * size[j])
    pos = nx.circular_layout(sorted(big))
    fig, ax = plt.subplots(figsize=(7.4, 5.6))
    wmax = max(d["w"] for *_, d in Q.edges(data=True))
    nx.draw_networkx_edges(Q, pos, ax=ax, edge_color=GREY, alpha=.55,
                           width=[7 * d["w"] / wmax for *_, d in Q.edges(data=True)])
    nx.draw_networkx_nodes(Q, pos, ax=ax, nodelist=big, node_color=BLUE,
                           node_size=[size[c] * .7 + 60 for c in big], edgecolors="white")
    for c in big:
        top = t[t["entrez_id"].isin(com.index[com == c])].nlargest(3, "degree")["symbol"]
        p = pos[c]
        ax.text(*(p * [1.45, 1.38]), f"{label(c)}\n{size[c]:,} proteins: {', '.join(top)}", fontsize=8,
                ha="center" if abs(p[0]) < .4 else ("left" if p[0] > 0 else "right"),
                va="center", wrap=False)
    ax.set(xlim=(-2.9, 2.9), ylim=(-1.6, 1.6))
    ax.axis("off")
    save(fig, "fig6_communities")
    names = ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "UQCR10", "UQCR11",
             "CYC1", "CYTB"]
    node = {C.nodes[v]["symbol"]: v for v in C}
    names = [s for s in names if s in node]
    p = pd.read_csv(RESULTS / "09_predictions.csv")
    p = p[(p["scope"] == "restricted") & (p["method"] == "adamic_adar") & (p["rank"] <= 500)
          & p["symbol_a"].isin(names) & p["symbol_b"].isin(names)]
    pos = nx.circular_layout(names)
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    known = [(u, v) for i, u in enumerate(names) for v in names[:i] if C.has_edge(node[u], node[v])]
    new = [(r.symbol_a, r.symbol_b) for r in p.itertuples() if r.biogrid_papers > 0]
    open_ = [(r.symbol_a, r.symbol_b) for r in p.itertuples() if r.biogrid_papers == 0]
    K = nx.complete_graph(names)
    for e, color, style, text in ((known, GREY, "-", "In our network"),
                                  (new, BLUE, "-", "Predicted, now in BioGRID"),
                                  (open_, ORANGE, "--", "Predicted, not in BioGRID")):
        nx.draw_networkx_edges(K, pos, edgelist=e, ax=ax, edge_color=color, width=2, style=style)
        ax.plot([], [], color=color, ls=style, lw=2, label=f"{text} ({len(e)})")
    nx.draw_networkx_nodes(K, pos, ax=ax, node_color="white", edgecolors="black", node_size=350)
    for s in names:
        ax.text(*(pos[s] * [1.36, 1.2]), s, ha="center", va="center", fontsize=9)
    ax.set(xlim=(-1.6, 1.6), ylim=(-1.35, 1.35))
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 0), fontsize=8)
    save(fig, "fig7_complex_iii")
    print("Complex III:", len(names), "proteins;", len(known), "known,", len(new),
          "predicted and confirmed,", len(open_), "predicted and open")
    auc = pd.read_csv(RESULTS / "09_auc.csv")
    prec = pd.read_csv(RESULTS / "09_precision.csv")
    nice = {"jaccard": "Jaccard", "adamic_adar": "Adamic-Adar", "l3": "L3 paths",
            "degree": "Degree only"}
    color = {"jaccard": ORANGE, "adamic_adar": BLUE, "l3": AQUA, "degree": GREY}
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6))
    for i, r in enumerate(auc.itertuples()):
        for shift, v, fill in ((-.2, r.auc_random, BLUE), (.2, r.auc_degree, ORANGE)):
            bar = a.bar(i + shift, v, width=.36, color=fill)
            a.bar_label(bar, fmt="%.2f", fontsize=8)
    a.axhline(.5, color="black", lw=1, ls="--")
    a.text(-.48, .51, "chance = 0.5", fontsize=8, ha="left", color="white")
    a.set(xticks=range(4), xticklabels=[nice[m] for m in auc["method"]], ylim=(.4, 1.05),
          ylabel="AUC", title="a  Recovering hidden interactions")
    for fill, text in ((BLUE, "against random pairs"), (ORANGE, "against pairs of similar degree")):
        a.plot([], [], "s", color=fill, label=text)
    a.legend(fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.1), ncol=2)
    a.grid(axis="x", visible=False)
    sub = prec[(prec["scope"] == "restricted") & (prec["target"] == "now")]
    for m in nice:
        z = sub[sub["method"] == m]
        b.semilogx(z["k"], 100 * z["precision"], "o-", lw=2, ms=5, color=color[m], label=nice[m])
    b.set(xlabel="Number of predictions taken (best first)", ylim=(0, 24),
          ylabel="Now reported in BioGRID (%)", title="b  Predictions confirmed later (no hubs)")
    b.legend(fontsize=8)
    fig.tight_layout()
    save(fig, "fig8_link_prediction")


def insights():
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


def figures_slides():
    BG = "#F7F8F5"
    plt.rcParams.update({"font.size": 18, "axes.titlesize": 20, "figure.facecolor": BG,
                         "axes.facecolor": BG, "savefig.facecolor": BG, "grid.color": "#e2e3de"})


    def save(fig, name):
        fig.savefig(FIGURES / "slides" / f"{name}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)


    r = json.loads((RESULTS / "04_global_properties.json").read_text())
    null = pd.read_csv(RESULTS / "04_random_networks.csv")
    G = load_human()
    C = largest_component(G)
    hub = pd.read_csv(RESULTS / "06_hubs.csv", dtype={"entrez_id": str})
    bot = pd.read_csv(RESULTS / "08_bottlenecks.csv", dtype={"entrez_id": str})
    deg = np.sort([d for _, d in G.degree()])
    k = np.unique(deg)
    fig, ax = plt.subplots(figsize=(8, 5.8))
    ax.loglog(k, 1 - np.searchsorted(deg, k) / len(deg), "o", ms=5, color=BLUE, label="Interactome")
    x = np.arange(1, 100)
    y = stats.poisson.sf(x - 1, deg.mean())
    ax.loglog(x[y > 2e-5], y[y > 2e-5], "--", lw=3, color=GREY, label="Random, same mean")
    ax.set(xlabel="Degree k", ylabel="Proteins with degree ≥ k", ylim=(3e-5, 1.6))
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, fontsize=16)
    save(fig, "degree")
    real = {"average_distance": r["average_distance"],
            "average_clustering": r["average_clustering"],
            "modularity": r["louvain"][0]["modularity"]}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    for ax, (key, v), title in zip(axes, real.items(),
                                   ("Average distance", "Clustering", "Modularity")):
        b = ax.bar([0, 1], [v, null[key].mean()], color=[BLUE, "#b9bab5"], width=.62)
        ax.bar_label(b, fmt="%.2f", fontsize=20)
        ax.set(title=title, xticks=[0, 1], xticklabels=["Interactome", "Random"], yticks=[])
        ax.spines["left"].set_visible(False)
        ax.margins(y=.18)
        ax.grid(False)
    fig.tight_layout()
    save(fig, "random")
    tenth = pd.qcut(hub["degree"].rank(method="first"), 10, labels=range(1, 11))
    f = 100 * hub.groupby(tenth, observed=True)["core_essential"].mean()
    fig, ax = plt.subplots(figsize=(8, 5.6))
    b = ax.bar(f.index.astype(int), f, color=BLUE, width=.75)
    ax.bar_label(b, [f"{v:.1f}%" if i in (0, 9) else "" for i, v in enumerate(f)], fontsize=18)
    ax.set(xlabel="Degree decile (10 = most partners)", ylabel="Core-essential genes (%)",
           xticks=range(1, 11))
    ax.margins(y=.1)
    ax.grid(axis="x", visible=False)
    save(fig, "essential")
    fig, ax = plt.subplots(figsize=(8, 5.6))
    x = bot[bot["betweenness"] > 0]
    ax.loglog(x["degree"], x["betweenness"], ".", ms=4, color="#c4c5c0")
    for s, dx, dy, ha in (("APP", 10, 8, "left"), ("NTRK1", 10, -16, "left"),
                          ("ELAVL1", -10, 8, "right"),
                          ("GRB2", -10, 6, "right")):
        z = bot[bot["symbol"] == s].iloc[0]
        ax.plot(z["degree"], z["betweenness"], "o", ms=10, color=BLUE)
        ax.annotate(s, (z["degree"], z["betweenness"]), xytext=(dx, dy),
                    textcoords="offset points", ha=ha)
    ax.set(xlabel="Degree", ylabel="Betweenness (estimated)", xlim=(.8, 12000), ylim=(1e-8, .6))
    save(fig, "betweenness")
    H = bot[bot["class"].isin(["hub-bottleneck", "hub, not bottleneck"])].copy()
    H["fifth"] = pd.qcut(H["degree"].rank(method="first"), 5, labels=False) + 1
    f = 100 * H.groupby(["fifth", "class"])["core_essential"].mean().unstack()
    fig, ax = plt.subplots(figsize=(8, 5.6))
    for shift, name, text, color in ((-.2, "hub, not bottleneck", "Hub, not bottleneck", ORANGE),
                                     (.2, "hub-bottleneck", "Hub and bottleneck", BLUE)):
        b = ax.bar(f.index + shift, f[name], width=.37, color=color, label=text)
        ax.bar_label(b, fmt="%.0f", fontsize=17)
    ax.set(xlabel="Hubs grouped by degree (5 = highest)", ylabel="Core-essential genes (%)",
           xticks=range(1, 6))
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper left")
    save(fig, "bridges")
    com = pd.read_csv(RESULTS / "07_communities.csv", dtype={"entrez_id": str}
                      ).set_index("entrez_id")["community_r1"]
    enriched = pd.read_csv(RESULTS / "07_enrichment.csv")
    short = {0: ("Cell signalling", "RAF/MAP"), 1: ("Respiration", "Respiratory"),
             2: ("Keratinization", "Keratinization"), 3: ("Chromatin", "HATs"),
             4: ("Protein degradation", "Ubiquitination"), 5: ("RNA and ribosome", "Splicing"),
             6: ("Centrosome", "basal body"), 7: ("Mitochondrial\nribosome", "Mitochondrial ribosome")}
    for c, (_, word) in short.items():
        e = enriched[(enriched["resolution"] == 1) & (enriched["community"] == c)
                     & (enriched["source"] == "Reactome")].iloc[0]["set_name"]
        assert word in e, (c, e)
    size = com.value_counts()
    Q = nx.Graph()
    for u, v in C.edges():
        i, j = com[u], com[v]
        if i != j and i in short and j in short:
            Q.add_edge(i, j, n=Q.get_edge_data(i, j, {"n": 0})["n"] + 1)
    w = {(i, j): d["n"] / np.sqrt(size[i] * size[j]) for i, j, d in Q.edges(data=True)}
    pos = nx.circular_layout(sorted(short))
    fig, ax = plt.subplots(figsize=(9.4, 6))
    nx.draw_networkx_edges(Q, pos, edgelist=list(w), ax=ax, edge_color=GREY, alpha=.5,
                           width=[9 * x / max(w.values()) for x in w.values()])
    nx.draw_networkx_nodes(Q, pos, nodelist=list(short), ax=ax, node_color=BLUE, edgecolors=BG,
                           node_size=[size[c] * .75 + 80 for c in short])
    for c, (name, _) in short.items():
        p = pos[c]
        ax.text(*(p * [1.36, 1.52]), f"{name}\n{size[c]:,}", ha="center" if abs(p[0]) < .4 else
                ("left" if p[0] > 0 else "right"), va="center", fontsize=18)
    ax.set(xlim=(-2.5, 2.5), ylim=(-1.8, 1.8))
    ax.axis("off")
    save(fig, "communities")
    auc = pd.read_csv(RESULTS / "09_auc.csv")
    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    for shift, col, text, color in ((-.2, "auc_random", "vs random pairs", BLUE),
                                    (.2, "auc_degree", "vs pairs of similar degree", ORANGE)):
        b = ax.bar(np.arange(4) + shift, auc[col], width=.37, color=color, label=text)
        ax.bar_label(b, fmt="%.2f", fontsize=17)
    ax.axhline(.5, color="black", lw=1.5, ls="--")
    ax.set(xticks=range(4), xticklabels=["Jaccard", "Adamic-\nAdar", "L3\npaths", "Degree\nonly"],
           ylim=(0, 1.25), ylabel="AUC (0.5 = chance)")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper center", ncol=2, fontsize=16)
    save(fig, "auc")
    names = ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "UQCR10", "UQCR11",
             "CYC1", "CYTB"]
    node = {C.nodes[v]["symbol"]: v for v in C}
    p = pd.read_csv(RESULTS / "09_predictions.csv")
    p = p[(p["scope"] == "restricted") & (p["method"] == "adamic_adar") & (p["rank"] <= 500)
          & p["symbol_a"].isin(names) & p["symbol_b"].isin(names)]
    known = [(u, v) for i, u in enumerate(names) for v in names[:i] if C.has_edge(node[u], node[v])]
    pairs = lambda q: list(zip(q["symbol_a"], q["symbol_b"]))
    pos = nx.circular_layout(names)
    K = nx.complete_graph(names)
    fig, ax = plt.subplots(figsize=(8.4, 6.4))
    for e, color, style, text in (
            (known, "#b0b1ac", "-", "In our network"),
            (pairs(p[p["biogrid_papers"] > 0]), BLUE, "-", "Predicted, now in BioGRID"),
            (pairs(p[p["biogrid_papers"] == 0]), ORANGE, "--", "Predicted, not in BioGRID")):
        nx.draw_networkx_edges(K, pos, edgelist=e, ax=ax, edge_color=color, width=3, style=style)
        ax.plot([], [], color=color, ls=style, lw=4, label=f"{text} ({len(e)})")
    nx.draw_networkx_nodes(K, pos, ax=ax, node_color="white", edgecolors="black", node_size=500)
    for s in names:
        ax.text(*(pos[s] * [1.42, 1.22]), s, ha="center", va="center", fontsize=18)
    ax.set(xlim=(-1.8, 1.8), ylim=(-1.35, 1.35))
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, .02), fontsize=17)
    save(fig, "complex3")


if __name__ == "__main__":
    load_validate()
    map_ids()
    clean()
    global_properties()
    download_reference()
    hubs()
    communities()
    bottlenecks()
    link_prediction()
    figures_global()
    figures_analyses()
    insights()
    figures_slides()
