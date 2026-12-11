# Analysis of the human protein-protein interaction network

Group project for Algorithms and Data Structures. We study the SNAP human
interactome (PP-Pathways, Agrawal, Zitnik and Leskovec, 2018) with NetworkX.
The report is `report/report.pdf`.

## Installation

Tested with Python 3.14. From this folder:

    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt

## Running the analysis

There are two equivalent versions of the code. Both give the same results.

**One file**, in the style of the course example:

    .venv/bin/python ppi_analysis.py

**One script per step**, in `src/`. Run them in this order:

| Script | What it does |
|---|---|
| `01_load_validate.py` | Checks the raw file against the figures published by SNAP |
| `02_map_ids.py` | Entrez IDs to gene symbols, species and gene types (NCBI) |
| `03_clean.py` | Builds the human protein network |
| `04_global_properties.py` | Task 2: global properties |
| `05_download_reference.py` | Downloads Reactome, Complex Portal, essential genes and BioGRID |
| `06_hubs.py` | Analysis A: degree and eigenvector centrality (Òscar Miguel) |
| `07_communities.py` | Analysis C: Louvain communities (Yeray de Manuel Álvarez) |
| `08_bottlenecks.py` | Analysis B: betweenness centrality (Ivan Rodriguez Moliner) |
| `09_link_prediction.py` | Analysis D: link prediction (Pepe Merino) |
| `10_figures_global.py` | Figures 1 to 4 of the report |
| `11_figures_analyses.py` | Figures 5 to 8 of the report |
| `12_insights.py` | Task 4: combines the four analyses; Figure 9 |
| `13_figures_slides.py` | Figures with large text for the presentation |

Shared code: `config.py` (paths, seed and constants), `network_io.py` (loading
the networks), `stats_tools.py` (statistics) and `plot_style.py` (figure style).

The whole analysis takes about 30 minutes. Betweenness (`08`) is the slowest
step, at about 9 minutes. Results go to `results/` and figures to `figures/`.

## Data

The input network is not included with the code. Download
`PP-Pathways_ppi.csv.gz` from
https://snap.stanford.edu/biodata/datasets/10000/10000-PP-Pathways.html,
decompress it and place `PP-Pathways_ppi.csv` in this folder. The scripts
download everything else from NCBI, Reactome, EBI Complex Portal, UniProt and
BioGRID, and create `data/`, `results/` and `figures/`.

The online databases change over time, so a new download can give slightly
different numbers from the report. Our results used the versions of
8 December 2026, including BioGRID 5.0.264.

| File | Content |
|---|---|
| `PP-Pathways_ppi.csv` | Original SNAP network, never modified |
| `data/gene_mapping.csv` | NCBI record of each node: symbol, species, status, date consulted |
| `data/gene_types.csv` | NCBI gene type: protein-coding, pseudogene, RNA... |
| `data/human_ppi_clean.tsv` | The network used in every analysis |
| `data/reference/pathways.csv` | Reactome pathways |
| `data/reference/complexes.csv` | EBI Complex Portal complexes, mapped to genes with UniProt |
| `data/reference/essential.csv` | Core-essential genes CEG2 (Hart et al. 2017) |
| `data/reference/biogrid.csv` | Physical human interactions in BioGRID 5.0.264: number of papers and year of the first one |

The scripts only download what is missing from `data/`, so once it is filled
the results do not change. To query the databases again, delete the files.
`data/reference/download_dates.txt` and `biogrid_release.txt` record when and
from where each one was taken.

## Implementation notes

**Reading the raw file.** It has no header, and its lines end with a bare
carriage return (old Mac format). `nx.read_edgelist` opens files in binary
mode and would read a single line, so we open the file in text mode, which
converts the line endings, and pass it to `nx.parse_edgelist`. The script
checks that every line holds two integers and that the counts match SNAP.

**Cleaning** (`03_clean.py`), in this order:

1. Remove non-human nodes. No edge joins two of them, so their neighbourhoods are incomplete.
2. Merge IDs that NCBI has replaced, following the chain of replacements, so each gene is one vertex.
3. Keep protein-coding genes and those NCBI classifies as "other", which are immunoglobulin and T-cell receptor genes and produce proteins. This removes RNA genes, pseudogenes and withdrawn IDs.
4. Remove self-loops: the course defines edges between different vertices.
5. Remove vertices left without edges.

**Reproducibility.** Every random step uses `SEED = 42` from `config.py`, or
consecutive seeds starting there. `ordered_subgraph` builds subgraphs that keep
the vertex order of the original graph, because `G.subgraph(set)` can list
vertices in a different order in each run and change seeded results. The
cleaned edge list is saved sorted. Gene tables are read with
`keep_default_na=False`, so pandas does not read a gene called "NA" as a
missing value.

**Downloads.** NCBI allows at most three requests per second, so the script
pauses between batches of 300 IDs. Some servers reject Python's default client
name, so the scripts send a generic one, and they retry when a server fails.

**Global properties** (`04`). Distances are estimated by BFS from 1,000 random
vertices: each BFS gives exact distances from its source, so their mean
estimates the average distance. The diameter is bounded: the longest distance
found by double-sweep BFS is a lower bound, and twice the smallest eccentricity
found is an upper bound. Each measure is compared with five random networks
that keep every vertex's degree (`double_edge_swap`, 5m swaps).

**Analysis A** (`06`). Hubs are the top 1% by degree. To check study bias,
each interaction is looked up in BioGRID and counted as well supported when it
appears in two or more papers.

**Analysis B** (`08`). Exact betweenness needs one BFS per vertex, so it is
estimated from sampled sources: four independent batches of 2,000. Comparing
the batches shows whether the sample is large enough. An estimate is called
reliable when it is more than three standard errors above zero. Hubs and
bottlenecks are the top 20% by degree and by betweenness (Yu et al. 2007). The
participation coefficient is 1 − Σ(share of neighbours in each community)²: 0
means all neighbours are in one community. It uses the communities of `07`,
so `07` runs first.

**Analysis C** (`07`). Louvain is run with ten seeds at resolution 1 (standard
modularity) and 5 (smaller groups); the best partition is kept. Agreement
between seeds is measured with normalized mutual information. Enrichment uses
a hypergeometric test against all annotated proteins, sets of 5 to 500
proteins, and Benjamini-Hochberg correction (FDR < 0.05). To test whether
complexes stay together, community labels are shuffled 1,000 times.

**Analysis D** (`09`). Scores for a pair u, v (N = neighbours, k = degree):

| Method | Score |
|---|---|
| Jaccard | \|N(u) ∩ N(v)\| / \|N(u) ∪ N(v)\| |
| Adamic-Adar | Σ 1 / log k(w) over shared neighbours w |
| L3 | paths u–a–b–v of length 3, each weighted 1 / √(k(a) k(b)) (Kovács et al. 2019) |
| Degree | k(u) · k(v), a baseline that ignores who the neighbours are |

Scores are computed with sparse matrices; the script checks that they match
`nx.jaccard_coefficient` and `nx.adamic_adar_index`. Test 1 hides 10% of the
edges and compares them with random non-edges, and with non-edges whose ends
are drawn in proportion to degree, as the ends of real edges are. Test 2 checks
the best predictions of the full network against the current BioGRID. Both
tests are repeated without hubs (above the 95th percentile of degree) and
without proteins of degree below 10: two proteins used as baits in large
screens share many partners, so they score high even if they never meet.

**Task 4** (`12`). Combines the rankings of the three centralities and tests
the explanation given in analysis B: that essential hubs which are not
bottlenecks sit inside large complexes (ten or more proteins).
