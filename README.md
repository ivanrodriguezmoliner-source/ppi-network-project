# Analysis of the human protein-protein interaction network

Tested with Python 3.14. From this folder:

    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt

Then run the scripts in this order (about 30 minutes in total):

| Script | What it does |
|---|---|
| `src/01_load_validate.py` | Checks the raw file against SNAP |
| `src/02_map_ids.py` | Entrez IDs to gene symbols, species and gene types (NCBI) |
| `src/03_clean.py` | Builds the human protein network |
| `src/04_global_properties.py` | Task 2 |
| `src/05_download_reference.py` | Reactome, Complex Portal, essential genes, BioGRID |
| `src/06_hubs.py` | Analysis A: degree and eigenvector centrality |
| `src/07_communities.py` | Analysis C: Louvain |
| `src/08_bottlenecks.py` | Analysis B: betweenness (uses the communities of 07) |
| `src/09_link_prediction.py` | Analysis D: link prediction |
| `src/10_figures_global.py`, `src/11_figures_analyses.py` | Figures |
| `src/12_insights.py` | Task 4: combines the four analyses |

Results go to `results/` and `figures/`. To rebuild the report: `cd report && pandoc report.md -o report.pdf`.

Keep the `data/` folder to reproduce our results. The scripts only download
what is missing, and the online databases change with time.
