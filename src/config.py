"""Paths, seed and constants."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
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
