"""Shared paths and constants. Every script imports from here."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_PPI = ROOT / "PP-Pathways_ppi.csv"          # original file, never modified
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

GENE_MAP = DATA / "gene_mapping.csv"            # Entrez ID -> symbol, species
GENE_TYPES = DATA / "gene_types.csv"             # protein-coding, pseudogene...
HUMAN_PPI = DATA / "human_ppi_clean.tsv"        # network used in the analyses

SEED = 42                                       # used by every random step
HUMAN_TAXID = 9606

# Values published at snap.stanford.edu/biodata/datasets/10000/10000-PP-Pathways.html
SNAP_NODES = 21557
SNAP_EDGES = 342353
SNAP_LARGEST_COMPONENT = 21521
