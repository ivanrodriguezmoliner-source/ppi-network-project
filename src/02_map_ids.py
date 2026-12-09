"""Phase 2, step 2: look up every node ID in NCBI Gene.

Writes data/gene_mapping.csv and data/gene_types.csv. Files that already exist
are not downloaded again, so results do not change when NCBI updates its
records. Delete them to query NCBI again.
"""
import datetime
import gzip
import io
import json
import time
import urllib.parse
import urllib.request

import pandas as pd

from config import GENE_MAP, GENE_TYPES
from network_io import load_raw

TYPES_URL = ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
             "Homo_sapiens.gene_info.gz")
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
BATCH = 300
PAUSE = 0.5       # seconds; NCBI allows at most 3 requests per second


def fetch(ids):
    """Return the NCBI Gene summaries of a list of IDs, with retries."""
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
    """Query NCBI for the IDs and return one table row per ID."""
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
                         "ncbi_status": g["status"],     # empty = current record
                         "current_id": str(g["currentid"]), # set if replaced
                         "in_raw_network": in_raw, "retrieved": today})
        print(f"{len(rows)}/{len(ids)}", flush=True)
        time.sleep(PAUSE)
    return rows


if GENE_MAP.exists():
    print(f"{GENE_MAP.name} already exists: nothing to download.")
else:
    ids = sorted(load_raw(), key=int)
    rows = describe(ids, True)
    # Some IDs were replaced by one that is not in the network: look it up too.
    new = {r["current_id"] for r in rows} - set(ids) - {"", "0"}
    rows += describe(sorted(new, key=int), False)
    pd.DataFrame(rows).to_csv(GENE_MAP, index=False)

if GENE_TYPES.exists():
    print(f"{GENE_TYPES.name} already exists: nothing to download.")
else:
    # Protein-coding, pseudogene, RNA... Withdrawn IDs are not in this file.
    with urllib.request.urlopen(TYPES_URL, timeout=180) as r:
        text = gzip.decompress(r.read()).decode()
    t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str, keep_default_na=False)
    t = t[t["GeneID"].isin(pd.read_csv(GENE_MAP, dtype=str)["entrez_id"])]
    t[["GeneID", "type_of_gene"]].to_csv(GENE_TYPES, index=False)
