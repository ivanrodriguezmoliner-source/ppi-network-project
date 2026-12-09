"""Download the external databases used to interpret the results.

Each source is reduced to a small table in data/reference/ that uses the same
Entrez IDs as the network. Existing tables are not downloaded again.

  pathways.csv    Reactome pathways
  complexes.csv   protein complexes from the EBI Complex Portal
  essential.csv   core-essential genes CEGv2 (Hart et al. 2017, G3)
  biogrid.csv     current physical human interactions from BioGRID
"""
import csv
import datetime
import io
import re
import shutil
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

from config import DATA, HUMAN_TAXID
from network_io import load_genes, load_human

REF = DATA / "reference"
URLS = {
    "pathways": "https://reactome.org/download/current/NCBI2Reactome.txt",
    "complexes": "https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv",
    "uniprot": "https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&format=tsv&fields=accession,xref_geneid",
    "essential": "https://raw.githubusercontent.com/hart-lab/bagel/master/CEGv2.txt",
    "biogrid": "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ORGANISM-LATEST.tab3.zip",
}


def request(name):
    """Some servers reject Python's default client name, so give one."""
    return urllib.request.Request(
        URLS[name], headers={"User-Agent": "ppi-course-project/1.0"})


def connect(name):
    """Open the URL, retrying because public servers fail now and then."""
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
    """Current Entrez IDs that are present in our network."""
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
    """One row per pair: number of papers and year of the first one."""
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
