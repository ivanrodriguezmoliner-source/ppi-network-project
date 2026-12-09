"""Task 3, analysis D: link prediction.

Question: which interactions might be missing from the dataset?
Scores (N = neighbours, k = degree):
  jaccard      |N(u) & N(v)| / |N(u) | N(v)|
  adamic_adar  sum over shared neighbours w of 1 / log k(w)
  l3           paths of length 3, u-a-b-v, each weighted 1 / sqrt(k(a) k(b))
               (Kovacs et al. 2019)
  degree       k(u) * k(v), a baseline that ignores who the neighbours are
Test 1: hide 10% of the edges and try to recover them.
Test 2: check the predictions against the current BioGRID release.
Both tests are repeated without hubs and without proteins of very low degree.
Two proteins used as baits in large screens share many partners, so they get
a high score even if they never meet.
"""
import networkx as nx
import numpy as np
import pandas as pd
from scipy import sparse

from config import DATA, RESULTS, SEED
from network_io import largest_component, load_human
from stats_tools import auc

METHODS = ["jaccard", "adamic_adar", "l3", "degree"]
TOP = 10000
KS = [100, 500, 1000, 5000, 10000]
MIN_DEGREE = 10            # limits of the restricted test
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
    """Scores of some vertices against all the others (dense arrays)."""
    k, _, Aaa, M = w
    X = A[rows]
    common = (X @ A).toarray()
    return {"jaccard": common / np.maximum(k[rows][:, None] + k[None] - common, 1),
            "adamic_adar": (Aaa[rows] @ A).toarray(),
            "l3": (X @ M) .toarray() @ A,
            "degree": k[rows][:, None] * k[None]}


def score_pairs(A, w, pairs):
    """Scores of a list of pairs, grouped by their first vertex."""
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
    """Vertices that are neither hubs nor almost unconnected."""
    k = np.asarray(A.sum(1)).ravel()
    return (k >= MIN_DEGREE) & (k <= np.percentile(k, MAX_PERCENTILE))


def top_candidates(A, w, allowed=None):
    """The TOP best-scored pairs u < v that are not edges, for each method."""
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
    """Pairs without an edge. If degree_weighted, vertices are drawn in
    proportion to their degree, as the ends of real edges are."""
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
# Test 1 ---------------------------------------------------------------
mask = np.zeros(len(edges), bool)
mask[rng.choice(len(edges), len(edges) // 10, replace=False)] = True
hidden, train = edges[mask], edges[~mask]
A = matrix(train)
w = weights(A)

# Our formulas must agree with NetworkX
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

# Test 2 ---------------------------------------------------------------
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

# Do the two proteins share a known complex or pathway?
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
