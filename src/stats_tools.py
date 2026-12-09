"""Small statistical functions shared by the analyses."""
import numpy as np
from scipy import stats


def auc(positive, negative):
    """Probability that a random positive scores above a random negative
    (ties count one half). 0.5 is chance, 1 is perfect."""
    p, n = len(positive), len(negative)
    ranks = stats.rankdata(np.concatenate([positive, negative]))
    return (ranks[:p].sum() - p * (p + 1) / 2) / (p * n)


def fdr(p):
    """Benjamini-Hochberg adjusted p-values."""
    return stats.false_discovery_control(np.asarray(p), method="bh")


def nmi(a, b):
    """Normalized mutual information of two partitions (1 = identical)."""
    t = np.zeros((a.max() + 1, b.max() + 1))
    np.add.at(t, (a, b), 1)
    t /= t.sum()
    pa, pb = t.sum(1), t.sum(0)
    nz = t > 0
    mi = (t[nz] * np.log(t[nz] / np.outer(pa, pb)[nz])).sum()
    h = -sum((x[x > 0] * np.log(x[x > 0])).sum() for x in (pa, pb))
    return 2 * mi / h
