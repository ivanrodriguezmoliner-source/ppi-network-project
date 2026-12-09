"""Statistical functions."""
import numpy as np
from scipy import stats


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
