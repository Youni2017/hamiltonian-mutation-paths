"""Triangulations with a retained side. Helpers for the marked fan test."""
from functools import lru_cache


@lru_cache(None)
def triangulations(lo, hi):
    if hi - lo == 1:
        return ((),)
    return tuple(
        ((lo, mid, hi),) + left + right
        for mid in range(lo + 1, hi)
        for left in triangulations(lo, mid)
        for right in triangulations(mid, hi)
    )


def edges(t):
    i, j, k = t
    return ((i, j), (i, k), (j, k))


def matrix(tris, labels):
    idx = {e: i for i, e in enumerate(labels)}
    B = [[0] * len(labels) for _ in labels]
    for t in tris:
        a = edges(t)
        for u, v in zip(a, a[1:] + a[:1]):
            if u in idx and v in idx:
                i, j = idx[u], idx[v]
                B[i][j] += 1
                B[j][i] -= 1
    return tuple(map(tuple, B))
