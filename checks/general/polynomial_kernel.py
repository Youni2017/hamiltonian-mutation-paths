"""Exact coefficient tuples in t=a-2 and full-matrix mutation.

Extracted without changing the arithmetic from the earlier canonical-state
verifier. No symbolic library, endpoint search or stored verdict is imported.
"""
ZERO, ONE, A = (), (1,), (2, 1)


def neg(p):
    return tuple(-v for v in p)


def add(p, q):
    c = [0] * max(len(p), len(q))
    for i, v in enumerate(p):
        c[i] += v
    for i, v in enumerate(q):
        c[i] += v
    while c and not c[-1]:
        c.pop()
    return tuple(c)


def mul(p, q):
    if not p or not q:
        return ZERO
    c = [0] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            c[i + j] += v * w
    return tuple(c)


def absolute(p):
    if not p:
        return p
    assert all(v >= 0 for v in p) or all(v <= 0 for v in p)
    return p if p[-1] > 0 else neg(p)


def mu(b, k):
    n = len(b)
    c = [list(row) for row in b]
    for i in range(n):
        for j in range(n):
            if k in (i, j):
                c[i][j] = neg(b[i][j])
            elif b[i][k] and b[k][j]:
                numerator = add(
                    mul(absolute(b[i][k]), b[k][j]), mul(b[i][k], absolute(b[k][j]))
                )
                assert all(v % 2 == 0 for v in numerator)
                c[i][j] = add(b[i][j], tuple(v // 2 for v in numerator))
    return tuple(map(tuple, c))


def initial(n, e):
    b = [[ZERO for _ in range(n)] for _ in range(n)]
    for i in range(n - 1):
        value = A if i == e else ONE
        b[i][i + 1], b[i + 1][i] = neg(value), value
    return tuple(map(tuple, b))
