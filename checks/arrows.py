"""Full-matrix arrow-composition kernel used for independent replays."""
import sympy as sp


def positive(x):
    if isinstance(x, int):
        return x > 0
    if x == 0:
        return False
    if x.is_positive is True:
        return True
    if x.is_negative is True:
        return False
    raise ValueError(f"Unresolved incident sign: {x}")


def mu(B, k):
    """Add arrows on all incoming/outgoing pairs, then reverse incident arrows."""
    n = len(B)
    C = [list(row) for row in B]
    incoming = [i for i in range(n) if positive(B[i][k])]
    outgoing = [j for j in range(n) if positive(B[k][j])]
    for i in incoming:
        for j in outgoing:
            value = C[i][j] + B[i][k] * B[k][j]
            if not isinstance(value, int):
                value = sp.expand(value)
            C[i][j], C[j][i] = value, -value
    for i in range(n):
        C[i][k], C[k][i] = -B[i][k], -B[k][i]
    return tuple(map(tuple, C))


def apply(B, word):
    for k in word:
        B = mu(B, k)
    return B


def path(weights):
    n = len(weights) + 1
    B = [[0] * n for _ in range(n)]
    for i, w in enumerate(weights):
        B[i][i + 1], B[i + 1][i] = w, -w
    return tuple(map(tuple, B))


def component(B, removed, start):
    seen = {start}
    stack = [start]
    while stack:
        i = stack.pop()
        for j in range(len(B)):
            if j != removed and j not in seen and B[i][j] != 0:
                seen.add(j)
                stack.append(j)
    return seen


def row(B, i):
    return {j: x for j, x in enumerate(B[i]) if x != 0}


def zero_cross(B, K, cut):
    return all(
        B[i][j] == 0 for i in K for j in range(len(B)) if j not in K and j != cut
    )
