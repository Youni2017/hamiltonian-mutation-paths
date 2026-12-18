"""Exercise the four transitions in the marked fan lemma with both exact kernels."""
from collections import Counter
from itertools import product, permutations
from pathlib import Path
import json
import sys
from arrows import mu
from independent_bfs import Quiver


def outgoing(B, x):
    return {j: z for j, z in enumerate(B[x]) if z > 0}


def check_boundary(B, p, v, c, data, signs):
    # data[h] gives (U_h, P_h). Check complete cross-block and all tail entries.
    assert v < p and v not in data and data
    assert len(B) == p + 1 + len(signs)
    for h, (U, P) in data.items():
        assert h < p and outgoing(B, h) == {v: U} and c * P >= U > 0
    expected = {v: -c, **{h: P for h, (U, P) in data.items()}}
    for i in range(p, len(B)):
        row = expected.copy() if i == p else {i - 1: -signs[i - p - 1]}
        if i + 1 < len(B):
            row[i + 1] = signs[i - p]
        assert {j: z for j, z in enumerate(B[i]) if z} == row


def trial(hubs, c, strict, signs, size, counts):
    p = hubs + 2
    n = p + 1 + len(signs)
    data = {h: (c * (h + 1) - int(strict), h + 1) for h in range(1, hubs + 1)}
    B = [[0] * n for _ in range(n)]

    def edge(i, j, w):
        assert not B[i][j] and w
        B[i][j], B[j][i] = w, -w

    edge(0, p, c)
    edge(0, p - 1, 2)
    for h, (U, P) in data.items():
        edge(h, 0, U)
        edge(p, h, P)
        edge(p - 1, h, h + 2)
    for i, sign in enumerate(signs):
        edge(p + i, p + i + 1, sign)
    B = tuple(map(tuple, B))
    check_boundary(B, p, 0, c, data, signs)
    Q = Quiver(n)

    def both(M, k):
        pack = lambda X: tuple(X[i][j] for i, j in Q.pairs)
        N = mu(M, k)
        assert pack(N) == Q.mutate(pack(M), k)
        return N

    if size == 2:
        B = both(B, p + 1)
    B = both(B, p)
    if signs[0] < 0:
        check_boundary(
            B, p + size, p, 1, {h: (P, P) for h, (U, P) in data.items()}, signs[size:]
        )
        counts["decreasing_" + str(size)] += 1
    elif size == 1:
        check_boundary(B, p + 1, 0, c, {p: (c, 1)}, signs[1:])
        counts["increasing_1"] += 1
    else:
        assert {j: z for j, z in enumerate(B[p + 1]) if z} == {
            p: -1,
            **{h: P for h, (U, P) in data.items()},
        }
        fixed = (*data, p + 1)
        for h, (U, P) in data.items():
            assert outgoing(B, h) == {p: P}
            assert not any(B[h][p + 2 :])
        for tail in permutations(range(p + 2, n - 1)):
            M = B
            for k in tail:
                M = both(M, k)
                assert all(M[i] == B[i] for i in fixed)
            counts["frozen_suffixes"] += 1
        counts["increasing_2"] += 1


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without -O")
    counts = Counter()
    for hubs, c, strict, m in product((1, 2, 3), (1, 3), (False, True), range(1, 6)):
        for signs in product((-1, 1), repeat=m):
            trial(hubs, c, strict, signs, 1, counts)
            if m >= 2 and signs[0] == signs[1]:
                trial(hubs, c, strict, signs, 2, counts)
    result = {
        "scope": "the marked fan lemma, 1..3 hubs, one extra core vertex, 1..5 unit edges, all signs, zero and positive residuals",
        "counts": counts,
        "status": "PASSED",
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
