"""Finite tests for the two-terminal path obstruction and deep alternating paths."""
from itertools import product
from collections import Counter
from pathlib import Path
import json
import sys

from arrows import path, mu, apply
from independent_bfs import Quiver


def spans(B, start, end, available):
    if not available:
        return B[start][end] > 0
    return any(B[start][v] > 0 and spans(B, v, end, available - {v}) for v in available)


def terminals(count):
    # u=0, v=1, p=2. No artificial closing vertex is used in this test.
    for m in range(1, 8):
        q = m + 1
        for signs in product((-1, 1), repeat=m - 1):
            for a, b, c in [(1, 1, 0), (3, 8, -3), (2, 1, 9)]:
                B = [[0] * (m + 2) for _ in range(m + 2)]

                def edge(i, j, w):
                    B[i][j], B[j][i] = w, -w

                edge(0, 1, c)
                edge(0, 2, a)
                edge(2, 1, b)
                for k, w in enumerate(signs, 2):
                    edge(k, k + 1, w)

                def extend(M, left):
                    if not left:
                        assert not spans(M, 1, 0, set(range(2, q + 1)))
                        count["two_terminal_permutations"] += 1
                        return
                    for k in left:
                        extend(mu(M, k), left - {k})

                extend(tuple(map(tuple, B)), set(range(2, q)))


def unpruned(count):
    # All first labels, then every internal permutation, without using the proof.
    for n in range(6, 9):
        Q = Quiver(n)
        for e in range(2, n - 3):
            for a in (2, 3):
                B = Q.path([(-1) ** i * (a if i == e else 1) for i in range(n - 1)])

                def extend(M, left):
                    if not left:
                        assert not Q.hamiltonian(M)
                        count["alternating_candidates"] += 1
                        return
                    for k in left:
                        extend(Q.mutate(M, k), left - {k})

                for s in range(n):
                    extend(Q.mutate(B, s), set(range(1, n - 1)))


def local_states(count):
    # Check the two displays in the proof with the heavier arrow j -> k.
    for n in range(6, 16):
        for j in range(2, n - 3):
            t, x, k, y, z = j - 2, j - 1, j + 1, j + 2, j + 3
            for a in (2, 3, 17):
                for s in (x, k):
                    arrows = [(-1) ** (i - j + 2 * n) for i in range(n - 1)]
                    arrows[j] = a
                    if s == k:
                        arrows = [-w for w in arrows]
                    B = mu(path(arrows), s)
                    assert B[x][j] == 1 and B[j][k] == a and B[y][k] == 1
                    C = apply(B, [j, k])
                    assert C[k][x] == a and C[x][j] == a * a - 1
                    assert C[k][y] == 1 and C[y][j] == a and C[j][k] == a
                    assert all(C[l][r] == 0 for l in range(j) for r in range(y, n))
                    count["single_neighbour_states"] += 1
                    if s != k:
                        continue
                    assert B[x][t] == 1 and B[z][y] == 1
                    C = apply(B, [j, y, k])
                    assert C[x][y] == a and C[y][k] == 1 and C[k][x] == a
                    assert C[k][z] == 1 and C[z][j] == a and C[x][j] == a * a - 1
                    assert all(
                        C[l][r] == 0 for l in [*range(j), y] for r in range(z, n)
                    )
                    D = mu(C, x)
                    assert {r: w for r, w in enumerate(D[y]) if w} == {
                        k: 1 - a * a,
                        x: a,
                    }
                    count["two_neighbour_states"] += 1


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    count = Counter()
    local_states(count)
    terminals(count)
    unpruned(count)
    report = {
        "status": "PASSED",
        "counts": count,
        "scope": "Direction through a unit tail and alternating lower bound. Tails of 1..7 labels, three choices of terminal weights. All initial visits followed by all internal permutations at each deep position for n=6..8, a=2,3, up to global reversal. Local states at n=6..15.",
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)
