"""Free leaf weights, alternating orientations and mixed visits (Sections 2 and 4)."""
from collections import Counter
from itertools import product, permutations
from pathlib import Path
from fractions import Fraction
import json, sys
from independent_bfs import Quiver
from arrows import path, mu


def upper(w):
    n = len(w) + 1
    inside = [e for e in range(1, n - 2) if w[e] >= 2]
    assert len(inside) <= 1
    e = inside[0] if inside else (0 if w[0] > 1 else n - 2)
    j = min(e, n - 2 - e)
    if j == 0:
        seq = [1, 0] + list(range(2, n))
        cycle = [0, 1] + list(range(n - 1, 1, -1)) + [0]
    elif j == 1:
        seq = list(range(1, n))
        cycle = [0] + list(range(n - 1, 0, -1)) + [0]
    else:
        seq = (
            [k for t in range(j - 1) for k in (j - t, j + 1 + t)]
            + list(range(2 * j, n - 1))
            + [1]
        )
        cycle = (
            [0, 1, n - 1]
            + list(range(j + 1, 2 * j - 1))
            + list(range(n - 2, 2 * j - 2, -1))
            + list(range(2, j + 1))
            + [0]
        )
    if e != j:
        seq = [n - 1 - v for v in seq]
        cycle = [n - 1 - v for v in reversed(cycle)]
    M = path([-a for a in w])
    for k in seq:
        M = mu(M, k)
    assert sorted(cycle[:-1]) == list(range(n)) and cycle[-1] == cycle[0]
    assert all(M[x][y] > 0 for x, y in zip(cycle, cycle[1:]))
    assert len(seq) == n - 2 + max(0, 2 - j)
    return j


def leaf_weights():
    counts = Counter()
    for n in range(4, 31):
        for e in [None] + list(range(1, n - 2)):
            for x, z in [(1, 5), (7, 1), (2, 3), (10**15 + 37, 10**16 + 61)]:
                w = [x] + [1] * (n - 3) + [z]
                if e is not None:
                    w[e] = 10**12 + 39 if x > 100 else 2
                j = upper(w)
                counts["deep" if j >= 2 else "near" if j == 1 else "end"] += 1
    return counts


def mixed_levels(w, word):
    M = path(w)
    levels = [Fraction(1)]
    mixed = set()
    for i, v in enumerate(w):
        levels.append(levels[-1] * Fraction(abs(v)) ** ((-1) ** i))
    for k in word:
        if min(M[k]) < 0 < max(M[k]):
            mixed.add(levels[k])
        M = mu(M, k)
    assert len(mixed) >= 2


def signs():
    c = Counter()
    for n in range(4, 8):
        Q = Quiver(n)
        d = (5,) + (1,) * (n - 2) + (11,)
        for sig in product((1, -1), repeat=n - 1):
            weights = [sig[i] * (3 if i == (n - 2) // 2 else 1) for i in range(n - 1)]
            base = Q.path(weights)
            scaled = Q.path([v * d[i] * d[i + 1] for i, v in enumerate(weights)])
            for word in permutations(range(1, n - 1)):
                M, N = base, scaled
                for k in word:
                    M = Q.mutate(M, k)
                    N = Q.mutate(N, k)
                assert all(
                    N[t] == M[t] * d[i] * d[j] for t, (i, j) in enumerate(Q.pairs)
                )
                if Q.hamiltonian(M):
                    mixed_levels(weights, word)
                    c["successful"] += 1
                c["permutations"] += 1
    return c


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run without -O")
    report = {
        "status": "PASSED",
        "word_tests": leaf_weights(),
        "all_orientations": signs(),
        "scope": "Word replays n=4..30. Internal permutations for all signs, one central heavy edge, n=4..7.",
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)
