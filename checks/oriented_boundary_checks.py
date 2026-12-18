"""Direct tests of the local orientation rule. No pruning in the permutation tests."""
from itertools import product
from collections import Counter
from pathlib import Path
import json, sys
from arrows import path, mu, apply
from independent_bfs import Quiver


def short_permutations(Q, B, letters):
    # Visit every candidate word, including non-mixed and non-normal words.
    if not letters:
        assert not Q.hamiltonian(B)
        return 1
    return sum(
        short_permutations(Q, Q.mutate(B, k), letters[:i] + letters[i + 1 :])
        for i, k in enumerate(letters)
    )


def upper(w, e, c):
    n = len(w) + 1
    if w[0] * w[1] > 0:
        word = ([1, 0] if e == 0 else [1]) + list(range(2, n))
        c["aligned_at_left"] += 1
    elif e == 1 and w[1] * w[2] > 0:
        word = [2, 1] + list(range(3, n))
        c["aligned_at_right"] += 1
    else:
        word = ([0, 1, 0] if e == 0 else [0, 1]) + list(range(2, n))
        c["initial_leaf"] += 1
    assert len(word) == n - e + int(w[0] * w[1] < 0 and (e == 0 or w[1] * w[2] < 0))
    right_seed = word[0] == 2
    m = 3 if right_seed else 2
    cycle = [1, 0, 2, 3] if right_seed else ([0, 1, 2] if e == 0 else [1, 0, 2])
    if w[1] > 0:
        cycle.reverse()
    edges = set(zip(cycle, cycle[1:] + cycle[:1]))
    B = path(w)
    for k in word:
        if k >= m:
            pre = B[k][:k]
            (i,) = [i for i, z in enumerate(pre) if z < 0]
            (j,) = [j for j, z in enumerate(pre) if z > 0]
            if k > m:
                assert (j, i) in edges and B[j][i] == -pre[i] * pre[j]
                edges.remove((j, i))
                edges.update([(j, k), (k, i)])
        B = mu(B, k)
        if k >= m:
            assert len(edges) == k + 1 and all(B[i][j] > 0 for i, j in edges)
    assert len(edges) == n
    c["upper_words"] += 1


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions")
    c = Counter()
    for n in range(4, 12):
        Q = Quiver(n)
        for e in [0, 1]:
            for rest in product([-1, 1], repeat=n - 2):
                for a in (2, 3, 10**12 + 39):
                    w = [-1, *rest]
                    w[e] *= a
                    upper(w, e, c)
                    if n <= 8 and a == 2:
                        c["permutation_inputs"] += 1
                        c["short_permutations"] += short_permutations(
                            Q, Q.path(w), tuple(range(e, n - 1))
                        )
        print(n, c, flush=True)

    def serial(B):
        return [[str(x) for x in row] for row in B]

    out = {
        "status": "PASSED",
        "scope": "e=0,1 at the left. First edge negative, remaining signs free. Upper words n=4..11 at a=2,3,10^12+39. Short permutations n=4..8 at a=2.",
        "counts": dict(c),
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
