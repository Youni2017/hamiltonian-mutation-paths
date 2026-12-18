"""Compare mutation kernels, and cycle detection against permutations."""
from collections import Counter
from itertools import permutations
from pathlib import Path
from independent_bfs import Quiver
from arrows import mu
import sys, random, json


def separate_kernel_crosscheck():
    rng = random.Random(121105)
    counts = Counter()
    for n in range(3, 9):
        Q = Quiver(n)
        for sample in range(30):
            packed = tuple(rng.randrange(-3, 4) for _ in Q.pairs)
            B = [[0] * n for _ in range(n)]
            for (i, j), v in zip(Q.pairs, packed):
                B[i][j] = v
                B[j][i] = -v
            for k in range(n):
                C = mu(B, k)
                assert Q.mutate(packed, k) == tuple(C[i][j] for i, j in Q.pairs)
                assert Q.mutate(Q.mutate(packed, k), k) == packed
                counts["mutation_kernel_comparisons"] += 1
            if n <= 6:
                expected = any(
                    all(B[i][j] > 0 for i, j in zip((0,) + p, p + (0,)))
                    for p in permutations(range(1, n))
                )
                assert Q.hamiltonian(packed) == expected
                counts["hamiltonian_DP_vs_permutations"] += 1
    return dict(counts)


def main():
    if sys.flags.optimize:
        raise RuntimeError("Assertions required")
    out = {
        "separate_kernel_crosscheck": separate_kernel_crosscheck(),
        "status": "PASSED",
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
