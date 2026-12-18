"""Full-matrix polynomial replay of every position at ranks 4..30.

Arithmetic is the independent coefficient-tuple absolute-value implementation
in polynomial_kernel; expected cycles and weights are supplied explicitly.
"""
from collections import Counter
from pathlib import Path
import json
import time
from polynomial_kernel import initial, mu, add, mul, neg, absolute, ONE, A

HERE = Path(__file__).resolve().parent


def main():
    started = time.perf_counter()
    counts = Counter()
    records = []
    quadratic = add(mul(A, A), neg(ONE))
    for n in range(4, 31):
        for e in range(n - 1):
            j = min(e, n - 2 - e)
            if j == 0:
                word = [1, 0] + list(range(2, n))
                cycle = [0, 1] + list(range(n - 1, 1, -1)) + [0]
                weights = (
                    [mul(A, add(mul(A, A), (-2,))), quadratic] + [ONE] * (n - 3) + [A]
                )
            elif j == 1:
                word = list(range(1, n))
                cycle = [0] + list(range(n - 1, 0, -1)) + [0]
                weights = [A] + [ONE] * (n - 3) + [A, quadratic]
            else:
                word = (
                    [v for r in range(j - 1) for v in (j - r, j + 1 + r)]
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
                weights = (
                    [ONE, A]
                    + [quadratic] * (j - 1)
                    + [ONE] * (n - 2 * j - 1)
                    + [A]
                    + [quadratic] * (j - 1)
                )
            if e != j:
                word = [n - 1 - v for v in word]
                cycle = [n - 1 - v for v in reversed(cycle)]
                weights = list(reversed(weights))
                counts["reflected_positions"] += 1
            b = initial(n, e)
            for k in word:
                b = mu(b, k)
            assert sorted(cycle[:-1]) == list(range(n)) and cycle[0] == cycle[-1]
            actual = [b[i][k] for i, k in zip(cycle, cycle[1:])]
            assert actual == weights
            assert all(absolute(p) == p and p[0] > 0 for p in weights)
            assert len(word) == n - 2 + max(0, 2 - j)
            counts["position_parameter_families"] += 1
            counts["boundary_positions" if j < 2 else "deep_positions"] += 1
            records.append(
                {
                    "n": n,
                    "edge": e,
                    "depth": j,
                    "word": word,
                    "cycle": cycle,
                    "cycle_weight_coefficients_in_a_minus_2": weights,
                    "distance": len(word),
                }
            )
        if n % 10 == 0:
            print("ALL_POSITION_CONSTRUCTIONS", n, dict(counts), flush=True)
    report = {
        "status": "PASSED",
        "counts": dict(counts),
        "records": records,
        "domain": "Every integer a>=2 at ranks 4..30, all edge positions.",
        "scope": "Constructive witness and reflection checks. All-rank shortestness follows the written proof.",
        "seconds": time.perf_counter() - started,
    }
    (HERE / "construction_verification.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print("CONSTRUCTION_VERIFICATION_PASS", dict(counts), flush=True)


if __name__ == "__main__":
    main()
