"""Rational diagonal congruence and the four seeds of the boundary proof."""
from datetime import datetime, timezone
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import random, json, sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "general"))
import polynomial_kernel as poly


def mutation(B, k):
    n = len(B)
    return tuple(
        tuple(
            -B[i][j]
            if k in (i, j)
            else B[i][j]
            + max(B[i][k], 0) * max(B[k][j], 0)
            - max(-B[i][k], 0) * max(-B[k][j], 0)
            for j in range(n)
        )
        for i in range(n)
    )


def scaled(B, d):
    return tuple(
        tuple(d[i] * B[i][j] * d[j] for j in range(len(B))) for i in range(len(B))
    )


def path(s):
    n = len(s) + 1
    return tuple(
        tuple(s[i] if j == i + 1 else -s[j] if i == j + 1 else 0 for j in range(n))
        for i in range(n)
    )


def congruence():
    rng = random.Random(20261124)
    counts = {"unit_diagonal": 0, "source_sink": 0, "restricted_word_prefixes": 0}
    for n in range(4, 10):
        for trial in range(20):
            B = [[0] * n for _ in range(n)]
            for i, j in combinations(range(n), 2):
                B[i][j] = rng.randint(-5, 5)
                B[j][i] = -B[i][j]
            k = rng.randrange(n)
            d = [Fraction(rng.randint(1, 7), rng.randint(1, 7)) for _ in range(n)]
            d[k] = Fraction(1)
            assert mutation(scaled(B, d), k) == scaled(mutation(B, k), d)
            counts["unit_diagonal"] += 1
            for direction in (-1, 1):
                for j in range(n):
                    if j != k:
                        B[k][j] = direction * rng.randint(0, 7)
                        B[j][k] = -B[k][j]
                d[k] = Fraction(3, 7)
                assert mutation(scaled(B, d), k) == scaled(mutation(B, k), d)
                counts["source_sink"] += 1
    for weights in ([2, 2, 1, 1, 1], [2, 3, 3, 2, 1, 1], [2, 2, 3, 3, 1, 1, 1]):
        n = len(weights) + 1
        lam = [Fraction(1)]
        for i, w in enumerate(weights):
            lam.append(lam[-1] * (w if i % 2 == 0 else Fraction(1, w)))
        for t in sorted(set(lam)):
            d = [(t / lam[i]) ** ((-1) ** i) for i in range(n)]
            assert all(d[i] * d[i + 1] == weights[i] for i in range(n - 1))
            labels = [i for i in range(n) if lam[i] == t]
            U = path([rng.choice([-1, 1]) for _ in weights])
            B = scaled(U, d)
            for _ in range(20):
                k = rng.choice(labels)
                U = mutation(U, k)
                B = mutation(B, k)
                assert B == scaled(U, d)
                counts["restricted_word_prefixes"] += 1
    return counts


def rows():
    """Test the symbolic upper triangles in the proof of the first lower bound."""
    a, one, zero = poly.A, poly.ONE, poly.ZERO
    A = poly.add(poly.mul(a, a), poly.neg(one))
    checked = 0
    for n in range(4, 21):
        for e, prefix, size, orientation, expected in [
            (0, (1,), 3, -1, (a, poly.neg(a), one)),
            (0, (1, 0), 3, -1, (poly.neg(a), a, poly.neg(A))),
            (1, (1,), 3, -1, (one, poly.neg(a), a)),
            (1, (2,), 4, -1, (poly.neg(one), zero, zero, a, poly.neg(a), one)),
            (1, (2, 1), 4, -1, (one, zero, poly.neg(a), poly.neg(a), a, poly.neg(A))),
            (1, (2, 1), 4, 1, (poly.neg(one), a, zero, poly.neg(a), a, poly.neg(A))),
        ]:
            B = [list(row) for row in poly.initial(n, e)]
            if orientation > 0:
                B[0][1], B[1][0] = one, poly.neg(one)
            initial = [row[:] for row in B]
            for k in prefix:
                B = poly.mu(B, k)
            entries = tuple(B[i][j] for i in range(size) for j in range(i + 1, size))
            assert entries == expected, (n, prefix, entries, expected)
            assert all(tuple(B[i]) == tuple(initial[i]) for i in range(size, n))
            checked += 1
    return {
        "symbolic_prefixes": checked,
        "ranks": [4, 20],
        "domain": "a >= 2, coefficients in a-2",
    }


def main():
    out = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "congruence": congruence(),
        "complete_rows": rows(),
    }
    out.update(status="PASSED")
    (ROOT / "focused_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    main()
