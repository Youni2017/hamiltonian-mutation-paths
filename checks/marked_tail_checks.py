"""Finite audits of the marked polygon argument and the two repeat cases."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import sys, json
from arrows import mu, path, apply, component
from polygon_checks import triangulations, edges, matrix
from independent_bfs import Quiver


def marked_tails(c):
    # Every triangulation, every distinct word, every choice of omitted q.
    # Test a tight and a strict fan, with an extra core vertex.
    for m in range(1, 7):
        n = m + 3
        Q = Quiver(n)
        for tris in triangulations(0, m + 1):
            labels = [(0, 1)] + sorted(
                {e for t in tris for e in edges(t) if 1 < e[1] - e[0] < m + 1}
            )
            triangles = [
                {labels.index(x) for x in edges(t)}
                for t in tris
                if set(edges(t)) <= set(labels)
            ]
            M = matrix(tris, labels)
            c["triangulations"] += 1
            for U in (3, 6):
                B = [[0] * n for i in range(n)]
                for i, row in enumerate(M):
                    B[i][:m] = row
                v, h, z = m, m + 1, m + 2
                for i, j, w in [(v, 0, 2), (0, h, 3), (h, v, U), (z, h, 2), (v, z, 1)]:
                    B[i][j], B[j][i] = w, -w
                packed = tuple(B[i][j] for i, j in Q.pairs)

                def visit(S, seen):
                    if any(t <= seen for t in triangles):
                        return
                    possible = [
                        q
                        for q in range(m)
                        if q not in seen and not any(t <= seen | {q} for t in triangles)
                    ]
                    if not possible:
                        return
                    assert not Q.hamiltonian(S)
                    c["admissible_words"] += 1
                    c["marked_choices"] += len(possible)
                    if triangles:
                        c["words_with_triangle"] += 1
                    for k in range(m):
                        if k not in seen and len(seen) < m - 1:
                            visit(Q.mutate(S, k), seen | {k})

                visit(packed, set())


def branches(c):
    # Normalisation b -> x and b -> b+1, x=b-1. If b=2 add 0 -> x.
    for n in range(4, 9):
        q = n - 1
        for b, a in product((1, 2), (2, 5)):
            x = b - 1
            for dirs in product((-1, 1), repeat=q - b - 1):
                M = path(([1] if b == 2 else []) + [-a, 1, *dirs])
                if dirs and dirs[0] == 1:
                    r = b + 1
                    B = apply(M, [r, b])
                    assert B[x][b] == a and B[b][r] == 1 and B[r][x] == a
                    assert B[b + 2][b] == 1
                    F = tuple(tuple(-v for v in row) for row in mu(B, x))
                    assert F[x][b] == a and F[b][r] == a * a - 1 and F[r][x] == a
                    assert {j for j, t in enumerate(F[r]) if t > 0} == {x}
                    if b == 2:
                        assert F[b][0] == a and F[0][x] == 1
                        assert {j for j, t in enumerate(F[0]) if t > 0} == {x}
                    c["repeated_attachment_seeds"] += 1
                if q - b < 2:
                    continue
                for size in range(q - b):
                    for alpha in permutations(range(b + 1, q), size):
                        B = apply(M, alpha)
                        C = mu(B, b)
                        c["single_attachment_prefixes"] += 1
                        if len(component(C, b, x)) < n - 1:
                            continue
                        (u,) = [j for j in range(b + 1, q + 1) if B[b][j]]
                        assert B[u][b] == 1 and u in alpha
                        assert len(component(C, u, x)) < n - 1
                        assert C[x][b] == a and C[b][u] == 1 and C[u][x] == a
                        F = mu(C, x)
                        assert F[x][u] == a and F[u][b] == a * a - 1 and F[b][x] == a
                        assert {j for j, t in enumerate(F[b]) if t > 0} == {x}
                        assert all(
                            not F[i][j]
                            for i in range(b + 1)
                            for j in range(b + 1, q + 1)
                            if j != u
                        )
                        marked = {u} | (set(range(b + 1, q + 1)) - set(alpha))
                        # No three marked labels form a triangular face.
                        for i in marked:
                            for j in marked:
                                if F[i][j]:
                                    assert not any(F[j][k] and F[k][i] for k in marked)
                        c["repeated_diagonal_seeds"] += 1


def exchanges(c):
    for w in product((-1, 2), repeat=4):
        M = path(w)
        for prefix in ((), (1,), (2, 3), (1, 0, 2)):
            B = apply(M, prefix)
            for r, s in permutations(range(5), 2):
                if B[r][s]:
                    continue
                assert mu(B, s)[r] == B[r] and mu(B, r)[s] == B[s]
                assert apply(B, [r, s]) == apply(B, [s, r])
                c["mixed_row_exchanges"] += 1


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    c = Counter()
    exchanges(c)
    branches(c)
    marked_tails(c)
    result = {
        "status": "PASSED",
        "scope": "Whole-row exchanges on sample states. Normalised boundary prefixes for n=4..8 and a=2,5. Marked tails with 1..6 labels and two specified fan cores.",
        "counts": c,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
