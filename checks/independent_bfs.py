"""Standalone exact BFS using packed upper-triangular integer matrices.

No imports from other mutation/checking programs. No theorem-based pruning,
weight cutoff, isomorphism reduction or assumed distance bound is used.
Resource limits return UNKNOWN, never an exact lower bound.
"""
from collections import deque, Counter, defaultdict
from itertools import product
import csv
from pathlib import Path
import json, time, sys


class Quiver:
    def __init__(self, n):
        self.n = n
        self.pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.index = {pair: t for t, pair in enumerate(self.pairs)}
        self.rules = []
        for k in range(n):
            row = []
            for i, j in self.pairs:
                if k in (i, j):
                    row.append(None)
                else:
                    row.append(
                        (
                            self.index[min(i, k), max(i, k)],
                            1 if i < k else -1,
                            self.index[min(k, j), max(k, j)],
                            1 if k < j else -1,
                        )
                    )
            self.rules.append(row)

    def path(self, w):
        return tuple(w[i] if j == i + 1 else 0 for i, j in self.pairs)

    def mutate(self, B, k):
        """Update the packed upper triangle by the skew-symmetric mutation rule."""
        C = []
        for t, rule in enumerate(self.rules[k]):
            if rule is None:
                C.append(-B[t])
                continue
            i, si, j, sj = rule
            x = si * B[i]
            y = sj * B[j]
            C.append(B[t] + (abs(x) * y + x * abs(y)) // 2)
        return tuple(C)

    def hamiltonian(self, B):
        """Subset DP. Each bit in dp[mask] denotes an attainable last vertex."""
        n = self.n
        out = [0] * n
        incoming = [0] * n
        for value, (i, j) in zip(B, self.pairs):
            if value > 0:
                out[i] |= 1 << j
                incoming[j] |= 1 << i
            elif value < 0:
                out[j] |= 1 << i
                incoming[i] |= 1 << j
        if any(x == 0 for x in out) or any(x == 0 for x in incoming):
            return False
        full = (1 << n) - 1
        dp = [0] * (1 << n)
        dp[1] = 1
        for mask in range(1, full + 1, 2):
            ends = dp[mask]
            while ends:
                bit = ends & -ends
                ends -= bit
                i = bit.bit_length() - 1
                todo = out[i] & (full ^ mask)
                while todo:
                    b = todo & -todo
                    todo -= b
                    dp[mask | b] |= b
        return bool(dp[full] & incoming[0])

    def bfs(self, B, cap=500000, seconds=45):
        """Find the first target in level order, keeping each labelled state once."""
        start = time.perf_counter()
        queue = deque([(B, ())])
        seen = {B}
        expanded = 0
        layers = Counter()
        while queue:
            C, word = queue.popleft()
            expanded += 1
            layers[len(word)] += 1
            if self.hamiltonian(C):
                return {
                    "status": "EXACT",
                    "distance": len(word),
                    "witness": word,
                    "expanded": expanded,
                    "discovered": len(seen),
                    "expanded_by_depth": dict(layers),
                    "seconds": round(time.perf_counter() - start, 3),
                }
            if expanded % 1024 == 0 and time.perf_counter() - start > seconds:
                return {
                    "status": "UNKNOWN",
                    "reason": "time cap",
                    "expanded": expanded,
                    "discovered": len(seen),
                    "seconds": round(time.perf_counter() - start, 3),
                }
            for k in range(self.n):
                D = self.mutate(C, k)
                if D in seen:
                    continue
                if len(seen) >= cap:
                    return {
                        "status": "UNKNOWN",
                        "reason": "state cap",
                        "expanded": expanded,
                        "discovered": len(seen),
                    }
                seen.add(D)
                queue.append((D, word + (k,)))
        return {"status": "UNREACHABLE", "expanded": expanded, "discovered": len(seen)}


def grids():
    """Generate the ten grids without consulting the stored inputs or any distance."""
    grouped = defaultdict(list)

    def add(name, w):
        w = tuple(w)
        assert name not in grouped[w]
        grouped[w].append(name)

    for n in range(4, 9):
        ends = range(1, 4 if n < 8 else 3)
        for x, z in product(ends, repeat=2):
            for e, a in [(None, 1)] + [(e, a) for e in range(1, n - 2) for a in (2, 3)]:
                w = [x] + [1] * (n - 3) + [z]
                if e is not None:
                    w[e] = a
                if max(w) == 1:
                    continue
                add("aligned", [-v for v in w])
                if n < 8:
                    add("alternating", [(-1) ** (i + 1) * v for i, v in enumerate(w)])
        for e, a in product(range(n - 1), (2, 3)):
            w = [1] * (n - 1)
            w[e] = a
            add("alternating_single", [(-1) ** (i + 1) * v for i, v in enumerate(w)])
        if n <= 6:
            for signs in product((-1, 1), repeat=n - 1):
                for x, z in product((1, 2, 3), repeat=2):
                    if (x, z) != (1, 1):
                        w = [x] + [1] * (n - 3) + [z]
                        add("unit_interior", [s * v for s, v in zip(signs, w)])
                for e, a in product(range(n - 1), (2, 3)):
                    w = list(signs)
                    w[e] *= a
                    add("all_signs_single", w)
        for a in (2, 3, 4):
            for e in range(n - 1):
                w = [-1] * (n - 1)
                w[e] = -a
                add("main_aligned", w)
            add("reversed_end", [-a] + [1] * (n - 2))
        if n < 8:
            for e in [None] + list(range(1, n - 2)):
                for x, z in ((2, 3), (1, 4)):
                    w = [x] + [1] * (n - 3) + [z]
                    if e is not None:
                        w[e] = 3
                    add("extra_aligned", [-v for v in w])
                    add(
                        "extra_alternating",
                        [(-1) ** (i + 1) * v for i, v in enumerate(w)],
                    )
    # A separate all-sign audit of both boundary depths (both ends).
    for n in range(4, 8):
        for e in range(n - 1):
            if min(e, n - 2 - e) > 1:
                continue
            for signs in product((-1, 1), repeat=n - 1):
                w = list(signs)
                w[e] *= 2
                add("boundary_orientations", w)
    return grouped


def main():
    folder = Path(__file__).resolve().parent.parent / "data"
    folder.mkdir(exist_ok=True)
    inputs = grids()
    rows = []
    counts = Counter()
    for n in range(4, 9):
        Q = Quiver(n)
        for w, tags in inputs.items():
            if len(w) + 1 != n:
                continue
            result = Q.bfs(Q.path(w))
            rows.append(dict(weights=w, suites=tags, **result))
            counts[result["status"]] += 1
        print(n, dict(counts), flush=True)
        report = {
            "scope": "Deduplicated signed input tuples. No expected distances used.",
            "max_states": 500000,
            "seconds_per_input": 45,
            "counts": dict(counts),
            "cases": rows,
        }
        (folder / "search.json").write_text(json.dumps(report, indent=2) + "\n")
    # The two main article grids are supplied separately as well as in the union.
    for name in [
        "distances",
        "aligned",
        "alternating",
        "alternating_single",
        "main_laws",
        "boundary_orientations",
    ]:
        with (folder / (name + ".csv")).open("w", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(
                [
                    "n",
                    "signed_weights",
                    "status",
                    "distance",
                    "word",
                    "expanded",
                    "discovered",
                    "suites",
                ]
            )
            for r in rows:
                if name != "distances" and name not in r["suites"]:
                    if name != "main_laws" or not set(r["suites"]) & {
                        "main_aligned",
                        "reversed_end",
                    }:
                        continue
                writer.writerow(
                    [
                        len(r["weights"]) + 1,
                        json.dumps(r["weights"]),
                        r["status"],
                        r.get("distance", ""),
                        json.dumps(r.get("witness")),
                        r["expanded"],
                        r["discovered"],
                        " ".join(r["suites"]),
                    ]
                )
    if counts["EXACT"] != len(inputs):
        sys.exit(2)


if __name__ == "__main__":
    main()
