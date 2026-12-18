"""Ten targeted alternating paths. Depth-bounded BFS with a cut lower bound."""
from collections import Counter, deque
from pathlib import Path
from time import perf_counter
import json
import sys

from independent_bfs import Quiver
from arrows import path, apply


def cuts_and_mixed(Q, state):
    """Compute all articulation vertices by deleting one vertex at a time."""
    adjacent = [0] * Q.n
    sources, sinks = 0, 0
    for weight, (i, j) in zip(state, Q.pairs):
        if weight:
            adjacent[i] |= 1 << j
            adjacent[j] |= 1 << i
            if weight < 0:
                i, j = j, i
            sources |= 1 << i
            sinks |= 1 << j
    full = (1 << Q.n) - 1
    cuts = []
    for k in range(Q.n):
        remaining = full ^ (1 << k)
        frontier = remaining & -remaining
        while frontier:
            bit = frontier & -frontier
            remaining ^= bit
            frontier = (frontier | adjacent[bit.bit_length() - 1]) & remaining
        if remaining:
            cuts.append(k)
    return cuts, sources & sinks


def search(weights, budget, cap=500000, seconds=45):
    Q = Quiver(len(weights) + 1)
    start = perf_counter()
    initial = Q.path(weights)
    queue = deque([(initial, ())])
    seen = {initial}
    counts = Counter()

    def record(status, **fields):
        return dict(
            status=status,
            budget=budget,
            discovered=len(seen),
            expanded=sum(counts.values()),
            by_depth=dict(counts),
            seconds=round(perf_counter() - start, 3),
            **fields
        )

    while queue:
        B, word = queue.popleft()
        counts[len(word)] += 1
        if perf_counter() - start >= seconds:
            return record("UNKNOWN", reason="time cap")
        left = budget - len(word)
        if Q.hamiltonian(B):
            return record("EXACT", distance=len(word), witness=word)
        if left == 0:
            continue
        cuts, mixed = cuts_and_mixed(Q, B)
        if len(cuts) > left:
            continue
        # At equality each cut must be visited exactly once. A non-mixed
        # mutation preserves that cut and cannot be its only visit.
        options = (
            range(Q.n) if left > len(cuts) else [k for k in cuts if mixed & (1 << k)]
        )
        for k in options:
            C = Q.mutate(B, k)
            if C in seen:
                continue
            if len(seen) >= cap:
                return record("UNKNOWN", reason="state cap")
            seen.add(C)
            queue.append((C, word + (k,)))
    return record("EXCLUDED_THROUGH_BUDGET")


def main():
    if sys.flags.optimize:
        raise RuntimeError("Assertions required")
    from verify_distances import has_cycle

    cases = []
    for n in (9, 10):
        for e, a in [(e, a) for e in range(2, (n - 2) // 2 + 1) for a in (2, 3)]:
            w = [(-1) ** (i + 1) * (a if i == e else 1) for i in range(n - 1)]
            trials = [search(w, n)]
            if trials[-1]["status"] == "EXCLUDED_THROUGH_BUDGET":
                trials.append(search(w, n + 1))
            last = trials[-1]
            if last["status"] == "EXACT":
                assert len(last["witness"]) == last["distance"]
                assert has_cycle(apply(path(w), last["witness"]))
            cases.append(dict(weights=w, depth=e, trials=trials))
            print(n, e, a, trials, flush=True)
    report = dict(cases=cases, cap_per_trial=500000, seconds_per_trial=45)
    report["status"] = (
        "PASSED"
        if all(c["trials"][-1]["status"] == "EXACT" for c in cases)
        else "INCOMPLETE"
    )
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    if any(c["trials"][-1]["status"] != "EXACT" for c in cases):
        sys.exit(2)


if __name__ == "__main__":
    main()
