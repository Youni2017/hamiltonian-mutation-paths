"""Check the ten extra distances with full matrices and a separate depth-first search."""
from pathlib import Path
from time import perf_counter
import json
import sys

from arrows import path, apply, component, mu
from verify_distances import has_cycle


def exclude(B, depth):
    """Try all continuations through depth, using only the necessary cut count.

    Memoise the greatest remaining budget previously explored. In particular,
    we do not use the mixed-visit pruning in the packed search.
    """
    best = {}
    n = len(B)
    started = perf_counter()

    def visit(M, r):
        if best.get(M, -1) >= r:
            return
        if len(best) >= 500000 or perf_counter() - started >= 45:
            raise TimeoutError("UNKNOWN: state or time cap")
        best[M] = r
        cuts = [k for k in range(n) if len(component(M, k, int(k == 0))) != n - 1]
        if len(cuts) > r:
            return
        if not cuts:
            assert not has_cycle(M), "shorter witness"
        if r:
            choices = cuts if len(cuts) == r else range(n)
            for k in reversed(choices):
                visit(mu(M, k), r - 1)

    visit(B, depth)
    return len(best)


def main():
    if sys.flags.optimize:
        sys.exit("Assertions required")
    cases = json.loads(Path(__file__).with_name("targeted.json").read_text())["cases"]
    inputs = {
        tuple((-1) ** (i + 1) * (a if i == e else 1) for i in range(n - 1))
        for n in [9, 10]
        for e in range(2, n // 2)
        for a in [2, 3]
    }
    assert len(cases) == len(inputs) == 10
    output = []
    for case in cases:
        w = tuple(case["weights"])
        inputs.remove(w)
        r = case["trials"][-1]
        assert r["status"] == "EXACT"
        B = path(w)
        assert len(r["witness"]) == r["distance"] and has_cycle(apply(B, r["witness"]))
        count = exclude(B, r["distance"] - 1)
        output.append(dict(weights=w, excluded_through=r["distance"] - 1, states=count))
    # Check the bounded search on every small alternating single-heavy input
    # against the separate, unrestricted BFS.
    from targeted import search

    raw = json.loads(
        (Path(__file__).resolve().parents[1] / "data/search.json").read_text()
    )["cases"]
    sample = [c for c in raw if "alternating_single" in c["suites"]]
    assert len(sample) == 50
    for c in sample:
        trial = search(c["weights"], len(c["weights"]) + 2)
        assert trial["status"] == "EXACT" and trial["distance"] == c["distance"]
    report = dict(status="PASSED", targets=output, comparisons=len(sample))
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)


if __name__ == "__main__":
    main()
