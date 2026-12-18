"""Read previously saved searches, replay each witness and then test stated results."""
import json, sys
from collections import Counter
from pathlib import Path
import hashlib
from arrows import path, apply
from extension_checks import mixed_levels

INPUT_SHA256 = "5380f5b04d9f92c45825ca6b3c9f1ff4d0142b40b0a0cf779b907be21954656a"


def frozen_inputs():
    data = (Path(__file__).resolve().parents[1] / "data/inputs.json").read_bytes()
    assert hashlib.sha256(data).hexdigest() == INPUT_SHA256
    rows = json.loads(data)
    lookup = {tuple(c["weights"]): c["suites"] for c in rows}
    assert len(rows) == len(lookup) == 1436
    return lookup


def has_cycle(B):
    def visit(v, remaining):
        if not remaining:
            return B[v][0] > 0
        return any(B[v][x] > 0 and visit(x, remaining - {x}) for x in remaining)

    return visit(0, set(range(1, len(B))))


def check(w, names, r):
    n = len(w) + 1
    a = [abs(v) for v in w]
    d = r["distance"]
    witness = r["witness"]
    assert len(witness) == d
    B = apply(path(w), witness)
    assert has_cycle(B)
    mixed_levels(w, witness)
    if "reversed_end" in names:
        assert d == n + 1
    if "main_aligned" in names:
        e = a.index(max(a))
        assert d == n - 2 + max(0, 2 - min(e, n - 2 - e))
    if "aligned" in names or "extra_aligned" in names:
        depth = max(min(i, n - 2 - i) for i, v in enumerate(a) if v > 1)
        assert d == n - 2 + max(0, 2 - depth), (w, r)
    if "unit_interior" in names:
        assert d >= n - 1
    if any("alternating" in k for k in names):
        assert d >= n - 1 + int(max(a[1:-1]) == 1)
    if a.count(1) == n - 2:
        if all(x * y < 0 for x, y in zip(w, w[1:])):
            assert d >= n, (w, d)
        e = a.index(max(a))
        j = min(e, n - 2 - e)
        if j <= 1:
            aligned = any(0 <= k < len(w) and w[k] * w[e] > 0 for k in (e - 1, e + 1))
            assert d == n - j + int(not aligned), (w, d)


def grid_ledger(cases):
    names = [
        "main_aligned",
        "reversed_end",
        "aligned",
        "alternating",
        "all_signs_single",
        "alternating_single",
        "unit_interior",
        "extra_aligned",
        "extra_alternating",
        "boundary_orientations",
    ]
    covered = set()
    ledger = {}
    for name in names:
        group = {w for w, r in cases.items() if name in r["suites"]}
        new = len(group - covered)
        covered.update(group)
        ledger[name] = dict(size=len(group), new=new, cumulative=len(covered))
    assert covered == cases.keys()
    assert set(names) == {tag for r in cases.values() for tag in r["suites"]}
    counts = Counter()
    for w, r in cases.items():
        if "boundary_orientations" not in r["suites"]:
            continue
        n = len(w) + 1
        e = list(map(abs, w)).index(2)
        depth = min(e, n - 2 - e)
        aligned = any(0 <= k < len(w) and w[k] * w[e] > 0 for k in (e - 1, e + 1))
        assert 4 <= n <= 7 and depth <= 1 and sum(abs(x) > 1 for x in w) == 1
        counts[
            str(n) + "_" + str(depth) + "_" + ("aligned" if aligned else "isolated")
        ] += 1
    for n in range(4, 8):
        for j in (0, 1):
            rows = sum(min(i, n - 2 - i) == j for i in range(n - 1)) * 2 ** (n - 1)
            assert counts[f"{n}_{j}_isolated"] == rows // (2 ** (j + 1))
            assert counts[f"{n}_{j}_aligned"] == rows - rows // (2 ** (j + 1))
    return ledger, counts


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Run with assertions enabled")
    raw = json.loads(
        (Path(__file__).resolve().parents[1] / "data/search.json").read_text()
    )["cases"]
    cases = {tuple(r["weights"]): r for r in raw}
    expected_inputs = frozen_inputs()
    assert len(cases) == len(raw) and cases.keys() == expected_inputs.keys()
    example = cases[(-1, 1, -2, 1, -1)]
    assert [example["expanded_by_depth"][str(d)] for d in range(7)] == [
        1,
        6,
        20,
        49,
        124,
        326,
        820,
    ]
    # The paper gives one witness. The BFS may return another shortest word.
    printed_word = [0, 3, 2, 1, 3, 4, 1]
    assert example["distance"] == len(printed_word)
    assert has_cycle(apply(path(example["weights"]), printed_word))
    counts, excess = Counter(), Counter()
    table = {}
    for w, r in cases.items():
        assert (
            sorted(r["suites"]) == sorted(expected_inputs[w]) and r["status"] == "EXACT"
        )
        check(w, r["suites"], r)
        counts.update(r["suites"])
        if "alternating" in r["suites"]:
            excess[r["distance"] - len(w) - int(max(map(abs, w[1:-1])) == 1)] += 1
        if "alternating_single" in r["suites"]:
            e = list(map(abs, w)).index(max(map(abs, w)))
            depth = min(e, len(w) - 1 - e)
            assert (
                table.setdefault(len(w) + 1, {}).setdefault(depth, r["distance"])
                == r["distance"]
            )
    ledger, orientation = grid_ledger(cases)
    result = {
        "status": "PASSED",
        "inputs_sha256": INPUT_SHA256,
        "ledger": ledger,
        "orientation": orientation,
        "input_count": len(raw),
        "by_suite": counts,
        "alternating_excess": excess,
        "alternating_table": table,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
