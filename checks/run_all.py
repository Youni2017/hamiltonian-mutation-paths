"""Run the computational supplement from a clean extraction."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
PROGRAMS = [
    "independent_bfs",
    "verify_distances",
    "targeted",
    "crosscheck_targets",
    "kernel_checks",
    "focused_checks",
    "general/check_constructions",
    "extension_checks",
    "oriented_boundary_checks",
    "fan_directions",
    "marked_tail_checks",
    "alternating_checks",
]
SCRIPTS = ["checks/" + s + ".py" for s in PROGRAMS]
REQUIRED = SCRIPTS + [
    "checks/run_all.py",
    "checks/general/polynomial_kernel.py",
    "checks/arrows.py",
    "checks/polygon_checks.py",
    "data/inputs.json",
    "requirements.txt",
]


def utc():
    return datetime.now(timezone.utc).isoformat()


def preflight():
    missing = [f for f in REQUIRED if not (ROOT / f).is_file()]
    if missing:
        sys.exit(
            "Incomplete archive. Missing paths before search:\n"
            + "\n".join(missing)
            + "\nExtract the complete ZIP or use restore_layout.py on a flat copy."
        )
    try:
        import sympy
    except ImportError:
        sys.exit("Install requirements with python3 -m pip install -r requirements.txt")
    from verify_distances import frozen_inputs

    frozen_inputs()
    print("Required files, SymPy and frozen input checksum verified.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        sys.exit("Run without -O. Assertions must remain enabled.")
    preflight()
    if args.preflight:
        return
    for name in ("qa", "audit"):
        (ROOT / name).mkdir(exist_ok=True)
    out = ROOT / "audit/execution_manifest.json"
    runs = []
    report = dict(
        started_utc=utc(),
        python=platform.python_version(),
        sympy=version("sympy"),
        platform=platform.system(),
        machine=platform.machine(),
        required_files={
            p: sha256((ROOT / p).read_bytes()).hexdigest() for p in REQUIRED
        },
        planned=SCRIPTS,
        runs=runs,
    )
    start = perf_counter()

    def checkpoint():
        report["all_passed"] = len(runs) == len(SCRIPTS) and all(
            r["returncode"] == 0 for r in runs
        )
        report["elapsed_seconds"] = round(perf_counter() - start, 3)
        out.write_text(json.dumps(report, indent=2) + "\n")

    checkpoint()
    for script in SCRIPTS:
        t0 = perf_counter()
        record = dict(
            script=script, started_utc=utc(), sha256=report["required_files"][script]
        )
        result = subprocess.run(
            [sys.executable, "-B", script],
            cwd=ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        record.update(
            finished_utc=utc(),
            seconds=round(perf_counter() - t0, 3),
            returncode=result.returncode,
        )
        runs.append(record)
        (ROOT / "qa" / ("run_" + Path(script).stem + ".log")).write_text(result.stdout)
        checkpoint()
        if result.returncode:
            print(result.stdout[-4000:])
            break
        print("passed", script, record["seconds"], flush=True)
    report["finished_utc"] = utc()
    checkpoint()
    if not report["all_passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
