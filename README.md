# Hamiltonian mutation distance on paths with one heavy edge

Computational supplement to the paper by Zihan Chen, University of Pennsylvania. Version 1.0.0 contains the computations recorded on 17 December 2026.

How many vertex mutations does it take to create a directed Hamiltonian cycle? This repository gives the signed paths, shortest mutation words, search programs and checks for the finite computations in Section 6.

- [Read the four-page guide](supplement/reproducibility.pdf) for the input families, algorithms and a map from the programs to statements in the paper.
- [Browse 1,436 distances and witnesses](data/distances.csv) for paths on four through eight vertices. The first row gives a path with signed weights `[-1, -2, -1]` and a shortest word `[1, 2, 1]`. Vertices are numbered from zero and mutations are applied from left to right.
- [Inspect the ten larger examples](checks/targeted.json) on nine and ten vertices and the [separate search for shorter words](checks/crosscheck_targets.json).

## Reproduce the results

Use a fresh clone or an extracted source archive. Run the commands below from the directory containing this README. The recorded environment used Python 3.11.7 and SymPy 1.14.0. Keep Python assertions enabled.

First check the original files with `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux. Use a separate working copy for reruns because the programs write results to the same paths.

### Check the saved distances

In a Python 3.11 environment, run

```sh
python3 -m pip install -r requirements.txt
python3 -B checks/run_all.py --preflight
python3 -B checks/verify_distances.py
```

A successful replay reports `PASSED` and an input count of 1,436. The verifier checks the frozen grid, replays each word and checks its length and final cycle. The search supplies the exclusion of shorter words.

### Repeat all 12 computations

```sh
python3 -B checks/run_all.py
```

This repeats the unrestricted search, checks the ten additional inputs, and runs the symbolic and local tests. The recorded run took about two minutes on an arm64 Mac. Timings depend on the machine. See the [execution manifest](audit/execution_manifest.json) for versions, hashes and exit codes, and [individual logs](qa/) for each program.

## Data and scope

- [Frozen input set](data/inputs.json) contains 1,436 distinct signed tuples with grid memberships and no distances. Its SHA-256 is `5380f5b04d9f92c45825ca6b3c9f1ff4d0142b40b0a0cf779b907be21954656a`. It was extracted from the earlier experiment. The generator is used by the search alone. The verifier compares the output to this fixed list.
- [Unrestricted search](data/search.json) and [CSV](data/distances.csv) cover orders 4 to 8. The [ledger](checks/verify_distances.json) records overlap. All searches returned `EXACT`.
- [Boundary rule](data/boundary_orientations.csv), [position and endpoint reversal](data/main_laws.csv), [aligned paths](data/aligned.csv), [alternating paths](data/alternating.csv) and [alternating paths with one heavy edge](data/alternating_single.csv) are overlapping subsets.
- [Ten additional cases](checks/targeted.json) at orders 9 and 10 use budgeted searches. [Independent exclusion of shorter words](checks/crosscheck_targets.json) uses a full-matrix kernel, a different traversal order and the same necessary cut bound. Both algorithms are described in Section 6.2.
- A state or time cap gives `UNKNOWN`. Exhausting a depth budget only excludes shorter or equal lengths. The order-9 and order-10 depth-zero and depth-one entries in the paper follow from Theorem 1.1.

## Citation

[The citation file](CITATION.cff) identifies the computational supplement and its version.

## License

The [MIT License](LICENSE) covers the software, data and documentation in this repository.
