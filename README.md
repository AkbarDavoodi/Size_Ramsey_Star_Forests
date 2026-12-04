# Size Ramsey numbers of star forests

This Python program checks the Burr–Erdős–Faudree–Rousseau–Schelp formula ([Erdős Problem #561](https://www.erdosproblems.com/561)) for all unordered pairs of nonempty star forests whose conjectured size Ramsey number is at most 12. It is the computational supplement to the manuscript *Size Ramsey numbers of star forests with and without isolated edges*. The search gives a reproducible check of the conjectured values in this finite range.

## Run the search

Use Python 3.10 or later. On macOS or Linux, install the pinned dependencies in a virtual environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The `pynauty` dependency is a native extension. If pip has to build it from source, a C compiler and build tools must be available.

Run the full verification with two worker processes.

```sh
python verify_star_forests.py 12 2 --json results/reproduced-L12.json
```

The first positional argument is the largest conjectured value to check, from `1` to `14`. The second is the number of worker processes. Their defaults are `12` and `2`. Larger bounds require more time and memory. `--json` is optional and saves the result for later inspection. Use `--help` to see the command-line options.

The recorded run checked **578 unordered pairs** and **3,433,102 lower-bound host instances**, with **zero failures**. The largest host level contains **15,216 graphs** with 11 edges. [`results/L12.json`](results/L12.json) contains the result for each pair. The packaged verifier finished in about 119 seconds with six workers on Linux using Python 3.12.16. Run times and the order of progress messages vary by machine and worker count.

The JSON records the Python and dependency versions, the graph and pair counts by level, the number of lower hosts checked, and the result for each pair. A pair record gives the target size lists, its value of `L`, whether the upper host passed, and the number of Ramsey hosts found below the conjectured value.

For a quick check, run the tests and a smaller search.

```sh
python -m unittest discover -s tests
python verify_star_forests.py 6 1
```

## What the code checks

Let the sizes of the stars in the two forests be given as nonincreasing lists `a` and `b`, where each size is a positive number of edges. For each index sum `k`, let `ell[k]` be the largest value of `a[i] + b[j] - 1` among pairs with `i + j = k`. The conjectured value `L` is the sum of those diagonal maxima.

1. **Target pairs.** The script generates the nonempty star forests with at most `LMAX` edges. This suffices because the conjectured value of a pair is at least the number of edges in either target. It keeps one ordering of each pair with `L <= LMAX`.
2. **Host graphs.** The first two levels are the empty graph and the single edge. The script then grows the graphs one edge at a time. Each step adds an edge between two existing vertices, a pendant edge, or a disjoint edge. Deleting any edge and removing the resulting isolated vertices reverses one of these steps. The procedure therefore reaches every graph without isolated vertices. `pynauty` canonical certificates retain one graph per isomorphism class. Counts at each level are checked against [OEIS A000664](https://oeis.org/A000664).
3. **Lower bound.** For each pair, the script checks every host with exactly `L - 1` edges up to isomorphism. A smaller host could reach that size by adding disjoint edges, which preserves the Ramsey property. To reject a host, it suffices to find one edge coloring with neither a red copy of the first target nor a blue copy of the second. The mask order is determined by a seed and an odd step modulo the number of colorings. This order visits every coloring once if the search runs to completion. The search for a host stops as soon as it finds an avoiding coloring.
4. **Upper bound.** The disjoint union of stars with sizes `ell[k]` gives the general upper bound. The script also verifies the Ramsey property of this host for each enumerated pair as a check of the implementation.

To detect a target forest in one color, the program backtracks over the locations of stars with at least two edges. The uncovered vertices must then contain a matching as large as the number of components with a single edge. A greedy match can certify that enough edges exist. If it falls short, the verifier uses an exact maximum matching. Target copies are subgraphs, so extra edges between their vertices are permitted.

## Check the applications of theorem hypotheses

```sh
python check_small_cases.py
```

This separate script enumerates the target pairs up to `L = 16` and checks the hypotheses of the results used in the manuscript. Those criteria cover 1,991 of the 1,992 pairs. The remaining pair has size lists `(2, 1, 1)` and `(4, 2, 1)` and is resolved by the additional two-matching argument in the manuscript. The script checks the numerical hypotheses for that argument as well. See [`results/proof-coverage-L16.txt`](results/proof-coverage-L16.txt). This check works with the target lists. The exhaustive host and coloring search reported here goes through `L = 12`.

## Automated checks

GitHub Actions runs the unit tests, the small exhaustive search, and the check of theorem hypotheses on pushes and pull requests. A mismatch in graph counts or a failed verification produces a nonzero exit status. In the **Actions** tab, a manual run can also check all 578 pairs and upload its JSON result as a workflow artifact.

## Citing the computation

If you use the verifier, cite the accompanying manuscript and identify the release or commit you ran. See [`CITATION.cff`](CITATION.cff) for software citation metadata. The host enumeration uses [pynauty](https://pypi.org/project/pynauty/) and the matching routine uses [NetworkX](https://networkx.org/). The graph counts are checked against [OEIS A000664](https://oeis.org/A000664).

The project is distributed under the [MIT license](LICENSE). Dependencies are distributed under their own licenses.
