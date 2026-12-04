#!/usr/bin/env python3
"""Exhaustive size Ramsey verification for finite pairs of star forests."""

import argparse
import itertools
import json
from collections import Counter
from functools import lru_cache
from importlib.metadata import version
from multiprocessing import Pool
from pathlib import Path
import platform
import random
import time

import networkx as nx
from pynauty import Graph as NautyGraph, certificate


# Unlabeled simple graphs with m edges and no isolated vertices.
A000664 = (1, 1, 2, 5, 11, 26, 68, 177, 497, 1476, 4613, 15216, 52944, 193367)
DEFAULT_LMAX = 12
DEFAULT_WORKERS = 2
LEVELS = None


def canonical_form(n, edges):
    """Return an isomorphism invariant certificate for the graph."""
    adj = {v: [] for v in range(n)}
    for x, y in edges:
        adj[x].append(y)
        adj[y].append(x)
    return n, certificate(NautyGraph(n, adjacency_dict=adj))


def graphs_by_edges(max_edges):
    """Generate one representative per class, with no isolated vertices.

    Removing an edge and its isolated endpoints removes zero, one, or two
    vertices. The three inverse operations below cover all possibilities.
    """
    levels = {0: [(0, ())]}
    if max_edges >= 1:
        levels[1] = [(2, ((0, 1),))]
    for m in range(2, max_edges + 1):
        representatives = {}
        for n, edges in levels[m - 1]:
            present = set(edges)
            for x in range(n):
                for y in range(x + 1, n):
                    if (x, y) not in present:
                        augmented = edges + ((x, y),)
                        representatives.setdefault(canonical_form(n, augmented), (n, augmented))
                augmented = edges + ((x, n),)
                representatives.setdefault(canonical_form(n + 1, augmented), (n + 1, augmented))
            augmented = edges + ((n, n + 1),)
            representatives.setdefault(canonical_form(n + 2, augmented), (n + 2, augmented))
        levels[m] = list(representatives.values())
    return levels


def has_matching(vertices, adj, size):
    """Test for a matching of the requested size in the induced graph."""
    edges = [
        (v, w)
        for v in sorted(vertices)
        for w in adj[v]
        if v < w and w in vertices
    ]
    if len(edges) < size:
        return False

    # A successful greedy match is already a certificate. On failure, use
    # the exact maximum (the greedy matching can be smaller than the maximum).
    free = set(vertices)
    matched = 0
    for v, w in edges:
        if v in free and w in free:
            free.remove(v)
            free.remove(w)
            matched += 1
            if matched == size:
                return True
    graph = nx.Graph()
    graph.add_edges_from(edges)
    return len(nx.max_weight_matching(graph, maxcardinality=True)) >= size


@lru_cache(maxsize=None)
def profile(sizes):
    big = tuple(sorted((size for size in sizes if size >= 2), reverse=True))
    return sum(sizes), sum(sizes) + len(sizes), big, len(sizes) - len(big)


def contains_star_forest(n, edges, sizes):
    """Test for a vertex-disjoint collection of stars as a subgraph."""
    edge_count, vertex_count, big, singles = profile(tuple(sizes))
    if len(edges) < edge_count or n < vertex_count:
        return False
    adj = [set() for _ in range(n)]
    for x, y in edges:
        adj[x].add(y)
        adj[y].add(x)

    def search(k, used, last_centre):
        if k == len(big):
            return singles == 0 or has_matching(set(range(n)) - used, adj, singles)
        size = big[k]
        start = last_centre + 1 if k > 0 and big[k - 1] == size else 0
        for centre in range(start, n):
            if centre in used or len(adj[centre]) < size:
                continue
            free = sorted(adj[centre] - used)
            for leaves in itertools.combinations(free, size):
                if search(k + 1, used | {centre, *leaves}, centre):
                    return True
        return False

    return search(0, set(), -1)


def coloring_masks(edge_count, seed):
    """Visit every red edge set once using an odd step modulo 2**edge_count."""
    total = 1 << edge_count
    rng = random.Random(seed)
    first = rng.randrange(total)
    step = rng.randrange(total) | 1
    for i in range(total):
        yield (first + i * step) & (total - 1)


def avoiding_coloring(n, edges, f1, f2, seed=0):
    """Return a red-edge bit mask avoiding both targets, or None if Ramsey."""
    m = len(edges)
    if not contains_star_forest(n, edges, f1):
        return (1 << m) - 1  # all red
    if not contains_star_forest(n, edges, f2):
        return 0  # all blue

    red_min, blue_min = sum(f1), sum(f2)
    indexed_edges = tuple((1 << i, edge) for i, edge in enumerate(edges))
    for mask in coloring_masks(m, seed):
        red_count = mask.bit_count()
        if red_count >= red_min:
            red = [edge for bit, edge in indexed_edges if mask & bit]
            if contains_star_forest(n, red, f1):
                continue
        if m - red_count >= blue_min:
            blue = [edge for bit, edge in indexed_edges if not mask & bit]
            if contains_star_forest(n, blue, f2):
                continue
        return mask
    return None


def is_ramsey(n, edges, f1, f2, seed=0):
    return avoiding_coloring(n, edges, f1, f2, seed) is None


def diagonal_maxima(f1, f2):
    a, b = sorted(f1, reverse=True), sorted(f2, reverse=True)
    maxima = [0] * (len(a) + len(b) - 1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            maxima[i + j] = max(maxima[i + j], left + right - 1)
    return maxima


def threshold(f1, f2):
    return sum(diagonal_maxima(f1, f2))


def star_host(f1, f2):
    edges, n = [], 0
    for size in diagonal_maxima(f1, f2):
        edges.extend((n, leaf) for leaf in range(n + 1, n + size + 1))
        n += size + 1
    return n, tuple(edges)


def star_forests(max_edges):
    """Generate all nonempty partitions of at most max_edges into star sizes."""
    def extend(prefix, largest, remaining):
        if prefix:
            yield prefix
        for size in range(min(largest, remaining), 0, -1):
            yield from extend(prefix + (size,), size, remaining - size)

    yield from extend((), max_edges, max_edges)


def target_pairs(lmax):
    # Fixing a largest star in the other forest gives L >= e(F_i).
    forests = sorted(star_forests(lmax))
    pairs = []
    for f1, f2 in itertools.combinations_with_replacement(forests, 2):
        value = threshold(f1, f2)
        if value <= lmax:
            pairs.append((value, f1, f2))
    return sorted(pairs)


def init_worker(levels):
    global LEVELS
    LEVELS = levels


def check_pair(pair):
    value, f1, f2 = pair
    n, edges = star_host(f1, f2)
    upper_mask = avoiding_coloring(n, edges, f1, f2)
    candidates = LEVELS[value - 1]
    lower_counterexamples, first_lower = 0, None
    for index, (n, edges) in enumerate(candidates):
        if is_ramsey(n, edges, f1, f2, seed=index):
            lower_counterexamples += 1
            if first_lower is None:
                first_lower = {"vertices": n, "edges": edges}
    result = {
        "f1": f1,
        "f2": f2,
        "L": value,
        "upper_host_ok": upper_mask is None,
        "lower_hosts_checked": len(candidates),
        "ramsey_lower_hosts": lower_counterexamples,
    }
    if upper_mask is not None:
        result["upper_avoiding_mask"] = upper_mask
    if first_lower is not None:
        result["first_ramsey_lower_host"] = first_lower
    return result


def verify_graph_counts(levels):
    """Check every generated level against A000664, including the empty graph."""
    counts = {}
    for m, graphs in levels.items():
        observed, expected = len(graphs), A000664[m]
        counts[m] = observed
        status = "ok" if observed == expected else "MISMATCH"
        print(f"graphs with {m:2d} edges: {observed:6d} (A000664: {expected}) {status}", flush=True)
        if observed != expected:
            raise ValueError(f"graph enumeration disagrees with A000664 at {m} edges")
    return counts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lmax", nargs="?", type=int, default=DEFAULT_LMAX,
                        help="largest conjectured value to check (default: %(default)s)")
    parser.add_argument("workers", nargs="?", type=int, default=DEFAULT_WORKERS,
                        help="worker processes (default: %(default)s)")
    parser.add_argument("--json", type=Path, metavar="PATH", help="write a machine-readable run report")
    args = parser.parse_args(argv)
    if not 1 <= args.lmax <= len(A000664):
        parser.error(f"LMAX must be between 1 and {len(A000664)}")
    if args.workers < 1:
        parser.error("WORKERS must be at least one")

    start = time.perf_counter()
    levels = graphs_by_edges(args.lmax - 1)
    try:
        graph_counts = verify_graph_counts(levels)
    except ValueError as exc:
        parser.exit(1, f"error: {exc}\n")
    pairs = target_pairs(args.lmax)
    print(f"unordered pairs with L <= {args.lmax}: {len(pairs)}", flush=True)
    results = []
    with Pool(args.workers, initializer=init_worker, initargs=(levels,)) as pool:
        for result in pool.imap_unordered(check_pair, pairs):
            results.append(result)
            if not result["upper_host_ok"] or result["ramsey_lower_hosts"]:
                print(f"FAILURE: {result}", flush=True)
            if len(results) % 50 == 0:
                elapsed = time.perf_counter() - start
                print(f"  {len(results)}/{len(pairs)} pairs checked ({elapsed:.0f}s)", flush=True)
    results.sort(key=lambda result: (result["L"], result["f1"], result["f2"]))
    failures = sum(not result["upper_host_ok"] or result["ramsey_lower_hosts"] > 0 for result in results)
    hosts = sum(result["lower_hosts_checked"] for result in results)
    elapsed = time.perf_counter() - start
    if args.json:
        report = {
            "schema_version": 1,
            "status": "passed" if failures == 0 else "failed",
            "max_L": args.lmax,
            "workers": args.workers,
            "elapsed_seconds": round(elapsed, 3),
            "environment": {
                "python": platform.python_version(),
                "os": platform.system(),
                "architecture": platform.machine(),
                "networkx": version("networkx"),
                "pynauty": version("pynauty"),
            },
            "graph_counts": graph_counts,
            "pair_counts": dict(sorted(Counter(result["L"] for result in results).items())),
            "pairs_checked": len(results),
            "lower_hosts_checked": hosts,
            "failures": failures,
            "pairs": results,
        }
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"done: {len(results)} pairs, {hosts} lower host checks, {failures} failures, {elapsed:.0f}s")
    return int(failures > 0)


if __name__ == "__main__":
    raise SystemExit(main())
