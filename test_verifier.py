import contextlib
import io
import itertools
import unittest

import verify_star_forests as verifier


def all_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [edge for i, edge in enumerate(pairs) if mask & (1 << i)]


def brute_contains(n, edges, profile):
    """Independent oracle using every injective placement of target vertices."""
    target_edges, order = [], 0
    for size in profile:
        target_edges.extend((order, order + j + 1) for j in range(size))
        order += size + 1
    present = {frozenset(edge) for edge in edges}
    for image in itertools.permutations(range(n), order):
        if all(frozenset((image[x], image[y])) in present for x, y in target_edges):
            return True
    return False


def brute_avoiding_masks(n, edges, f1, f2):
    answer = set()
    for colors in itertools.product((0, 1), repeat=len(edges)):
        red = [edge for edge, color in zip(edges, colors) if color]
        blue = [edge for edge, color in zip(edges, colors) if not color]
        if not brute_contains(n, red, f1) and not brute_contains(n, blue, f2):
            answer.add(sum(color << i for i, color in enumerate(colors)))
    return answer


class TestVerifier(unittest.TestCase):
    def test_graph_counts_and_relabeling(self):
        levels = verifier.graphs_by_edges(6)
        self.assertEqual(list(map(len, levels.values())), [1, 1, 2, 5, 11, 26, 68])
        edges = [(0, 1), (0, 2), (1, 3)]
        permuted = [(3 - u, 3 - v) for u, v in edges]
        self.assertEqual(verifier.canonical_form(4, edges), verifier.canonical_form(4, permuted))

    def test_enumeration_mismatch_fails(self):
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(ValueError, "A000664"):
                verifier.verify_graph_counts({1: []})

    def test_arrow_oracle(self):
        profiles = [(1,), (2,), (3,), (1, 1)]
        for n in range(5):
            for edges in all_graphs(n):
                for f1, f2 in itertools.combinations_with_replacement(profiles, 2):
                    expected = brute_avoiding_masks(n, edges, f1, f2)
                    found = verifier.avoiding_coloring(n, edges, f1, f2, seed=3)
                    if expected:
                        self.assertIn(found, expected, (n, edges, f1, f2))
                    else:
                        self.assertIsNone(found, (n, edges, f1, f2))

    def test_matching_fallback_and_noninduced_copy(self):
        self.assertTrue(verifier.contains_star_forest(4, [(0, 1), (0, 2), (1, 3)], (1, 1)))
        self.assertTrue(verifier.contains_star_forest(3, [(0, 1), (0, 2), (1, 2)], (2,)))
        self.assertFalse(verifier.contains_star_forest(4, [(0, 1), (0, 2), (0, 3)], (1, 1)))

    def test_masks_cover_all_colorings(self):
        for m in range(9):
            for seed in range(4):
                masks = list(verifier.coloring_masks(m, seed))
                self.assertEqual(sorted(masks), list(range(1 << m)))

    def test_target_counts_and_upper_example(self):
        self.assertEqual(len(verifier.target_pairs(12)), 578)
        self.assertEqual(verifier.target_pairs(1), [(1, (1,), (1,))])
        f1, f2 = (2, 1, 1), (4, 2, 1)
        self.assertEqual(verifier.diagonal_maxima(f1, f2), [5, 4, 4, 2, 1])
        self.assertEqual(len(verifier.star_host(f1, f2)[1]), 16)


if __name__ == "__main__":
    unittest.main()
