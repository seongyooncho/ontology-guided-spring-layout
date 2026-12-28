"""Small deterministic checks for the benchmark metric and feature definitions."""

import unittest

from scorer import coordinates, metrics, neighbors, structural_features


class RankingTests(unittest.TestCase):
    def test_perfect_and_reversed_rankings(self):
        scores = dict(a=3, b=2, c=1)
        best, _ = metrics(scores, scores, {"a"})
        worst, _ = metrics(scores, scores, {"c"})
        self.assertEqual((best["auc"], best["ap"]), (1, 1))
        self.assertEqual((worst["auc"], worst["ap"]), (0, 1 / 3))

    def test_threshold_ap_and_midrank_auc(self):
        scores = dict(a=3, b=2, c=2, d=1)
        summary, ranks = metrics(scores, scores, {"a", "c"})
        self.assertEqual(ranks, dict(a=1, b=2.5, c=2.5, d=4))
        self.assertAlmostEqual(summary["ap"], (1 + 2 / 3) / 2)
        self.assertAlmostEqual(summary["auc"], 3.5 / 4)
        self.assertEqual(summary["curve"], [[0, 0], [1, 1], [3, 2], [4, 2]])

    def test_boundary_tie_is_prorated(self):
        scores = {i: 0 for i in range(40)}
        summary, ranks = metrics(scores, reversed(scores), {1, 2, 3})
        self.assertEqual(set(ranks.values()), {20.5})
        self.assertEqual(summary["k20"], 1.5)
        self.assertEqual(summary["k50"], 3)
        self.assertEqual(summary["auc"], 0.5)
        self.assertEqual(summary["ap"], 3 / 40)

    def test_excluded_pairs_do_not_contribute_to_ranks_or_hits(self):
        summary, ranks = metrics(dict(a=5, b=2, c=1), ["b", "c"], {"a", "b"})
        self.assertEqual(ranks, dict(b=1, c=2))
        self.assertEqual((summary["n"], summary["h"]), (2, 1))

    def test_unlabeled_pool_returns_only_ranks(self):
        summary, ranks = metrics(dict(a=2, b=1), ["a", "b"], set())
        self.assertIsNone(summary)
        self.assertEqual(ranks, dict(a=1, b=2))


class InputTests(unittest.TestCase):
    def test_target_edge_is_removed_from_structural_features(self):
        graph = {"p": [["a"], ["b"], ["c"], ["d"]], "e": [("a", "c"), ("b", "c")]}
        before = neighbors(graph)
        graph["e"].append(("a", "b"))
        after = neighbors(graph)
        self.assertEqual(after["d"], set())
        self.assertEqual(
            structural_features(("a", "b"), before),
            structural_features(("a", "b"), after),
        )

    def test_malformed_coordinate_rows_raise(self):
        with self.assertRaises(ValueError):
            coordinates(["a", "b"], "0 1 2 3")
        with self.assertRaises(ValueError):
            coordinates(["a"], "0 1 2 3 4 5")


if __name__ == "__main__":
    unittest.main()
