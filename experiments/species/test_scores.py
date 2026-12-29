"""Unit checks for the outer and inner query formats and matched aggregation."""
import unittest
import numpy as np
import score


class ScoreTest(unittest.TestCase):
    def test_degree_matched_ranks_and_shortlist_ties(self):
        m = np.array([[1, 2, 3, 0], [1, 3, 2, 2]], dtype=np.uint32)
        q = np.zeros((2, 132, 2), dtype=np.uint32)
        a = np.zeros((2, 132), dtype=np.float32)
        a[1, 1:5] = 1
        a[1, 7:100] = -1
        a[1, 100] = -1
        a[1, 102:] = 1  # Padding is never scored.
        r = score.rank(m, q, logits=a)[:, 0, :]
        self.assertTrue(np.isnan(r[0, 0]))
        np.testing.assert_allclose(r[0, 1:], [0.5, 0.05])
        np.testing.assert_allclose(r[1], [0.75, 94 / 99, 1 / 3])

    def test_inner_distances(self):
        m = np.array([[5, 0, 1, 3]], dtype=np.uint32)
        q = np.zeros((1, 33, 2), dtype=np.uint32)
        q[0, :4, 1] = [1, 2, 3, 4]
        points = np.zeros((3, 5, 3))
        points[:, :, 0] = [0, 2, 1, -2, 3]
        self.assertEqual(score.rank(m, q, xyz=points)[0, 0, 0], 0.5)

    def test_papers_equal_after_pairs_and_directions(self):
        m = np.array(
            [
                [2, 1, 2, 1],
                [2, 2, 1, 0],
                [2, 1, 3, 1],
                [2, 3, 1, 1],
                [7, 8, 9, 1],
                [7, 9, 8, 1],
            ],
            dtype=np.uint32,
        )
        raw = np.array([1.0, np.nan, 0.0, 1.0, 0.0, 0.0])[:, None]
        pubs, scores = score.macro(m, raw, m[:, 3] > 0)
        np.testing.assert_array_equal(pubs, [2, 7])
        np.testing.assert_allclose(scores[:, 0], [0.75, 0])
        self.assertEqual(scores.mean(), 0.375)

    def test_paired_bootstrap_matches_direct_sampling(self):
        n = 17
        mat = np.random.default_rng(8).random((n, len(score.MODELS)))
        indices = np.random.default_rng(20061227).integers(n, size=(score.NBOOT, n))
        means = mat[indices].mean(axis=1)
        gaps = means[:, [score.MODELS.index("Mobile")]] - means
        for distribution, bounds in zip([means, gaps], score.bootstrap(mat)):
            np.testing.assert_allclose(
                bounds, np.percentile(distribution, [2.5, 97.5], axis=0), atol=1e-14
            )


if __name__ == "__main__":
    unittest.main()
