import tempfile
import unittest
from pathlib import Path

import numpy as np
import pysam

import contexts
import gather

code = lambda s: gather.CODE[np.frombuffer(s.encode(), np.uint8)]


class Contexts(unittest.TestCase):
    def test_tandem_repeats(self):
        s = code("GATTC" + "CA" * 4 + "GGTTC" + "CAG" * 7 + "TTAC" + "A" * 20 + "CGT")
        out = contexts.tandem(s)
        self.assertEqual(set(out[5:13]), {1})
        self.assertEqual(set(out[19:38]), {4})
        self.assertEqual(out[45:62].max(), 0)               # a run of one letter is none
        self.assertEqual(out[:3].max(), 0)

    def test_variety_counts_words(self):
        rng = np.random.default_rng(1)
        s = np.concatenate([rng.integers(0, 4, 300), np.zeros(100, int), np.tile([0, 1], 80), rng.integers(0, 2, 200)]).astype(np.uint8)
        out, n = contexts.variety(s), contexts.NEAR
        for i in range(n, len(s) - n):
            window = s[i - n // 2:i + n // 2]
            self.assertAlmostEqual(out[i], len({tuple(window[k:k + 4]) for k in range(n - 3)}) / (n - 3))

    def test_repeated_sequence_and_gc(self):
        rng = np.random.default_rng(2)
        a, b = rng.integers(0, 4, 500).astype(np.uint8), rng.integers(0, 4, 300).astype(np.uint8)
        a[400:460] = b[100:160]
        a[399], a[460] = 3 - b[99], 3 - b[160]
        a[200:320] = 1
        out = contexts.contexts(dict(a=a, b=b))
        self.assertEqual(np.flatnonzero(out["b"]["repeated sequence"]).tolist(), list(range(100, 160)))
        self.assertEqual(out["a"]["GC around"][260], 7)
        self.assertEqual(out["a"]["run of one letter"][260], 8)

    def test_errors_are_counted_where_they_are(self):
        ref = code("ACGTTTTTGCATGCAAGCTA" * 10)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "map.sam"
            with pysam.AlignmentFile(str(path), "w", header=dict(SQ=[dict(SN="g", LN=200)])) as f:
                for k in range(4):
                    s = list("ACGTTTTTGCATGCAAGCTA" * 10)
                    if k < 2:
                        s[100] = "C"
                    r = pysam.AlignedSegment(f.header)
                    del s[4]                                 # one T of five is lost
                    r.query_name, r.query_sequence, r.flag, r.reference_id, r.reference_start, r.mapping_quality, r.cigartuples = f"r{k}", "".join(s), 0, 0, 0, 60, [(0, 3), (2, 1), (0, 196)]
                    r.query_qualities = pysam.qualitystring_to_array("+" * 199)
                    f.write(r)
            refs, known = dict(g=ref), dict(g=np.ones(200, bool))
            x = contexts.summary(contexts.tally(path, refs, known), contexts.contexts(refs), known)["g", "run of one letter"]
        self.assertEqual(x[3].tolist(), [0, 0, 0, 0, 4, 0, 0, 0, 0])
        self.assertEqual(x[1].sum(), 2)
        self.assertAlmostEqual(x[4].sum(), 4 * 199 * 0.1, places=2)
        self.assertEqual(x[6].sum(), 4 * 3 + 2)              # pairs of reads with an error at the same place

    def test_a_weak_spot_is_relative_to_the_whole(self):
        rng = np.random.default_rng(3)
        size = np.array([1e6, 1e6, 3e4])                 # a rare context, as one that holds most errors sets the mean itself
        unit = lambda rates: np.stack([rng.poisson(np.array(rates) * size), size], 1)
        real = np.stack([unit([1e-3, 1e-3, 1e-2]) for _ in range(8)])
        twice = contexts.interval(real, np.stack([unit([2e-3, 2e-3, 2e-2]) for _ in range(8)]))
        self.assertAlmostEqual(twice["whole"], 2, delta=0.1)
        self.assertFalse(any(contexts.weak(twice, i) for i in range(3)))
        less = contexts.interval(real, np.stack([unit([1e-3, 1e-3, 3e-3]) for _ in range(8)]))
        self.assertTrue(less["ratio"][2] < 0.7 and contexts.weak(less, 2))

    def test_runs_of_other_genomes_are_not_mixed_up(self):
        # Two runs with other error rates and other genomes. No class is special within either.
        a, b = np.array([[1000, 1e6], [10, 1e4]]), np.array([[100, 1e4], [10000, 1e6]])
        real = np.stack([a, b, a, b])
        made = np.stack([np.stack([x[:, 1] * r, x[:, 1]], 1) for x, r in zip(real, (3e-3, 1e-3, 3e-3, 1e-3))])
        np.testing.assert_allclose(contexts.interval(real, made)["ratio"], 1, rtol=1e-6)


if __name__ == "__main__":
    unittest.main()
