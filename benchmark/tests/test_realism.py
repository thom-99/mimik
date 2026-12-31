"""The classifier must find what is there and must not find what is not."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import realism


class Realism(unittest.TestCase):
    def setUp(self):
        self.tool, tmp = realism, TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root, rng = Path(tmp.name), np.random.default_rng(1)
        self.ref = {"c": rng.integers(0, 4, 1_000_000).astype(np.uint8)}
        self.mask = {"c": np.ones(1_000_000, bool)}

    def reads(self, name, seed, rate=0.02, low=20, rename=str, order=1):
        """Reads whose quality falls at their errors, unless `low` equals the usual 35."""
        rng, rows = np.random.default_rng(seed), []
        for i in range(600):
            start = int(rng.integers(0, 999_000))
            seq, wrong = self.ref["c"][start:start + 200].copy(), rng.random(200) < rate
            seq[wrong] = (seq[wrong] + 1) % 4
            q = np.where(wrong, low, 35) + rng.integers(-3, 4, 200)
            rows.append(f"{rename(i)}\t{16 * (i % 2)}\tc\t{start + 1}\t60\t200M\t*\t0\t0\t{''.join('ACGT'[x] for x in seq)}\t{''.join(chr(33 + x) for x in q)}\n")
        (self.root / name).mkdir()
        (self.root / name / "map.sam").write_text("@SQ\tSN:c\tLN:1000000\n" + "".join(rows[::order]))
        return self.tool.load(self.root / name, self.ref, self.mask, False)

    def test_area_weights_pairs_and_splits_ties(self):
        score = np.array([3, 1, 2, 1, 4, 2])
        label = np.array([0, 1, 0, 0, 1, 1])
        area = self.tool.areas(score, label)
        for weights in ([1] * 6, [0, 2, 3, 1, 0, 4], [3, 0, 0, 2, 1, 0]):
            a, b = [np.repeat(score, weights)[np.repeat(label, weights) == k] for k in (0, 1)]
            diff = b[:, None] - a
            self.assertEqual(area(np.array(weights)), ((diff > 0) + 0.5 * (diff == 0)).mean())
        self.assertEqual(area(), self.tool.area(score, label))

    def test_alike_keeps_row_order_across_contigs(self):
        # Contig 7 overlaps only in the middle, 9 is a singleton, 5 and 8 are private.
        a = np.array([[7, 0, 2, 80], [5, 6, 8, 90], [7, 4, 6, 50], [9, 0, 2, 49], [7, 8, 10, 80]])
        b = np.array([[9, 0, 2, 50], [7, 3, 5, 90], [8, 0, 2, 70], [7, 6, 8, 90], [7, 5, 7, 90]])
        np.testing.assert_array_equal(self.tool.alike(a, b), [[0, 0, 1, 0, 0], [1, 0, 0, 0, 1]])
        self.assertFalse(any(k.any() for k in self.tool.alike(a, b[2:3])))

    def test_finds_differences_and_only_those(self):
        a, b = self.reads("a", 1), self.reads("b", 2)
        ask = lambda x, y, g="all", **more: self.tool.tell(x, y, [1_000_000], g, repeats=20, **more)
        same = ask(a, b)
        self.assertLess(abs(same["auc"] - 0.5), 0.07)
        self.assertGreater(ask(a, self.reads("worse", 3, rate=0.05), "alignment")["auc"], 0.8)
        # The link between quality and errors is broken, which neither shows alone.
        blind = self.reads("blind", 4, low=35)
        self.assertGreater(ask(a, blind)["auc"], 0.9)
        self.assertLess(abs(ask(a, blind, "sequence")["auc"] - 0.5), 0.07)
        self.assertLess(abs(ask(a, blind, shuffled=True)["auc"] - 0.5), 0.08)

    def test_places_without_real_reads_give_nothing_away(self):
        # The outer fifths are margins: nothing there can be judged and no real read lies there.
        self.mask["c"][:200_000] = self.mask["c"][800_000:] = False
        a, b = self.reads("a", 1), self.reads("b", 2)
        inside = (a[1][:, 1] > 220_000) & (a[1][:, 2] < 780_000)
        real = [g[inside] for g in a[0]], a[1][inside]
        self.assertLess(abs(self.tool.tell(real, b, [1_000_000], "alignment", repeats=20)["auc"] - 0.5), 0.08)
        kept = self.tool.alike(real[1], b[1])[1]
        self.assertTrue(kept.any() and (b[1][kept][:, 1] > 190_000).all() and (b[1][kept][:, 2] < 810_000).all())

    def test_names_and_order_give_nothing_away(self):
        a = self.reads("a", 1)
        renamed = self.reads("renamed", 1, rename=lambda i: f"simulated_{i}")
        found = self.tool.tell(a, renamed, [1_000_000], repeats=20)
        self.assertAlmostEqual(found["auc"], 0.5, places=6)
        for x, y in zip(a[0], self.reads("turned", 1, order=-1)[0]):
            np.testing.assert_array_equal(x, y[::-1])

    def test_folds_never_share_a_place(self):
        rng = np.random.default_rng(2)
        start = rng.integers(0, 900_000, 3000)
        places = np.stack([np.zeros(3000, int), start, start + rng.integers(100, 30_000, 3000)], 1)
        fold, across, _ = self.tool.folds(places, [1_000_000])
        spans = [places[(fold == f) & ~across] for f in range(5)]
        for f in range(5):
            for g in range(f):
                cover = np.zeros(1_000_001, int)
                for _, a, b in spans[f]:
                    cover[a:b] = 1
                self.assertEqual(sum(cover[a:b].any() for _, a, b in spans[g]), 0)


if __name__ == "__main__":
    unittest.main()
