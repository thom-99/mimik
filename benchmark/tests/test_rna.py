import tempfile
import unittest
from pathlib import Path

import numpy as np

import rna


def fragments(folder, rng):
    """Forty transcripts whose fragments are 200 to 300 bases long and begin with G twice as often as with another letter."""
    names, lengths, rows, seqs = [f"t{i:02}" for i in range(40)], [], [], []
    for i in range(40):
        n = [1500, 3500][i % 2]
        s = rng.integers(0, 4, n)
        seqs.append("".join("ACGT"[b] for b in s))
        lengths.append(n)
        f = rng.integers(200, 301, 4000)
        a = (rng.random(4000) * (n - f + 1)).astype(int)
        keep = (s[a] == 2) | (rng.random(4000) < 0.5)
        rows += [(i, x, y, False) for x, y in zip(a[keep], f[keep])]
    (folder / "main").mkdir()
    (folder / "main/main.fa").write_text("".join(f">{n}\n{s}\n" for n, s in zip(names, seqs)))
    np.savez(folder / "main/places.npz", places=np.array(rows, np.int32), names=names, lengths=lengths)
    return {n: 1.0 for n in names}


class Habits(unittest.TestCase):
    def test_they_come_out_as_they_went_in(self):
        with tempfile.TemporaryDirectory() as d:
            h = rna.habits(Path(d), fragments(Path(d), np.random.default_rng(3)))
        first = np.reshape(h["ends"][0], (rna.AROUND, 4))
        self.assertAlmostEqual(first[rna.BEFORE, 2] / first[rna.BEFORE, [0, 1, 3]].mean(), 2, delta=0.2)
        self.assertLess(np.abs(np.delete(first, rna.BEFORE, 0) - 1).max(), 0.2)
        self.assertLess(np.abs(np.array(h["ends"][1]) - 1).max(), 0.2)
        length = np.searchsorted(np.cumsum(h["insert"]) / sum(h["insert"]), [0.05, 0.5, 0.95])
        self.assertLess(np.abs(length - [205, 250, 295]).max(), 4)
        # Nothing but chance is left.
        self.assertLess(max(map(abs, h["left"])), 0.05)
        self.assertEqual(h["along"], 0)
        kept = rna.library([h, h])
        self.assertTrue(np.allclose(kept["usual"]["places"], kept["runs"][0]["places"], atol=0.01))
        self.assertEqual(kept["usual"]["lumps"], [0, 0])

    def test_missing_ends_are_found(self):
        rng, rows = np.random.default_rng(4), []
        for i in range(80):
            a = rng.integers(0, 2801, 1200)
            # Every fifth transcript begins 600 bases later in nine of ten molecules.
            rows += [(i, x, 200, 0) for x in a[(a >= 600) | (rng.random(1200) < (1 if i % 5 else 0.1))]]
        data = type("Data", (), dict(places=np.array(rows), size=np.full(80, 3000), rng=rng))
        out = np.array(rna.borders(data))
        self.assertEqual(len(out), 80)
        self.assertGreater(np.isin(out[::5, 1], [400, 600, 900]).mean(), 0.9)
        self.assertAlmostEqual(np.median(out[::5, 2]), 0.1, delta=0.04)
        self.assertGreater((np.delete(out, np.s_[::5], 0)[:, 2] > rna.CLEAR).mean(), 0.95)
        self.assertGreater((out[:, 4] > rna.CLEAR).mean(), 0.9)
        # Learning takes the steps out of the usual course.
        course = rna.reach(rna.clear([dict(borders=out.tolist())] * 3))[2]
        self.assertAlmostEqual(course[0] / course[-1], 0.79, delta=0.05)

    def test_the_most_abundant_transcript_stands_for_its_gene(self):
        with tempfile.TemporaryDirectory() as d:
            table = Path(d) / "quant.sf"
            table.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\na|g\t9\t9\t3\t5\nb|g\t9\t9\t1\t2\nc|h\t9\t9\t0\t0\n")
            self.assertEqual(rna.main_transcripts(table), {"a|g": 0.75})


if __name__ == "__main__":
    unittest.main()
