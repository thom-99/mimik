import unittest

import numpy as np

import traps


class Traps(unittest.TestCase):
    def test_places_count_molecules_on_one_strand(self):
        seq, depth, good = np.zeros(1000, int), np.full((2, 1000), 10), np.ones(1000, bool)
        good[900:] = False
        row = lambda at, strand, molecule, quality=12: (at, 2, strand, molecule, 100 + molecule, 300, quality)
        rows = [row(5, 0, m) for m in range(4)] + [row(5, 0, 99)[:4] + (100, 300, 40)]                       # 4 molecules and a copy of one
        rows += [row(7, 1, m, 24) for m in range(3)]                                                         # 3 on the other strand
        rows += [row(9, s, m) for s in (0, 1) for m in range(5)]                                             # both strands: the sample
        rows += [row(950, 0, m) for m in range(5)]                                                           # not known
        seen, due, letters, bases, quality = traps.places(np.array(rows), depth, seq, good, 0.0)
        np.testing.assert_allclose(seen, np.array([1, 1, 0, 0, 0, 0]) * 1e6 / 900)
        self.assertEqual(letters.tolist(), [0, 0, 1] + [0] * 13)                                             # A read as G
        self.assertEqual(quality.tolist(), [12] * 4)
        # Ten reads on each of two strands, of which a trap of 0.3 catches three with the chance 0.2668.
        self.assertAlmostEqual(due[0, 2] / 2e6, 0.2668, 3)
        self.assertEqual(bases.tolist(), [0.5, 0, 0, 0.5])

    def test_strengths_are_those_of_the_program(self):
        text = (traps.many.HERE.parent / "src/illumina/traps.rs").read_text()
        self.assertIn(f"[{', '.join(str(x) for x in traps.STRENGTHS)}]", text)


if __name__ == "__main__":
    unittest.main()
