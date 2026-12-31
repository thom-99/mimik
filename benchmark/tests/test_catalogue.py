import unittest

import pysam

from catalogue import FLANK, agrees, damage, tally


class Catalogue(unittest.TestCase):
    def test_damage_is_told_from_errors_of_the_machine(self):
        ref, head = {"c": "ACGT" * 500}, pysam.AlignmentHeader.from_dict(dict(SQ=[dict(SN="c", LN=2000)]))
        def reads(first, second):
            """Pairs on both strands. `first` and `second` say which letter of a mate, as the machine reads it, shows as which other."""
            for i in range(400):
                for mate, change in ((0x40, first), (0x80, second)):
                    r = pysam.AlignedSegment(head)
                    back = (i % 2 == 1) != (mate == 0x80)
                    seq, at = list(ref["c"][:100]), 4 * (i % 25)
                    if change:
                        a, b = (x.translate(str.maketrans("ACGT", "TGCA")) for x in change) if back else change
                        seq[at + "ACGT".index(a)] = b
                    r.query_name, r.flag, r.reference_id, r.reference_start, r.mapping_quality = str(i), 1 | mate | 0x10 * back, 0, 0, 60
                    r.cigarstring, r.query_sequence = "100M", "".join(seq)
                    r.query_qualities = pysam.qualitystring_to_array("I" * 100)
                    yield r
        self.assertAlmostEqual(damage(reads("GT", "CA"), ref), 1)  # oxidised
        self.assertAlmostEqual(damage(reads("CT", "GA"), ref), 1)  # deaminated
        self.assertAlmostEqual(damage(reads("GT", "GT"), ref), 0)  # the machine takes G for T in either mate
        self.assertAlmostEqual(damage(reads("GT", None), ref), 1)
        self.assertAlmostEqual(damage(reads("CA", "GT"), ref), 0)  # the wrong way round
        self.assertAlmostEqual(damage(reads("AG", "AG"), ref), 0)
        self.assertEqual(damage([], ref), 0)

    def test_strain_differences_need_both_strands(self):
        """A variant shows on both strands. An error that recurs on one strand stays in the data."""
        seq = "ACGTTGCAAC" * 10

        def read(start, bases, reverse, cigar=None):
            r = pysam.AlignedSegment()
            r.query_sequence, r.reference_start, r.mapping_quality = bases, start, 60
            r.flag, r.cigartuples = 16 * reverse, cigar or [(0, len(bases))]
            return r

        change = lambda p: seq[:p] + ("A" if seq[p] != "A" else "C") + seq[p + 1:]
        plain = [read(0, seq, k % 2) for k in range(12)]
        one = [read(0, change(30), 0) for _ in range(6)]
        two = [read(0, change(60), k % 2) for k in range(6)]
        gone = [read(0, seq[:80] + seq[81:], k % 2, [(0, 80), (2, 1), (0, 19)]) for k in range(6)]
        more = [read(0, seq[:10] + "A" + seq[10:], k % 2, [(0, 10), (1, 1), (0, 90)]) for k in range(12)]
        bad = lambda reads: {i for i, x in enumerate(agrees(tally(reads, len(seq)), seq)) if not x}
        around = lambda p: set(range(p - FLANK, p + FLANK + 1))
        self.assertEqual(bad(plain + one), set())
        self.assertEqual(bad(plain[:6] + two), around(60))
        self.assertEqual(bad(plain[:6] + gone), around(80))
        self.assertEqual(bad(plain[:6] + more), around(9))
        self.assertEqual(len(bad(plain[:8])), len(seq))
        # A donor with two haplotypes: a fifth of the reads on each strand is enough.
        fifth = plain[:8] + [read(0, change(60), k) for k in range(2)]
        self.assertEqual(bad(fifth), set())
        self.assertEqual({i for i, x in enumerate(agrees(tally(fifth, len(seq)), seq, 0.2, 5)) if not x}, around(60))


if __name__ == "__main__":
    unittest.main()
