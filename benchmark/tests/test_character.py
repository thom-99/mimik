import json
import unittest

import numpy as np
import pysam

import character
from label import know, label

HEADER = pysam.AlignmentHeader.from_dict(dict(HD=dict(VN="1.6"), SQ=[dict(SN="c", LN=400)]))


def read(seq, cigar, start=0, flag=0, quality=30):
    r = pysam.AlignedSegment(HEADER)
    r.query_name, r.query_sequence, r.flag, r.reference_id, r.reference_start, r.cigarstring = "r", seq, flag, 0, start, cigar
    r.query_qualities = pysam.qualitystring_to_array(chr(33 + quality) * len(seq)) if isinstance(quality, int) else quality
    return r


class Character(unittest.TestCase):
    def test_errors_of_a_read_are_counted_once(self):
        t = "".join("ACGT"[(i * 7 + i // 4) % 4] for i in range(400))
        ref, mask = character.CODE[np.frombuffer(t.encode(), np.uint8)], np.ones(400, bool)
        # One wrong base, two extra ones, three missing and four clipped.
        r = read("GGGG" + t[:50] + ("A" if t[50] != "A" else "C") + t[51:80] + "TT" + t[80:120] + t[123:300], "4S80M2I40M3D177M")
        self.assertEqual(character.errors(r, ref, mask), (297, 1, 2, 3))
        # Places that cannot be judged hold no errors.
        mask[45:130] = False
        self.assertEqual(character.errors(r, ref, mask), (297 - 82, 0, 0, 0))

    def test_a_bend_is_found_again(self):
        usual = np.arange(1.0, 33) ** 2 * 100
        middle = 2 * (np.cumsum(usual) - usual / 2) / usual.sum() - 1
        for change in ([0.5, -0.3], [0.0, 0.0], [-1.0, 0.4]):
            np.testing.assert_allclose(character.bend(usual * np.exp(middle * change[0] + middle ** 2 * change[1]), usual), change, atol=0.02)

    def test_the_lean_of_depth_with_gc_is_found(self):
        rng = np.random.default_rng(5)
        self.assertEqual(character.leaning(np.ones(5), rng.uniform(0.3, 0.6, 5)), 0)
        # A microbe of uneven GC tells the slope, one of even GC only a part of it, wherever its GC lies.
        for spread, part in ((0.09, 0.9), (0.03, 0.5)):
            gc = rng.normal(0.7, spread, 20_000)
            self.assertAlmostEqual(character.leaning(rng.poisson(50 * np.exp(2 * (gc - 0.45))), gc), 2 * part, delta=0.15)

    def test_a_model_learns_its_runs_and_keeps_everything_else(self):
        text = '{"format":21,"mimik":"0.2.0","about":{"limits":"a [b]"},"made":{"seed":1,"lengths":[1,2,3]},"profile":{"platform":"illumina","runs":[[9]],"x":0.1}}'
        told = know(text, [[0.5, -1.0], [0.0, 2.0]])
        self.assertEqual({**json.loads(text), "runs": [[0.5, -1.0], [0.0, 2.0]]}, json.loads(told))
        self.assertEqual(json.loads(know(told, [[1.0]]))["runs"], [[1.0]])  # replaced, not added
        self.assertEqual(know(told, []), text)
        new = json.loads(label(told, dict(limits="c")))
        self.assertEqual((new["about"], new["runs"], new["profile"]), (dict(limits="c"), [[0.5, -1.0], [0.0, 2.0]], json.loads(text)["profile"]))


if __name__ == "__main__":
    unittest.main()
