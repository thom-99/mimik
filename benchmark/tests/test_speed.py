import gzip
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from gather import KINDS, PORES, preset
from measure import check, genomic, measure
from speed import jobs, repeatable, show


class Speed(unittest.TestCase):
    def test_table_and_repeats(self):
        found = jobs("revio-hifi", False)
        self.assertEqual(found, jobs("revio-hifi", False))
        self.assertNotEqual([j["repeat"] for j in found], sorted(j["repeat"] for j in found))
        row = lambda t, wall, code: dict(tool="mimik", work="simulate", bases=1e6, threads=t, wall_s=wall, cpu_s=wall, peak_kib=1024, peak_growth_bytes=1e6, files=code)
        rows = [row(1, 4, "x"), row(1, 6, "x"), row(2, 2.5, "x")]
        self.assertIn("| mimik | simulate | 1 | 2 | 1 | 2.50 (2.50 to 2.50) | 0.4 | 2.50 | 2.00 | 1 | 1.0 |", show("p", rows))
        self.assertIn("the same bytes", repeatable(rows)[0])
        self.assertIn("2 different", repeatable([*rows, row(4, 1, "y")])[0])


class Measure(unittest.TestCase):
    def test_cost_and_output_of_a_program(self):
        folder = Path(self.enterContext(TemporaryDirectory()))
        cost = measure(folder, ["head", "-c", "100000", "/dev/zero"], "out", "job")
        self.assertEqual((folder / "out").stat().st_size, 100_000)
        self.assertGreater(cost["peak_kib"], 0)
        self.assertGreaterEqual(cost["retained_delta"], 100_000)

    def test_every_platform_is_mapped_in_its_own_way(self):
        for name, (_, _, paired) in KINDS.items():
            self.assertEqual(preset(name), "sr" if paired else "map-ont" if name in PORES else "map-hifi")
        self.assertEqual(preset("sequel2-hifi-20kb"), "map-hifi")

    def test_truncated_simulation_is_rejected(self):
        row = lambda counts: dict(reads=sum(counts.values()), bases=sum(n * x for n, x in counts.items()), length_counts={str(n): x for n, x in counts.items()})
        pairs, bases = dict(cycles=249, pairs=5000), dict(bases=1_000_000)
        check("art", row({249: 9998}), pairs)
        # One read may cross the total, here 7% of it.
        for good in ({10_000: 100}, {10_000: 98}, {10_205: 100}, {10_000: 97}, {30_000: 1, 10_000: 100}, {70_000: 1, 10_000: 100}):
            check("cycsim", row(good), bases)
        for bad, wanted in [({250: 10000}, pairs), ({248: 10000}, pairs), ({249: 9999, 35: 1}, pairs), ({249: 9680}, pairs), ({249: 10320}, pairs),
                            ({10_000: 96}, bases), ({10_000: 104}, bases), ({100: 9}, dict(reads=10))]:
            with self.assertRaisesRegex(ValueError, "unmatched workload: tool"):
                check("tool", row(bad), wanted)

    def test_depth_leaves_out_adapters(self):
        path = Path(self.enterContext(TemporaryDirectory())) / "m"
        insert = [0.0] * 201
        insert[0], insert[50], insert[200] = 9, 1, 1  # no fragment is empty
        with gzip.open(path, "wt") as f:
            json.dump(dict(profile=dict(insert=insert)), f)
        self.assertEqual((genomic(path, 100), genomic(path, 50)), (0.75, 1))


if __name__ == "__main__":
    unittest.main()
