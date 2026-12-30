"""Cut off, damaged, outdated or simultaneous work never passes for a result. python -m unittest test_robust"""

import json
import os
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import numpy as np
import pysam

import many
import provenance
import realism
import storage

HERE = Path(__file__).parent
LETTERS = np.array(list("ACGT"))


class Folders(unittest.TestCase):
    def setUp(self):
        room = tempfile.TemporaryDirectory()
        self.addCleanup(room.cleanup)
        self.root, self.built = Path(room.name), 0

    def build(self, new):
        self.built += 1
        (new / "out").write_text(f"result {self.built}")
        return dict(output="out")

    def make(self, **inputs):
        return provenance.make(self.root / "a", inputs, self.build)

    def test_the_same_inputs_are_built_once(self):
        self.assertEqual([self.make(seed=1), self.make(seed=1), self.make(seed=2), self.make(seed=2, more=1)], [True, False, True, True])
        # Whatever had the name stays readable.
        self.assertEqual(sorted(p.read_text() for p in self.root.glob("a@*/out")), ["result 1", "result 2"])

    def test_damage_and_an_unknown_origin_are_seen(self):
        self.make(seed=1)
        (self.root / "a/out").write_text("result")
        self.assertTrue(self.make(seed=1))
        (self.root / "a" / provenance.NOTE).unlink()
        self.assertTrue(self.make(seed=1))
        self.assertFalse(self.make(seed=1))

    def test_the_old_result_stays_until_a_new_one_is_finished(self):
        self.make(seed=1)
        def fails(new):
            (new / "out").write_text("half")
            raise OSError
        self.assertRaises(OSError, provenance.make, self.root / "a", dict(seed=2), fails)
        self.assertEqual((self.root / "a/out").read_text(), "result 1")
        self.assertFalse(self.make(seed=1))
        self.assertTrue(self.make(seed=2))

    def test_a_killed_process_leaves_neither_a_result_nor_a_lock(self):
        code = "import provenance, time, sys\ndef b(new):\n (new / 'out').write_text('half'); print('on', flush=True); time.sleep(60)\nprovenance.make(sys.argv[1], dict(seed=1), b)"
        with subprocess.Popen([sys.executable, "-c", code, str(self.root / "a")], cwd=HERE, stdout=subprocess.PIPE, text=True) as p:
            self.assertEqual(p.stdout.readline(), "on\n")
            os.kill(p.pid, signal.SIGKILL)
        self.assertFalse((self.root / "a").exists())
        self.assertTrue(self.make(seed=1))
        self.assertEqual((self.root / "a/out").read_text(), "result 1")

    def test_requests_at_the_same_time_build_once(self):
        def slow(new):
            time.sleep(0.1)
            return self.build(new)
        with ThreadPoolExecutor(6) as pool:
            got = list(pool.map(lambda _: provenance.make(self.root / "a", dict(seed=1), slow), range(6)))
        self.assertEqual((sum(got), self.built), (1, 1))

    def test_storage_is_counted_and_left_alone(self):
        (self.root / "x@20260101-000000").mkdir()
        for name, size in (("map.sam", 50), ("m_1.fq", 30), ("x@20260101-000000/map.bam", 20)):
            (self.root / name).write_bytes(b"x" * size)
        kinds, spare = storage.tally(self.root)
        self.assertEqual((sum(kinds.values()), sorted(spare.values())), (100, [20, 30, 50]))
        self.assertEqual(sum(p.is_file() for p in self.root.rglob("*")), 3)


class Comparisons(unittest.TestCase):
    def test_a_known_comparison_is_not_made_again_and_any_change_is_seen(self):
        rng = np.random.default_rng(1)
        a, b = rng.normal(size=(300, 3)).astype(np.float32), rng.normal(0.5, 1, (300, 3)).astype(np.float32)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(many, "HOME", Path(d)), mock.patch.object(many, "areas", wraps=many.areas) as fits:
            first = many.compared(a, b)
            self.assertEqual([many.compared(a, b), first], [first, many.apart(a, b)])
            self.assertEqual(fits.call_count, 2)            # one of them by `apart`
            many.compared(b, a)
            many.compared(a, b, seed=2)
            c = b.copy()
            c[7, 1] += 1e-3
            many.compared(a, c)
            self.assertEqual(fits.call_count, 5)
            kept = json.loads(next(Path(d).glob("compared/*/*.json")).read_text())
            self.assertEqual((sorted(kept), len(kept["areas"]), kept["molecules"]), (["areas", "d", "molecules", "seed"], 2, 300))


@unittest.skipUnless(many.MIMIK.exists(), "needs the built program")
class Sets(unittest.TestCase):
    """The whole way with few reads."""

    def setUp(self):
        room = tempfile.TemporaryDirectory()
        self.addCleanup(room.cleanup)
        self.home = Path(room.name)
        self.folder = self.home / "revio-hifi/R1"
        (self.folder / "real").mkdir(parents=True)
        self.bases = "".join(LETTERS[np.random.default_rng(1).integers(0, 4, 120_000)])
        (self.folder / "ref.fa").write_text(f">c\n{self.bases}\n")
        np.savez(self.folder / "known.npz", c=np.ones(120_000, np.uint8))
        for what, name, new in ((many, "HOME", self.home), (many, "MOLECULES", {True: 40, False: 20}), (many.gather, "book", lambda: {"revio-hifi": dict(runs=[dict(run="R1", length=5000, seen=dict(cycles=9000))])})):
            patch = mock.patch.object(what, name, new)
            patch.start()
            self.addCleanup(patch.stop)

    def write(self, model="revio-hifi", **more):
        many.write("revio-hifi", "R1", "x", f"data/models/{model}.mimik", **more)
        return json.loads((self.folder / "x" / provenance.NOTE).read_text())

    def see(self):
        return many.features((self.folder, "x", False))

    def test_another_seed_or_model_under_the_same_name_is_written_anew(self):
        first = self.write()
        self.assertEqual(first, self.write())
        self.assertTrue(0 < first["mapped"] <= first["reads"])
        second, third = self.write(seed=12), self.write(model="sequel2-hifi", seed=12)
        self.assertEqual(len({x["sha256"] for x in (first, second, third)}), 3)
        self.assertEqual(len(list(self.folder.glob("x@*"))), 2)
        # The same request gives the same reads again.
        self.assertEqual(self.write()["reads"], first["reads"])

    def test_a_cut_alignment_is_made_again(self):
        first, bam = self.write(), self.folder / "x/map.bam"
        whole = self.see()
        bam.write_bytes(bam.read_bytes()[:-2000])
        self.assertEqual(self.write()["mapped"], first["mapped"])
        np.testing.assert_array_equal(self.see(), whole)

    def test_features_follow_the_mask_and_survive_damage(self):
        self.write()
        first, kept = self.see(), self.folder / "x/features.npz"
        for damaged in (kept.read_bytes()[:900], b"nothing"):
            kept.write_bytes(damaged)
            np.testing.assert_array_equal(self.see(), first)
        with mock.patch.object(realism, "measure", side_effect=AssertionError):
            np.testing.assert_array_equal(self.see(), first)
        mask = np.ones(120_000, np.uint8)
        mask[::3] = 0
        np.savez(self.folder / "known.npz", c=mask)
        self.assertFalse(np.array_equal(self.see(), first))

    def test_text_and_packed_alignments_say_the_same(self):
        self.write()
        x, bam = self.see(), self.folder / "x/map.bam"
        subprocess.run(["samtools", "view", "-h", "-o", str(self.folder / "x/map.sam"), str(bam)], check=True)
        bam.unlink()
        self.assertEqual(realism.alignment(self.folder / "x").name, "map.sam")
        np.testing.assert_array_equal(self.see(), x)


if __name__ == "__main__":
    unittest.main()
