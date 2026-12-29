"""Rules of learning from many runs. python -m unittest test_many"""

import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np

import many


class Pieces(unittest.TestCase):
    def test_pieces_lie_apart_in_known_places(self):
        known = {"a": np.ones(500_000, np.uint8), "b": np.ones(30_000, np.uint8), "c": np.zeros(900_000, np.uint8)}
        got = many.pieces(known, 70_000, 2, 5)
        self.assertEqual(got, many.pieces(known, 70_000, 2, 5))
        self.assertEqual([b - a for _, a, b in got], [70_000] * 2)
        self.assertTrue(all(n == "a" for n, _, _ in got) and abs(got[0][1] - got[1][1]) >= 70_000)
        # A genome in small parts gives smaller pieces.
        got = many.pieces({str(i): np.ones(40_000, np.uint8) for i in range(9)}, 70_000, 2, 5)
        self.assertTrue(100_000 <= sum(b - a for _, a, b in got) <= 175_000)
        self.assertEqual(len(set(got)), len(got))
        self.assertEqual(many.pieces({"a": np.zeros(500_000, np.uint8)}, 70_000, 2, 5), [])

    def test_only_runs_without_fault_and_of_one_kind_count(self):
        run = lambda i, **more: {**dict(run=f"R{i}", part="open", kind="whole scale", why=[], seen=dict(cycles=301)), **more}
        runs = [run(0, part="sealed"), run(1), run(7, group="fungi"), run(2, why=["cut"]), run(3, kind="other"), run(4, seen=dict(cycles=300)), run(5), dict(run="R6", part="open")]
        with mock.patch.object(many.gather, "book", return_value={"miseq": dict(runs=runs), "nextseq-2000": dict(runs=runs)}):
            self.assertEqual([r["run"] for r in many.usable("miseq", "whole scale")], ["R1", "R5"])
            self.assertEqual([r["run"] for r in many.usable("nextseq-2000", "whole scale")], ["R1", "R4", "R5"])
            learn, valid = many.parts("nextseq-2000", "whole scale")
            self.assertFalse({r["run"] for r in learn} & {r["run"] for r in valid})

    def test_a_kind_of_organism_can_be_left_out(self):
        run = lambda i, **more: dict(run=f"R{i}", part="open", kind="older", why=[], seen=dict(cycles=151), **more)
        runs = [run(1, group="fungi"), run(2, group="plants"), run(3, group="bacteria"), run(4, group="fungi")]
        with mock.patch.object(many.gather, "book", return_value={"novaseq-6000": dict(runs=runs)}), mock.patch.object(many, "train") as train:
            for without in ("fungi", "human", "only-bacteria"):
                many.varied("novaseq-6000", "older", without, "people")
        self.assertEqual([[r["run"] for r in c.args[2]] for c in train.call_args_list], [["R2", "R3"], ["R1", "R4", "R2", "R3"], ["R3"]])
        self.assertEqual([c.args[3:] for c in train.call_args_list], [("varied-fungi", "people", 2), ("varied-human", None, 3), ("varied-only-bacteria", None, 1)])


class Judging(unittest.TestCase):
    def test_a_later_draw_leaves_the_parts_of_the_first_as_they_were(self):
        row = lambda k, part="open", **more: dict(run=f"R{k}", part=part, kind="whole scale", why=[], seen=dict(cycles=k), **more)
        first = [row(1, "sealed", tested=True), row(2, "sealed"), *map(row, range(3, 9))]
        with mock.patch.object(many.gather, "book", lambda: {"ont-r10-sup": dict(runs=first)}):
            learn, valid = many.parts("ont-r10-sup", "whole scale")
        self.assertEqual(([r["run"] for r in learn], [r["run"] for r in valid]), (["R1", "R6", "R7", "R8"], ["R3", "R4", "R5"]))
        for n, more in ((20, 5), (6, 3), (1, 0)):
            late = [row(100, "sealed", lab="x"), *(row(101 + k, lab="x") for k in range(n))]
            with mock.patch.object(many.gather, "book", lambda: {"ont-r10-sup": dict(runs=first + late)}):
                a, b = many.parts("ont-r10-sup", "whole scale")
            self.assertEqual((a[:4], b[:3]), (learn, valid))
            leaf = row(200, lab="y", plastid=True)
            with mock.patch.object(many.gather, "book", lambda: {"ont-r10-sup": dict(runs=first + [leaf] + late)}):
                self.assertEqual(many.parts("ont-r10-sup", "whole scale"), (a[:1] + [leaf] + a[1:], b))
            self.assertEqual(([r["run"] for r in b[3:]], [r["run"] for r in a[4:]]), ([f"R{101 + k}" for k in range(more)], [f"R{101 + k}" for k in range(more, n)]))

    def test_only_whole_reads_of_one_length_are_compared(self):
        read = lambda n, name="r": f"@{name}\n{'ACGT' * 40}\n+\n{'I' * 160}\n".replace("ACGT" * 40, ("ACGT" * 40)[:n]).replace("I" * 160, "I" * n)
        got = many.cut([(read(151), read(151)), (read(151), read(120)), (read(150), read(151))], 145)
        self.assertEqual([[len(t.split("\n")[k]) for t in m for k in (1, 3)] for m in got], [[145] * 4] * 2)
        self.assertTrue(got[0][0].startswith("@r\nACGT") and got[0][0].endswith("I\n"))

    def test_one_number_for_one_quality(self):
        self.assertEqual(many.usual("@J!\nACGTN\n+\nIJ#!*\n"), "@J!\nACGTN\n+\nII##*\n")

    def test_clipped_ends_are_left_out(self):
        read = lambda ops, reverse: SimpleNamespace(query_sequence="ACGT" * 50, query_qualities=[30] * 200, reference_start=10, is_reverse=reverse, cigartuples=ops)
        ref, known = np.tile([0, 1, 2, 3], 100), np.ones(400, bool)
        for reverse in (False, True):
            clipped = many.realism.describe(read([(4, 4), (0, 184), (4, 12)], reverse), ref, known)[2]
            self.assertEqual([clipped[i] for i in many.CLIPS], [12, 4] if reverse else [4, 12])

    def test_distance_in_standard_deviations(self):
        rng = np.random.default_rng(1)
        a, b = rng.normal(size=(6000, 3)), rng.normal(size=(6000, 3))
        self.assertLess(abs(many.apart(a, b)), 0.12)
        b[:, 0] += 2
        self.assertAlmostEqual(many.apart(a, b), 2, delta=0.15)
        self.assertLess(many.apart(a, a + 100), 6)

    def test_interval_covers_the_truth_and_sees_runs_as_units(self):
        rng, hit, width = np.random.default_rng(2), 0, []
        for _ in range(300):
            run = rng.normal(size=10)  # what is special about a run is in all of its pairs
            table = 0.1 + run[:, None] + 0.2 * rng.normal(size=(10, 10))
            np.fill_diagonal(table, np.nan)
            middle, low, high = many.interval(table)
            hit += low < 0.1 < high
            width.append(high - low)
        self.assertTrue(0.84 <= hit / 300 <= 0.95, hit / 300)
        self.assertGreater(np.mean(width), 0.8)

    def test_no_verdict_without_enough_runs_or_a_sound_comparison(self):
        def verdicts(runs, halves):
            shown = {}
            judge = lambda profile, runs, labels: (dict(profile="miseq", runs=runs, real=1.0, halves=halves, tools={x: dict(across=1.0, extra=0.0, low=-0.1, high=0.1, verdict="as close", own=1.0, each=[1.0]) for x in labels}), None)
            with mock.patch.object(many, "parts", lambda *_: ([], [dict(run=r) for r in runs])), mock.patch.object(many, "write"), mock.patch.object(many, "judge", judge), mock.patch.object(many, "show", shown.update), mock.patch.object(many, "sha", str):
                many.test("miseq", False)
            self.assertEqual(list(shown["tools"]), ["new", "former"])
            return {m["verdict"] for m in shown["tools"].values()}
        self.assertEqual([verdicts(["A", "B", "C", "D"], 0.05), verdicts(["A", "B", "C"], 0.05), verdicts(["A", "B", "C", "D"], 0.4)], [{"as close"}, {"described only"}, {"not sound"}])
        self.assertRaisesRegex(SystemExit, "needs two", verdicts, ["A"], 0.0)

    def test_results_are_added_and_never_replaced(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d, mock.patch.object(many, "RESULTS", Path(d) / "r.json"), mock.patch.object(many.gather, "HOME", Path(d)):
            many.keep("a", dict(real=1))
            many.keep("b", dict(real=2))
            with self.assertRaises(SystemExit):
                many.keep("a", dict(real=3))
            self.assertEqual(many.json.loads(many.RESULTS.read_text()), dict(a=dict(real=1), b=dict(real=2)))

    def test_sealed_runs_are_opened_until_enough_are_of_use(self):
        rows = [dict(run=f"R{i}", part="sealed") for i in range(12)] + [dict(run="O", part="open", why=[], kind="k", seen=dict(cycles=301))]
        def opens(profile, wanted, part, which):
            use = 0
            for r in rows:
                if r["part"] == part and use < wanted:
                    r.update(why=[] if int(r["run"][1:]) % 3 else ["faulty"], kind="k", seen=dict(cycles=301 if int(r["run"][1:]) != 1 else 251))
                    use += not r["why"]
        with mock.patch.object(many.gather, "book", lambda: {"miseq": dict(runs=rows)}), mock.patch.object(many.gather, "gather", opens), mock.patch.object(many, "WANTED", 5):
            many.unseal("miseq", "k")
            self.assertEqual([r["run"] for r in many.usable("miseq", "k", "sealed")], ["R2", "R4", "R5", "R7", "R8"])
        for r in rows[:12]:
            r.pop("why", None)
        with mock.patch.object(many.gather, "book", lambda: {"miseq": dict(runs=rows)}), mock.patch.object(many.gather, "gather", lambda *_: None):
            self.assertRaisesRegex(SystemExit, "does not answer", many.unseal, "miseq", "k")

    def test_verdicts(self):
        self.assertEqual([many.verdict(-0.1, 0.2), many.verdict(0.1, 0.5), many.verdict(0.4, 0.5)], ["as close", "inconclusive", "further"])


if __name__ == "__main__":
    unittest.main()
