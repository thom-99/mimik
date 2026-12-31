"""The parts of the final test: they must find what is there and must not find what is not."""

import gzip
import json
import unittest
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import numpy as np



class Catalogue(unittest.TestCase):
    def row(self, run, part, **more):
        return dict(dict(run=run, part=part, profile="miseq", donor="d", source="s", licence="l", flowcell=run, lab="L", library=run, seen=dict(names="M00001")), **more)

    def test_manifest_keeps_all_rules(self):
        from catalogue import FILE, PLATFORMS, check, check_draws
        book = json.loads(FILE.read_text())
        self.assertEqual(check(book["runs"]) + check_draws(book["draws"], book["runs"]), [])
        self.assertEqual({r["profile"] for r in book["runs"]}, set(PLATFORMS))
        # Flow cell HV3C3DSXX trained the NovaSeq 6000 model, so its other samples must not pass for a test.
        tied = [r["run"] for r in book["runs"] if r.get("flowcell") == "HV3C3DSXX" and r["part"] == "development"]
        self.assertEqual(len(tied), 2)
        self.assertTrue(all(r.get("dependent") for r in book["runs"] if r["run"] in tied))

    def test_ties_between_parts_are_found(self):
        from catalogue import check
        a = self.row("a", "training")
        self.assertEqual(check([a, self.row("b", "final")]), [])
        for tie in (dict(flowcell="a"), dict(library="a"), dict(same="a")):
            self.assertRegex(check([a, self.row("b", "final", **tie)])[0], "shares")
            self.assertEqual(check([a, self.row("b", "development", dependent=True, **tie)]), [])
            self.assertRegex(" ".join(check([a, self.row("b", "final", dependent=True, **tie)])), "wrongly marked")
        self.assertRegex(check([a, self.row("b", "development", dependent=True)])[0], "wrongly marked")
        # Libraries of different labs may carry the same name.
        self.assertEqual(check([a, self.row("b", "final", library="a", lab="other")]), [])

    def test_reasons_never_include_accuracy(self):
        from catalogue import check, verdict
        cases = [(dict(licence=None), "licence"), (dict(seen=dict(names="A00001")), "MiSeq"), (dict(seen=dict(names="M00001", adapter=0.7)), "adapter"),
                 (dict(seen=dict(names="M00001", pairs=10)), "only"), (dict(changed="qualities recalibrated"), "changed")]
        for more, why in cases:
            self.assertRegex(" ".join(verdict(self.row("a", "training", **more))[0]), why)
            self.assertRegex(check([self.row("a", "training", **more)])[0], "in spite of")
        self.assertEqual(verdict(self.row("a", "training", seen=dict(names="M00001", identity=0.8, q30=0.1)))[0], [])
        self.assertRegex(verdict(self.row("a", "training", profile="novaseq-6000", seen=dict(names="A00001", values=[2, 12, 24, 40])))[0][0], "quality values")
        self.assertRegex(check([self.row("a", "none")])[0], "without a reason")

    def test_damage_is_told_from_errors_of_the_machine(self):
        import pysam
        from catalogue import check, damage, verdict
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
        spoilt = dict(seen=dict(names="M00001", damage=0.6))
        self.assertRegex(verdict(self.row("a", "training", **spoilt))[0][0], "damage")
        self.assertEqual(check([self.row("a", "none", **spoilt), self.row("b", "final", **spoilt), self.row("c", "training", seen=dict(names="M00001", damage=0.2))]), [])

    def test_draws_are_random_but_repeatable(self):
        from catalogue import check_draws, order, share
        rows = [dict(run_accession=f"R{i}", study_accession=f"S{i // 3}", tax_id=("511145", "208964")[i // 3 % 2], strain="", read_count="9") for i in range(180)]
        first = order(rows, "x")
        self.assertEqual(first, order(rows[::-1], "x"))
        self.assertNotEqual(first, order(rows, "y"))
        self.assertEqual(len({r["study_accession"] for r in first}), len(first))
        # A growing archive does not change the order of what was there.
        grown = [r for r in order(rows + [dict(rows[0], run_accession="new", study_accession="new")], "x") if r["study_accession"] != "new"]
        self.assertEqual(grown, first)
        parts = share(first)
        self.assertEqual(Counter(x[3] for x in parts), dict(calibration=12, final=12, training=24))
        self.assertEqual(*(Counter(x[2] for x in parts if x[3] == p) for p in ("calibration", "final")))
        self.assertEqual(check_draws(dict(p=dict(runs=parts)), []), [])
        self.assertRegex(check_draws(dict(p=dict(runs=[["r", "S", "", "training", None, 1]]), q=dict(runs=[["t", "S", "", "other", None, 1]])), [])[0], "but the study")
        self.assertRegex(check_draws(dict(p=dict(runs=[["r", "S", "g", "final", None, 1]])), [])[0], "different genomes")
        # A drawn run that was read keeps its part.
        one = dict(p=dict(runs=[["r", "S", "g", "training", None, 1]]))
        for part, fault in (("training", 0), ("none", 0), ("validation", 1)):
            self.assertEqual(len(check_draws(one, [dict(run="r", study="S", part=part)])), fault)
        self.assertEqual(len(check_draws(one, [dict(run="other", study="S", part="training")])), 1)

    def test_one_laboratory_is_drawn_once(self):
        """Half of an earlier draw was one institute, which files each library as a study of its own."""
        from catalogue import check_draws, order
        row = lambda i, **more: dict(dict(run_accession=f"R{i}", study_accession=f"S{i}", center_name="", library_name=f"lib-{i}", first_public=f"2020-01-{i:02d}"), **more)
        self.assertEqual(len(order([row(i) for i in range(1, 9)], "x")), 8)
        for same in (dict(center_name="Some University"), dict(library_name="GZXTG"), dict(first_public="2022-06-29")):
            self.assertEqual(len(order([row(i, **same) for i in range(1, 9)], "x")), 1, same)
        self.assertEqual(len(order([row(i, center_name=f"SUB{i}", library_name="GZXTG") for i in range(1, 9)], "x")), 8)
        self.assertRegex(check_draws(dict(p=dict(runs=[["a", "S", "g", "training", "x", 1], ["b", "T", "g", "training", "x", 1]])), [])[0], "come from x")

    def test_archive_records_are_checked(self):
        from catalogue import eligible, reference
        good = dict(read_count="1000000", base_count="600000000", library_selection="RANDOM", tax_id="562", strain="K-12 substr. MG1655")
        self.assertIsNone(eligible(good, "miseq"))
        self.assertEqual(reference(good), "U00096.3")
        for change in (dict(read_count="5"), dict(base_count="100000000"), dict(library_selection="cDNA"), dict(strain="clinical"), dict(tax_id="32644;511145")):
            self.assertTrue(eligible(dict(good, **change), "miseq"), change)


class Fidelity(unittest.TestCase):
    def test_wrong_verdicts_are_rare_and_right_ones_common(self):
        from fidelity import power
        margin = power(8, 8, 1.34, family=1, repeats=800)
        self.assertLess(margin["equivalent"], 0.05)
        self.assertLess(margin["outside"], 0.12)
        self.assertGreater(power(12, 12, 0, family=8, repeats=40)["equivalent"], 0.8)
        self.assertGreater(power(12, 12, 4, family=8, repeats=40)["outside"], 0.8)
        # With few runs nothing is proven, not even for a perfect tool.
        self.assertGreater(power(4, 4, 0, family=8, repeats=60)["inconclusive"], 0.8)

    def test_runs_of_different_genomes_are_not_compared(self):
        from fidelity import power, ratio, together
        table = together([[[1.0, 3.0]], [[2.0], [4.0]]])
        self.assertEqual(np.isnan(table).tolist(), [[False, False, True], [True, True, False], [True, True, False]])
        self.assertAlmostEqual(np.exp(ratio([2.0, 2.0, 2.0], table)[0]), 6 / 7)
        # Fewer comparisons cost some power but must not let bad tools pass.
        margin = power(12, 12, 1.34, family=1, repeats=600, genomes=[5, 3, 2, 1, 1])
        self.assertLess(margin["equivalent"], 0.05)
        self.assertLess(margin["outside"], 0.13)

    def test_real_reads_chosen_by_mapping_say_nothing_on_unmapped_ones(self):
        from unittest import mock
        import fidelity
        rows = [{"unmapped %": x, "Q30 %": 90 + x} for x in (0.2, 0.1, 0.3, 0.0, 0.1, 0.2)]
        with mock.patch("score.gaps", lambda a, b: {k: abs(a[k] - b[k]) for k in a}), mock.patch("score.scalars", lambda r: r), mock.patch("score.SHAPES", ()):
            found = fidelity.measures([(rows[:2], rows[2:4], rows[4:])])
        self.assertEqual(found["unmapped %"], (None, None))
        self.assertIsNotNone(found["Q30 %"][0])
        self.assertEqual(fidelity.judge({"unmapped %": (None, None)})["unmapped %"]["verdict"], "not applicable")

    def test_borrowed_runs_give_a_description_and_never_a_verdict(self):
        from unittest import mock
        import fidelity
        book = [dict(run="c", part="calibration"), dict(run="f", part="final"), dict(run="t", part="training")]
        self.assertEqual(fidelity.split(["c", "f"], book), (["f"], ["c"], False))
        self.assertEqual(fidelity.split(["valid-x", "train-t"], book), (["valid-x"], ["train-t"], True))
        self.assertEqual(fidelity.split(["b", "a", "e", "d"], book), (["a", "d"], ["b", "e"], True))
        self.assertEqual(fidelity.split(["only"], book), (["only"], [], True))
        # Rules may leave runs of one kind only. Every step must still end, and nothing may count as a verdict.
        self.assertEqual(fidelity.split(["c"], book), (["c"], [], True))
        self.assertEqual(fidelity.split(["train-a", "train-b"], book), (["train-a"], ["train-b"], True))
        # One run of each kind has no interval, but its ratio is still told.
        found = fidelity.judge(dict(few=([3.0], [[2.0]])))["few"]
        self.assertEqual((found["verdict"], found["ratio"]), ("inconclusive", 1.5))

    def test_primary_measures_are_a_family_of_their_own(self):
        from fidelity import verdicts
        near = ([0.5] * 6, [[1.0 + 0.01 * (i + j) for j in range(6)] for i in range(6)])
        found = verdicts(dict(a=near, b=near, c=near), ["a", "missing"])
        self.assertEqual({k: (v["primary"], v["verdict"]) for k, v in found.items()}, dict(a=(True, "equivalent"), missing=(True, "not applicable"), b=(False, "equivalent"), c=(False, "equivalent")))

    def test_verdicts_of_plain_cases(self):
        from fidelity import holm, judge
        near = [[1.0 + 0.01 * (i + j) for j in range(6)] for i in range(6)]
        found = judge(dict(same=([0.5] * 6, near), far=([9.0] * 6, near), few=([1.0], [[1.0]]), none=(None, None), exact=([0.0] * 6, [[0.0] * 6] * 6), off=([1.0] * 6, [[0.0] * 6] * 6)))
        self.assertEqual({k: v["verdict"] for k, v in found.items()}, dict(same="equivalent", far="outside", few="inconclusive", none="not applicable", exact="equivalent", off="outside"))
        np.testing.assert_allclose(holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])


class Protocol(unittest.TestCase):
    def test_code_uses_the_numbers_of_the_protocol(self):
        import behaviour, custom, drawn, fidelity, haploid, hg002, realism, saturation, score
        p = json.loads(Path(fidelity.__file__).with_name("protocol.json").read_text())
        self.assertEqual((tuple(p["seeds"]),) * 2, (hg002.SEEDS, custom.SEEDS))
        self.assertEqual(tuple(p["described"]["seeds"]), drawn.OWN)
        self.assertEqual(p["amount"]["pairs"], haploid.PAIRS)
        self.assertEqual((fidelity.MARGIN, fidelity.LEVEL, fidelity.FEWEST), tuple(p["fidelity"][k] for k in ("margin", "level", "fewest")))
        self.assertEqual((realism.MARGIN, realism.LEVEL, realism.FEWEST, realism.MOST), tuple(p["realism"][k] for k in ("margin", "level", "fewest", "most")))
        self.assertEqual(behaviour.MARGIN, p["behaviour"]["margin"])
        self.assertEqual((saturation.WORTH, list(saturation.SEEDS)), (p["saturation"]["worth"], p["saturation"]["seeds"]))
        for kind, names in p["fidelity"]["primary"].items():
            self.assertEqual(len(set(names)), 8, kind)
            for n in names:
                self.assertTrue(n.startswith("homopolymer") or f'"{n}"' in Path(score.__file__).read_text(), n)

    def test_changes_after_the_freeze_are_found(self):
        import freeze
        with TemporaryDirectory() as tmp, mock.patch.object(freeze, "FILE", Path(tmp) / "freeze.json"):
            self.assertIsNone(freeze.changes())
            self.assertRaisesRegex(SystemExit, "not frozen", freeze.frozen)
            state = dict(protocol="a", models=dict(x="1"))
            with mock.patch.object(freeze, "now", lambda: state):
                freeze.FILE.write_text(json.dumps(dict(commit="c", state=state)))
                freeze.frozen()
            with mock.patch.object(freeze, "now", lambda: dict(state, models=dict(x="2"))):
                self.assertRaisesRegex(SystemExit, "models", freeze.frozen)


class Drawn(unittest.TestCase):
    def test_sealed_runs_wait_for_the_freeze(self):
        import drawn
        with mock.patch.object(drawn, "frozen", side_effect=SystemExit("sealed")), mock.patch.object(drawn.haploid, "fetch", side_effect=AssertionError("opened a sealed run")):
            self.assertRaisesRegex(SystemExit, "sealed", drawn.build, "miseq", "final")

    def test_a_rehearsal_takes_training_runs_only(self):
        from catalogue import FILE
        from drawn import chosen, named
        book = json.loads(FILE.read_text())
        for profile, d in book["draws"].items():
            part = {r[0]: r[3] for r in d["runs"]}
            seen = {r["run"]: r["part"] for r in book["runs"]} | part
            self.assertLessEqual({seen[x[0]] for runs in chosen(profile, "rehearse", book).values() for x in runs}, {"training", "development"})
            last = chosen(profile, "final", book)
            self.assertEqual({part[x[0]] for runs in last.values() for x in runs}, {"calibration", "final"})
            for genome in last:
                self.assertTrue(named(genome))


    def test_a_run_without_pairs_is_dropped_and_does_not_stop_the_test(self):
        import drawn
        with mock.patch.object(drawn.haploid, "fetch", side_effect=LookupError("no pairs")):
            seen, cell, good, harm, reads = drawn.examine("r", 1, 1, "miseq", "g", Path("x"), dict(a="ACGT"))
        why = drawn.verdict(dict(run="r", profile="miseq", donor="g", source="r", licence="public", seen=seen))[0]
        self.assertEqual((why, reads, sum(map(sum, good.values()))), (["only 0 pairs"], [], 0))

    def test_a_run_of_its_own_writes_as_many_pairs_as_asked(self):
        import drawn
        depths = lambda more, wrote: self.asked(drawn, more, wrote)
        first, plain = depths([], 8)
        self.assertEqual(first, [])  # the default mode is asked once, as before
        counted, own = depths(["--vary-run"], 8)
        self.assertEqual(counted, plain)
        self.assertAlmostEqual(own[0], plain[0] * 10 / 8, 5)

    def asked(self, drawn, more, wrote):
        """Coverage asked for when pairs are counted and when the reads of the panel are written."""
        counted, written = [], []
        depth = lambda command: float(command[command.index("--coverage") + 1])

        def count(command, **_):
            counted.append(depth(command))
            with gzip.open(command[command.index("--output") + 1] + "_R1.fastq.gz", "wt") as f:
                f.write("@r\nACGT\n+\nIIII\n" * wrote)
        with TemporaryDirectory() as d, mock.patch.object(drawn, "PANELS", Path(d)), mock.patch.object(drawn.subprocess, "run", side_effect=count), \
                mock.patch("score.candidate", side_effect=lambda root, info, name, files, command: written.append(depth(command))):
            (Path(d) / "p").mkdir()
            (Path(d) / "p/ref.fa").write_text(">a\n" + "ACGT" * 25 + "\n")
            (Path(d) / "p/panel.json").write_text(json.dumps(dict(preset="sr", cycles=4, pairs=10, real=["r"])))
            (Path(d) / "p/r").mkdir()
            (Path(d) / "p/r/metrics.json").write_text("{}")
            with gzip.open(Path(d) / "m.mimik", "wt") as f:
                json.dump(dict(profile=dict(insert=[0, 0, 0, 0, 0, 1])), f)
            drawn.simulate("p", Path(d) / "m.mimik", seeds=["11"], more=more)
        return counted, written

    def test_a_genome_with_one_kind_of_runs_is_left_out(self):
        import final
        draws = json.loads((final.HERE / "manifest.json").read_text())["draws"]["miseq"]["runs"]
        run = lambda part: next(r[0] for r in draws if r[3] == part)
        with TemporaryDirectory() as d, mock.patch.object(final, "PANELS", Path(d)):
            for name, real in (("both", [run("calibration"), run("final")]), ("one", [run("final")])):
                (Path(d) / name).mkdir()
                (Path(d) / name / "panel.json").write_text(json.dumps(dict(real=real)))
            self.assertEqual([final.complete("both"), final.complete("one")], [True, False])

    def test_files_that_arrive_together_are_all_recorded(self):
        import haploid
        with TemporaryDirectory() as d:
            home = Path(d)
            (home / "haploid.json").write_text('{"sha256": {}}')
            for i in range(12):
                (home / f"{i}.fq").write_text(str(i))
            with mock.patch.object(haploid, "HOME", home), mock.patch.object(haploid, "FILE", home / "haploid.json"):
                with ThreadPoolExecutor(6) as pool:
                    list(pool.map(haploid.lock, sorted(home.glob("*.fq"))))
                self.assertEqual(len(json.loads((home / "haploid.json").read_text())["sha256"]), 12)
                (home / "3.fq").write_text("changed")
                self.assertRaisesRegex(ValueError, "3.fq changed", haploid.lock, home / "3.fq")

    def test_the_final_test_waits_for_the_freeze_and_goes_on_where_it_stopped(self):
        import final
        with TemporaryDirectory() as d, mock.patch.object(final, "HOME", Path(d)):
            with mock.patch.object(final, "frozen", side_effect=SystemExit("sealed")), mock.patch.object(final, "step", side_effect=AssertionError("opened a sealed run")):
                self.assertRaisesRegex(SystemExit, "sealed", final.main, "final")
            done = []

            def pretend(home, name, command):
                done.append(name)
                return name, int(name.startswith("realism")), 1
            with mock.patch.object(final, "step", side_effect=pretend):
                self.assertRaisesRegex(SystemExit, "Stopped after classifier", final.main, "rehearse")
            self.assertFalse([n for n in done if n.startswith("custom")])
            home = Path(d)
            (home / "x.done").touch()
            self.assertEqual(final.step(home, "x", ["nothing.py"]), ("x", 0, 0))
        for part in ("rehearse", "final"):
            commands = [c for _, _, jobs in final.steps(part) for _, c in jobs]
            self.assertFalse([c for c in commands if "SAMN02199429" in " ".join(c)])
            self.assertTrue(all((final.HERE / c[0]).exists() for c in commands))


class Behaviour(unittest.TestCase):
    def calls(self, n, step=1):
        empty = dict(snv=[], indel=[])
        return {c: dict(found=empty, missed=dict(snv=[f"c:{i * 7919 * step % 10_000_000}" for i in range(n)], indel=[]), false=empty) for c in ("bcftools", "clair3")}

    def test_easier_and_harder_reads_are_named(self):
        from behaviour import behave
        found = behave({"real-a": self.calls(1000), "real-b": self.calls(1000, 3), "same-1": self.calls(1000, 7), "easy-1": self.calls(300, 11), "hard-1": self.calls(3000, 13)})
        kind = "bcftools missed snv"
        self.assertEqual({t: found[t][kind]["verdict"] for t in found}, dict(real="alike", same="alike", easy="easier", hard="harder"))
        self.assertEqual(found["same"]["bcftools false snv"]["why"], "too few errors")


class Saturation(unittest.TestCase):
    def test_arms_change_one_thing_at_a_time(self):
        from saturation import arms
        for n in (2, 4, 5):
            runs = [f"r{i}" for i in range(n)]
            found = arms(runs)
            self.assertEqual(len({a["name"] for a in found}), len(found))
            for a in found:
                amount = a["share"] * len(a["runs"])
                if a["question"] == "diversity":
                    self.assertAlmostEqual(amount, 1)
                    self.assertAlmostEqual(a["budget"], 1 / n)
                elif a["question"] == "volume":
                    self.assertEqual(a["runs"], runs)
                    self.assertAlmostEqual(a["budget"] * n, amount)
                else:
                    self.assertEqual((a["runs"], a["share"], a["budget"]), (runs, 1, 2))
            taken = Counter(r for a in found if a["question"] == "diversity" and a["level"] == 2 for r in a["runs"])
            self.assertLessEqual(max(taken.values()) - min(taken.values()), 1 if n != 5 else 2)

    def test_no_visible_gain_is_not_saturation(self):
        from saturation import gain, verdict
        noisy, exact = gain([1.0, 1.2, 0.8], [1.0, 0.75, 1.25]), gain([1.0, 1.001, 0.999], [1.0, 0.999, 1.001])
        self.assertEqual((verdict(*noisy[1:]), verdict(*exact[1:])), ("unclear", "saturated"))
        self.assertEqual(verdict(*gain([1.0, 1.01, 0.99], [0.8, 0.81, 0.79])[1:]), "helps")
        self.assertEqual(verdict(*gain([1.0], [0.8])[1:]), "too few trainings")


class Speed(unittest.TestCase):
    def test_table_and_repeats(self):
        from speed import jobs, repeatable, show
        found = jobs("revio-hifi", False)
        self.assertEqual(found, jobs("revio-hifi", False))
        self.assertNotEqual([j["repeat"] for j in found], sorted(j["repeat"] for j in found))
        row = lambda t, wall, code: dict(tool="mimik", work="simulate", bases=1e6, threads=t, wall_s=wall, cpu_s=wall, peak_kib=1024, peak_growth_bytes=1e6, files=code)
        rows = [row(1, 4, "x"), row(1, 6, "x"), row(2, 2.5, "x")]
        self.assertIn("| mimik | simulate | 1 | 2 | 1 | 2.50 (2.50 to 2.50) | 0.4 | 2.50 | 2.00 | 1 | 1.0 |", show("p", rows))
        self.assertIn("the same bytes", repeatable(rows)[0])
        self.assertIn("2 different", repeatable([*rows, row(4, 1, "y")])[0])


class Pieces(unittest.TestCase):
    def test_parts_of_a_run_share_no_place(self):
        from custom import pieces
        parts = pieces([("a", 300), ("b", 301), ("c", 100)])
        covered = sorted(x for p in parts.values() for x in p)
        for name, size in (("a", 300), ("b", 301), ("c", 100)):
            mine = [(a, b) for n, a, b in covered if n == name]
            self.assertEqual((mine[0][0], mine[-1][1], all(x[1] == y[0] for x, y in zip(mine, mine[1:]))), (0, size, True))
        self.assertEqual([sorted(n for n, _, _ in p) for p in parts.values()], [["a", "b", "c"]] * 3)


class Realism(unittest.TestCase):
    def setUp(self):
        import realism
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

    def test_a_tool_is_compared_with_other_real_runs(self):
        rng = np.random.default_rng(3)
        def table(extra, n=6, genome="g"):
            real = [dict(kind="real/real", features="all", a=f"{genome}c{i}", b=f"{genome}j{j}", auc=0.6 + 0.01 * rng.normal()) for i in range(n) for j in range(n)]
            return real + [dict(kind="simulated", features="all", a=f"candidate-mimik-{s}", b=f"{genome}j{j}", auc=0.6 + extra + 0.01 * rng.normal()) for s in (11, 23) for j in range(n)]
        found = [self.tool.closer([table(e, genome="g"), table(e, genome="h")], "mimik") for e in (0.0, 0.05, 0.2)]
        self.assertEqual([f["verdict"] for f in found], ["as close", "inconclusive", "further"])
        self.assertEqual(found[0]["runs"], [12, 12])
        self.assertEqual(self.tool.closer([table(0.0, 3)], "mimik")["verdict"], "inconclusive")
        alone = [r for r in table(0.0, 1) if r["kind"] == "simulated"]
        self.assertEqual((self.tool.closer([alone], "mimik")["verdict"], self.tool.closer([alone], "mimik")["real"]), ("description", None))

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
