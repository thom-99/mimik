import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from metrics import alignments, reads


def gaps_calibration(a, b):
    from score import calibration
    return calibration(a, b, support=100)


class Controls(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def score(self, *rows, ref="AAACGT", junctions=()):
        path = self.root / "control.sam"
        with path.open("w") as out:
            print(f"@SQ\tSN:chr\tLN:{len(ref)}", file=out)
            for i, (start, cigar, seq, qual, flag) in enumerate(rows):
                print(i, flag, "chr", start, 60, cigar, "*", 0, 0, seq, qual, sep="\t", file=out)
        return alignments(path, {"chr": ref}, junctions)

    def test_perfect_reverse(self):
        result = self.score((2, "5M", "AACGT", "*", 16))
        self.assertEqual(result["identity"], 1)
        self.assertEqual(result["counts"]["reverse"], 1)

    def test_shuffle_quality(self):
        a, b = [self.score((1, "6M", "AAACGA", q, 0))["quality"] for q in ("IIIII!", "!IIIII")]
        self.assertEqual(a[40], (0, 5))
        self.assertEqual(b[40], (1, 5))
        self.assertEqual(a[0], (1, 1))
        self.assertEqual(b[0], (0, 1))

    def test_context_and_recurrence(self):
        inside = (1, "6M", "ATACGT", "*", 0)
        outside = (1, "6M", "AAACGA", "*", 0)
        a, b = self.score(inside, inside), self.score(inside, outside)
        self.assertEqual(a["identity"], b["identity"])
        self.assertEqual((a["recurrent"], b["recurrent"]), (1, 0))
        self.assertEqual((a["counts"]["run_sub"], b["counts"]["run_sub"]), (2, 1))

    def test_gc_bias(self):
        ref = "AT" * 50 + "GC" * 50
        low, high = (1, "2M", "AT", "*", 0), (101, "2M", "GC", "*", 0)
        self.assertEqual(self.score(low, high, ref=ref)["gc_depth"], {0: 0.02, 100: 0.02})
        self.assertEqual(self.score(high, high, ref=ref)["gc_depth"], {0: 0, 100: 0.04})

    def test_junction_shift(self):
        for start, label in [(1, "known_skip"), (2, "other_skip")]:
            result = self.score(
                (start, "2M2N1M", "AAA", "*", 0), ref="AAAAAA", junctions={("chr", 2, 4)}
            )
            self.assertEqual(result["counts"][label], 1)
            self.assertEqual(result["identity"], 1)

    def test_indels_clipping_and_weighting(self):
        result = self.score((1, "1S2M1I1D2M", "GAATCG", "*", 0), (1, "1M", "A", "*", 0))
        self.assertEqual(result["identity"], 5 / 7)
        self.assertAlmostEqual(result["mean_identity"], (4 / 6 + 1) / 2)
        self.assertEqual(result["counts"]["soft_clip"], 1)

    def test_pairs_and_n50(self):
        paths = [self.root / str(i) for i in (1, 2)]
        for ids, error in [("ab", None), ("a", "missing"), ("ba", "mismatch"), ("aa", "duplicate")]:
            for mate, path in enumerate(paths, 1):
                names = "ab" if mate == 1 and ids != "aa" else ids
                path.write_text(
                    "".join(f">{n}/{mate}\n{'A' * (1 + i)}\n" for i, n in enumerate(names))
                )
            if error:
                with self.assertRaisesRegex(ValueError, error):
                    reads(paths)
            else:
                result = reads(paths)
                self.assertEqual((result["reads"], result["bases"], result["n50"]), (4, 6, 2))

    def test_runs_and_repeat_units(self):
        score = self.score((1, "2M1D2M", "CAAG", "*", 0), ref="CAAAG")
        self.assertEqual(score["details"]["runs"], {"A/3/2": 1})
        self.assertEqual(score["details"]["balanced_run_error"], 1)
        score = self.score((1, "3M2I5M", "GACACACACT", "*", 0), ref="GACACACT")
        self.assertEqual(score["details"]["runs"]["AC/3/4"], 1)
        self.assertEqual(score["details"]["indels"]["I2"], 1)

    def test_opportunities_and_clustering(self):
        score = self.score((1, "6M", "ATACGA", "*", 0))
        data = score["details"]
        self.assertEqual(data["spectrum"]["AT"], 1)
        self.assertEqual(data["spectrum"]["AA"], 2)
        self.assertEqual(data["spacing"][4], 1)
        self.assertEqual(data["clustered"], 1)
        self.assertEqual(data["depth"][100]["mean"], 1)

    def test_quality_cycles(self):
        path = self.root / "reads.fq"
        path.write_text("@test\nTACG\n+\n!#$%\n")
        result = reads([path])
        self.assertEqual(result["cycles"]["1/3"], [3, 1])
        self.assertAlmostEqual(result["neighbour_r"], 3 / (28 / 3) ** 0.5, places=5)

    def test_leakage(self):
        from acquire import validate

        for key in ["url", "sha256", "group", "library", "sample", "study"]:
            with self.assertRaisesRegex(ValueError, "crosses partitions"):
                validate(dict(training=[{key: "x"}], development=[], final=[{key: "x"}]))

    def test_sv_one_to_one(self):
        from sv import compare

        score = compare([(100, -100, 1), (102, -100, 2)], [(101, -99), (100, 100), (100, -50)])
        self.assertEqual((score["tp"], score["fp"], score["fn"]), (1, 2, 1))
        self.assertIsNone(compare([], [])["precision"])

    def test_candidate_with_known_placement(self):
        import pysam
        from run import fixtures, measure

        reference, _ = fixtures(self.root)
        forward = reference["chr"][100:250]
        reverse = forward.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        (self.root / "candidate.fa").write_text(f">plus\n{forward}\n>minus\n{reverse}\n")
        measure(
            self.root,
            ["minimap2", "-ax", "sr", "-t", "1", "ref.fa", "candidate.fa"],
            "map.sam",
            "map",
        )
        result = alignments(self.root / "map.sam", reference)
        self.assertEqual(result["identity"], 1)
        with pysam.AlignmentFile(str(self.root / "map.sam")) as stream:
            self.assertEqual(
                [(r.reference_start, r.is_reverse) for r in stream], [(100, False), (100, True)]
            )

    def test_sealed_sources_unreachable(self):
        from unittest.mock import patch

        import acquire

        registry = dict(training=[], development=[], final=[dict(url="private", group="sealed")])
        with (
            patch.object(acquire, "DATA", self.root),
            patch.object(acquire.json, "loads", return_value=registry),
            patch.object(acquire.subprocess, "run") as process,
        ):
            self.assertEqual(acquire.acquire(True), [])
            process.assert_not_called()

    def test_short_insert_and_adapter(self):
        sam = self.root / "short.sam"
        reference = "AGATCGGAAGAGC"
        sam.write_text(
            "@SQ\tSN:chr\tLN:13\n"
            + "".join(
                f"p\t{flag}\tchr\t1\t60\t13M2S\t=\t1\t{n}\t{reference}AA\t*\n"
                for flag, n in [(99, 13), (147, -13)]
            )
        )
        result = alignments(sam, {"chr": reference})
        self.assertEqual(result["details"]["flags"]["short_insert"], 1)
        self.assertEqual(result["details"]["flags"]["overlap"], 1)
        self.assertEqual(result["counts"]["soft_clip"], 4)
        fq = self.root / "read.fa"
        fq.write_text(f">r\n{reference}AA\n")
        self.assertEqual(reads([fq])["adapter_hits"], 1)
        # Tagmented libraries were previously reported as adapter free.
        fq.write_text(">r\nACGTCTGTCTCTTATACA\n>s\nACGT\n")
        row = reads([fq])
        self.assertEqual((row["adapter_hits"], row["adapter_kits"]), (1, {"truseq": 0, "nextera": 1}))

    def test_origin_and_short_contig(self):
        # One origin-spanning read represented as two SAM alignments.
        sam = self.root / "circle.sam"
        sam.write_text(
            "@SQ\tSN:c\tLN:6\n@SQ\tSN:s\tLN:1\n"
            "r\t0\tc\t5\t60\t2M2S\t*\t0\t0\tTTAC\t*\tSA:Z:c,1,+,2S2M,60,0;\n"
            "r\t2048\tc\t1\t60\t2S2M\t*\t0\t0\tTTAC\t*\n"
            "q\t0\ts\t1\t60\t1M\t*\t0\t0\tG\t*\n"
        )
        result = alignments(sam, {"c": "ACGGTT", "s": "G"})
        self.assertEqual(result["counts"]["aligned"], 3)
        self.assertEqual(result["counts"]["secondary_or_supplementary"], 1)
        self.assertEqual(result["details"]["flags"]["split_alignment"], 1)

    def test_multi_junction(self):
        score = self.score(
            (1, "1M2N1M2N1M", "ACG", "*", 0),
            ref="ATTCTTG",
            junctions={("chr", 1, 3), ("chr", 4, 6)},
        )
        self.assertEqual(score["counts"]["known_skip"], 2)
        self.assertEqual(score["identity"], 1)

    def test_swapped_mate_files(self):
        paths = [self.root / str(i) for i in (2, 1)]
        for path in paths:
            path.write_text(f">pair/{path.name}\nACGT\n")
        with self.assertRaisesRegex(ValueError, "mate order mismatch"):
            reads(paths)

    def test_missing_final(self):
        from acquire import validate

        with self.assertRaisesRegex(ValueError, "sealed partition"):
            validate(dict(training=[], development=[], final=[]))

    def test_matching_does_not_consume_only_partner(self):
        from sv import compare
        truth = [(100, 100, "1"), (170, 100, "1")]
        calls = [(110, 100), (25, 100)]
        for order in [truth, truth[::-1]]:
            self.assertEqual(compare(order,calls)["tp"],2)
            self.assertEqual(compare(order,calls,50)["tp"],1)

    def test_confidence_mask_and_orientation(self):
        from metrics import mask_region
        ref="AACCGGTT"
        mask=mask_region(ref,100,[(101,107)],[(103,"CG")],flank=1)
        self.assertEqual(list(mask),[0,1,3,2,2,3,1,0])
        with self.assertRaisesRegex(ValueError,"REF mismatch"):
            mask_region(ref,100,[(100,108)],[(101,"G")])
        self.score((1,"8M2H","ATCAGGTA","I"*8,144),ref=ref)
        row=alignments(self.root/"control.sam",{"chr":ref},mask={"chr":mask})
        self.assertEqual(row["masked"]["categories"],
                         {"outside":[1,2],"variant":[1,2],"flank":[0,2],"clean":[1,2]})
        self.assertEqual(row["masked"]["quality"][40],[1,2])
        self.assertEqual(row["cycle_errors"]["2/3"],[1,1])
        self.assertEqual(row["cycle_errors"]["2/9"],[1,1])
        self.assertEqual(row["details"]["joint_identity"]["3/40"],[1,5/8])
        self.assertEqual(row["details"]["substitution_rates"]["AT"],[1,2])
        self.assertEqual(row["counts"]["perfect_full"],0)

    def test_same_fragment_is_not_independent(self):
        path=self.root/"pair.sam"
        path.write_text("@SQ\tSN:chr\tLN:3\n"+"".join(
            f"p\t{flag}\tchr\t1\t60\t3M\t=\t1\t{n}\tAAC\tIII\n"
            for flag,n in [(99,3),(147,-3)]))
        row=alignments(path,{"chr":"AAA"})
        self.assertEqual(row["counts"]["sub"],2)
        self.assertEqual(row["recurrent"],0)

    def test_directions_and_clipped_perfect(self):
        score=self.score((1,"1S5M","TCAAAG","*" ,0),(1,"1M1I4M","CAAAAG","*",0),
                         (1,"2M1D2M","CAAG","*",0),(1,"5M","CACAG","*",0),ref="CAAAG")
        self.assertEqual(score["details"]["run_direction"],
                         {f"A/3/{k}":1 for k in ("over","under","interrupted","exact")})
        self.assertEqual(score["counts"]["perfect_full"],0)
        self.assertEqual(score["details"]["flags"]["near_perfect_aligned"],1)
        self.assertEqual(score["details"]["run_error"],0.75)

    def test_layout_collinearity(self):
        from downstream import layout
        a="u 2500 0 1200 + chr 3000 100 1300 1080 1200 60"
        b="u 2500 1200 2400 + chr 3000 1100 2300 1200 1200 60"
        x=layout([a,b,b+" tp:A:S"],3000)
        self.assertEqual(x["reference_span_fraction"],2200/3000)
        self.assertEqual(x["aligned_identity"],0.95)
        self.assertEqual(x["order_conflicts"],[])
        self.assertEqual(layout([a,b.replace("+","-")],3000)["order_conflicts"],["u"])
        self.assertEqual(layout([],3000)["aligned_identity"],None)

    def test_structural_variant_is_not_sequencing_error(self):
        import pickle
        ref = "ACGT" * 30
        for cigar, seq, large in [("30M60D30M", ref[:30] + ref[90:], 60), ("30M49D41M", ref[:30] + ref[79:], 0),
                                  ("30M50I30M", ref[:30] + "A" * 50 + ref[30:60], 50)]:
            row = self.score((1, cigar, seq, "*", 0), ref=ref)
            self.assertEqual(row["counts"]["large_indel"], large)
            self.assertEqual(row["small_event_identity"] == 1, large > 0)
            self.assertLess(row["identity"], 1)
            pickle.dumps(row)  # workers return complete rows
        path = self.root / "p.fq"
        path.write_text("@r\nAC\n+\nII\n")
        pickle.dumps(reads([path]))

    def test_repeated_archive_records(self):
        import json
        from development import extract
        def write(second):
            rows = [("p", 99, "ACGT"), ("p", 99, second), ("p", 147, "GGTT"), ("p", 147, "GGTT")]
            path = self.root / "dup.sam"
            path.write_text("@SQ\tSN:c\tLN:9\n" + "".join(
                f"{n}\t{f}\tc\t1\t60\t4M\t=\t1\t4\t{q}\tIIII\n" for n, f, q in rows))
            return path
        extract(write("ACGT"), self.root, True)
        self.assertEqual((self.root / "g0-0.fq").read_text(), "@p\nACGT\n+\nIIII\n")
        counts = json.loads((self.root / "source.json").read_text())
        self.assertEqual((counts["repeated_record"], counts["orphan"]), (2, 0))
        with self.assertRaisesRegex(ValueError, "conflicting"):
            extract(write("ACGA"), self.root, True)

    def test_truncated_simulation_is_rejected(self):
        from workload import check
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

    def test_scorer_refuses_unequal_amounts_before_mapping(self):
        from development import evaluate
        fq = lambda n, size: "".join(f"@r{i}\n{'A' * size}\n+\n{'I' * size}\n" for i in range(n))
        for name in ("a.fq", "b.fq"):
            (self.root / name).write_text(fq(20, 50))
        for wanted in (dict(cycles=49, pairs=20), dict(cycles=50, pairs=30)):
            with self.assertRaisesRegex(ValueError, "unmatched"):
                evaluate(self.root, ["a.fq", "b.fq"], "sr", {"chr": "A" * 500}, (), wanted=wanted)
        self.assertFalse((self.root / "map.sam").exists() or (self.root / "metrics.json").exists())
        # Whoever scores must say what was asked for.
        with self.assertRaises(TypeError):
            evaluate(self.root, ["a.fq", "b.fq"], "sr", {"chr": "A" * 500}, ())

    def test_panel_with_unequal_competitors_is_refused(self):
        import json
        from score import baselines
        info = dict(preset="sr", cycles=250, pairs=100, real=["run"], baselines=["art-1", "art-2"])
        for name, size in (("run", 250), ("art-1", 250), ("art-2", 249)):
            (self.root / name).mkdir()
            (self.root / name / "metrics.json").write_text(json.dumps(dict(reads=200, bases=200 * size, length_counts={str(size): 200})))
        with self.assertRaisesRegex(ValueError, "art-2 has reads of 249 bases instead of 250"):
            baselines(self.root, info)
        self.assertEqual(len(baselines(self.root, dict(info, baselines=["art-1"]))["art"]), 1)

    def test_depth_leaves_out_adapters(self):
        import gzip
        import json
        from workload import genomic
        insert = [0.0] * 201
        insert[0], insert[50], insert[200] = 9, 1, 1  # no fragment is empty
        with gzip.open(self.root / "m", "wt") as f:
            json.dump(dict(profile=dict(insert=insert)), f)
        self.assertEqual((genomic(self.root / "m", 100), genomic(self.root / "m", 50)), (0.75, 1))

    def scored(self, sam, ref, mask=None, qualities=None):
        """A complete row as the scoring command stores it."""
        import json
        path, fq = self.root / "s.sam", self.root / "s.fq"
        path.write_text(f"@SQ\tSN:chr\tLN:{len(ref)}\n" + "".join(
            f"r{i}\t0\tchr\t{p}\t60\t{c}\t*\t0\t0\t{q}\t{u}\n" for i, (p, c, q, u) in enumerate(sam)))
        fq.write_text("".join(f"@r{i}\n{q}\n+\n{u}\n" for i, (_, _, q, u) in enumerate(sam)))
        row = dict(**reads([fq]), **alignments(path, {"chr": ref}, mask=mask))
        return json.loads(json.dumps(row))

    def test_scorecard_detects_hidden_failures(self):
        import random
        from score import gaps, scalars, show, table
        rng = random.Random(5)
        ref = "".join(rng.choices("ACGT", k=400)) + "GAAAAAAAAAAC" + "".join(rng.choices("ACGT", k=400))
        swap = dict(zip("ACGT", "CGTA"))

        def sample(positions, low):
            rows = []
            for i in range(40):
                q, u = list(ref[i:i + 300]), ["I"] * 300
                for p in positions(i):
                    q[p] = swap[q[p]]
                for p in low(i):
                    u[p] = "+"
                rows.append((i + 1, "300M", "".join(q), "".join(u)))
            return self.scored(rows, ref)

        spread = lambda i: [(37 * i + 60 * k) % 300 for k in range(5)]
        honest = sample(spread, spread)
        same = gaps(honest, honest)
        self.assertTrue(all(v in (0, None) for v in same.values()), same)
        # Equal identity and equal quality histogram, but qualities no longer mark the errors.
        shuffled = sample(spread, lambda i: [(p + 11) % 300 for p in spread(i)])
        g = gaps(honest, shuffled)
        self.assertEqual((g["identity %"], g["quality distance (Phred)"]), (0, 0))
        self.assertGreater(gaps_calibration(honest, shuffled), 1)
        # Equal identity with errors packed together.
        packed = sample(lambda i: [100 + 2 * k for k in range(5)], spread)
        g = gaps(honest, packed)
        self.assertLess(g["identity %"], 1e-9)
        self.assertGreater(g["clustered errors %"], 90)
        self.assertGreater(g["sequence context (log2)"], 0)
        rows = table([honest, honest], {"bad": [packed], "good": [honest]})
        flag = {r["endpoint"]: r["tools"] for r in rows}["clustered errors %"]
        self.assertEqual((flag["bad"]["close"], flag["good"]["close"]), (False, True))
        self.assertIn("Crashed and not scored: x-1.", show(rows, dict(profile="p", failed=["x-1"])))

    def test_scorecard_masks_real_indels_and_long_runs(self):
        from score import runs, scalars
        ref = "ACGTGCAT" + "A" * 10 + "CGTACGTTGCA"
        n = len(ref)
        keep = {"chr": bytearray([1] * n)}
        variant = {"chr": bytearray([1] * 8 + [2] * 10 + [1] * 11)}
        read = (1, "8M1D20M", ref[:8] + ref[9:], "I" * (n - 1))
        for mask, deleted in [(keep, 1), (variant, 0)]:
            row = self.scored([read], ref, mask)
            self.assertEqual(sum(row["masked"]["indels"].values()), deleted)
            self.assertEqual(row["masked"]["errors_per_read"], {str(deleted): 1})
            self.assertEqual(scalars(row)["deleted bases /Mb"] > 0, deleted > 0)
            self.assertEqual(runs(row)[9, 99], [deleted, deleted])

    def test_spot_strata(self):
        from acquire import starts
        self.assertEqual(starts(7613970, 16)[:2], [237936, 713809])
        self.assertEqual(starts(100, 4), [12, 37, 62, 87])

    def test_frozen_sources(self):
        import json,hashlib
        from acquire import REGISTRY, validate
        manifest=json.loads(REGISTRY.read_text())
        validate(manifest)
        self.assertEqual(hashlib.sha256(json.dumps(manifest["final"],sort_keys=True).encode()).hexdigest(),
                         "18f52be89cddb7b40da6ae4326eb6191a5bbd48969be3e44010dbb1587d01519")
        for a,b in [(dict(url="https://host/file"),dict(fastq_ftp="host/a;host/file")),
                    (dict(sample="A"),dict(sample_accession="A")),
                    (dict(source_md5="A"),dict(fastq_md5="B;A"))]:
            with self.assertRaisesRegex(ValueError,"crosses partitions"):
                validate(dict(training=[],development=[a],final=[b]))


class LimitTest(unittest.TestCase):
    def test_reads_memory_pressure(self):
        from limit import stalled
        self.assertEqual(stalled("some avg10=77.50 avg60=1.00 avg300=0.10 total=9\nfull avg10=60.00 avg60=0 avg300=0 total=1\n"), 77.5)


class PoolsTest(unittest.TestCase):
    def test_barcodes_are_cut_at_both_ends(self):
        from pools import uncoded
        code, back, seq = "TGCGACGTGCGAGTAT", "ATACTCGCACGTCGCA", "GGATTACAGGCTTAACCGGTTTACCAGATTACAGCCA"
        cut = lambda s: uncoded(f"@a\n{s}\n+\n{'I' * len(s)}\n", code).split("\n")
        for front, tail in ((code, back), (code[1:], back[:-2]), (code[:5] + code[6:], back[:7] + "G" + back[7:]), ("", "")):
            name, left, _, quality, _ = cut(front + seq + tail)
            self.assertEqual((left, len(quality)), (seq, len(seq)))


class HaploidTest(unittest.TestCase):
    def test_platform_presets(self):
        from regions import preset_of
        for profile, preset in {"novaseq-6000": "sr", "novaseq-x": "sr", "nextseq-2000": "sr", "miseq": "sr", "hiseq-2500": "sr",
                                "ont-r10-hac": "map-ont", "revio-hifi": "map-hifi"}.items():
            self.assertEqual(preset_of(profile), preset)

    def test_strain_differences_need_both_strands(self):
        """A variant shows on both strands. An error that recurs on one strand stays in the data."""
        import pysam
        from haploid import FLANK, agrees, tally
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
