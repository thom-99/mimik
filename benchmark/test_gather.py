"""Rules of the second draw. python -m unittest test_gather"""

import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest import mock

import numpy as np

import gather


def seen(**change):
    return {**dict(names="LH00123", values={"2": .01, "12": .02, "24": .03, "40": .94}, cycles=151, full=0.6, cut=0.01, tail=1.0, adapter=0.01, mapped=0.98, thin=0.05, differ=5.0, mixed=10.0, errors=2000, sure=200.0, damage=0.05, broken=[]), **change}


class Draw(unittest.TestCase):
    def rows(self, n):
        return [dict(run_accession=f"R{i}", study_accession=f"S{i // 2}", sample_accession=f"B{i}", scientific_name="E", center_name=f"lab {i // 6}", library_source="GENOMIC", library_selection="RANDOM",
                     read_count="1000000", base_count="300000000", first_public=f"2025-01-{1 + i // 4 % 28:02d}-{i}") for i in range(n)]

    def test_runs_are_independent_and_the_sealed_ones_unseen(self):
        with mock.patch.object(gather, "archive", return_value=self.rows(2000)), mock.patch.object(gather, "genome", side_effect=lambda s: None if s.endswith("7") else (False, 1, "GCA_1.1", 5_000_000, "ONT")), \
             mock.patch.object(gather.time, "sleep"):
            a = gather.draw("novaseq-x", {"S3"}, {"S10", "S11"})
            self.assertEqual(a["runs"], gather.draw("novaseq-x", {"S3"}, {"S10", "S11"})["runs"])
        studies = [r["study"] for r in a["runs"]]
        self.assertEqual(len(set(studies)), len(studies))
        labs = [int(r["run"][1:]) // 6 for r in a["runs"]]
        self.assertEqual(len(set(labs)), len(labs))
        self.assertNotIn("S3", studies)
        self.assertEqual(Counter(r["part"] for r in a["runs"]), dict(sealed=gather.SEALED, open=gather.OPEN))
        # The first ones are sealed, but for those of studies that somebody has looked at.
        self.assertTrue(all((r["part"] == "sealed") == (r["study"] not in ("S10", "S11")) for r in a["runs"][:gather.SEALED]))

    def test_a_small_platform_keeps_most_of_its_runs_for_learning(self):
        for n, sealed in ((180, 60), (159, 60), (150, 60), (71, 28), (4, 1), (0, 0)):
            runs = [dict(study=str(i)) for i in range(n)]
            gather.seal(runs)
            self.assertEqual([r["part"] for r in runs], ["sealed"] * sealed + ["open"] * (n - sealed))

    def test_more_runs_leave_the_first_draw_as_it_was(self):
        rows = [{**r, "url": "x/y.gz", "models": ["m"]} for r in self.rows(60)]
        first = [dict(run="R0", study="S0", date=rows[0]["first_public"], part="sealed", genome="GCA_1.1"), dict(run="R24", study="S12", date=rows[24]["first_public"], part="open", genome="GCA_2.1")]
        with mock.patch.object(gather, "archive", return_value=rows), mock.patch.object(gather, "related", return_value=(["GCA_3.1"], 4_000_000)), mock.patch.object(gather, "used", return_value={"S20"}), mock.patch.object(gather.time, "sleep"):
            entry = gather.draw_more("ont-r10-sup", dict(runs=first))
        self.assertEqual(entry["runs"][:2], first)
        new = entry["runs"][2:]
        self.assertEqual(len({int(r["run"][1:]) // 6 for r in entry["runs"]}), 2 + len(new))   # one run of each laboratory
        self.assertFalse({"S0", "S12", "S20"} & {r["study"] for r in new})
        self.assertEqual([r["part"] for r in new], ["sealed"] * (2 * len(new) // 5) + ["open"] * (len(new) - 2 * len(new) // 5))

    def test_laboratories_describe_their_basecaller_in_many_ways(self):
        for text, meant in {"Dorado v0.9.1 with the SUP model (dna_r10.4.1_e8.2_400bps_sup@v5.0.0).": ("sup", "5.0"), "R10.4.1 SUP v5.0.0": ("sup", "5.0"), "Lion_dorado0.8.0_sup5.0.0_5mCG.bam": ("sup", "5.0"),
                            "basecalled using Dorado v0.7.3 with the 'sup' (super-accurate) model version 5.0.0.": ("sup", "5.0"), "Basecalled with dorado 0.7.3 SUP": ("sup", "5.0"), "Dorado v.0.9.0 (super accurate mode)": ("sup", "5.0"),
                            "Dorado v0.9.1 in high-accuracy mode": ("hac", "5.0"), "Dorado v7.6.7 with model dna_r10.4.1_e8.2_400bps_sup@v4.3.0": ("sup", "4.3"), "Dorado 1.1.0, super accuracy": ("sup", "5.2"),
                            "dna_r10.4.1_e8.2_400bps_hac@v5.2.0": ("hac", "5.2"),
                            "SQK-RBK004 using dna_r10.4.1_e8.2_400bps_sup@v5.0.0 config file | MB11409": None, "SQK-RBK114.24, dna_r10.4.1_e8.2_400bps_sup@v5.0.0": ("sup", "5.0"),
                            "PAW78174_barcode10.dorado0.8.2.bm5.0.0.hac.sim.fastq.gz": ("hac", "5.0"), "PAS01578.dorado0.7.3.bmdna_r10.4.1_e8.2_400bps_5.0.0_sup.sim.fastq.gz": ("sup", "5.0"),
                            "x.dorado1.0.0.bm5.2.0_hac.sim.bam": ("hac", "5.2"), "x.dorado0.8.2.bm5.0.0.fast.sim.fastq.gz": None,
                            # builds inside the machine, but not other parts of its software with the same number
                            "Dorado v7.9.8 super accuracy": ("sup", "5.0"), "Dorado v7.9.8 with High-accuracy (HAC) model": ("hac", "5.0"), "Dorado 7.11.2 HAC via MinKNOW": ("hac", "5.2"), "Dorado v7.2.13 in super-high-accuracy mode": ("sup", "4.2"),
                            "basecalled with the Dorado basecall server v7.8.3 (super-accurate 400 bps model)": ("sup", "4.3"), "MinKNOW software (Oxford Nanopore Technologies; v25.05.14) with the high-accuracy model": ("hac", "5.0"),
                            "HAC, MinKNOW: 24.02.16, Bream: 7.9.8, Dorado: 7.3.11": ("hac", "4.3"), "SUP, Bream 7.9.8": None, "x_dorado_v7.4.13_sup_pass.fastq.gz": ("sup", "4.3"), "Dorado v7.1.4, HAC mode": None,
                            # an old chemistry or program, no mode, or no version leaves it open
                            "Guppy v5.016 super accuracy mode": None, "FLO-MIN106, Dorado 0.7.2 SUP": None, "Dorado 0.8.1": None, "super accurate basecalling": None, "Dorado 0.5.3 sup": None, "support by 5.0 grants": None}.items():
            self.assertEqual(gather.written(text), meant, text)

    def test_a_draw_by_descriptions_takes_one_run_of_each_laboratory(self):
        def run(k, **more):
            return dict(run=f"SRR{k}", reads="50000", bases="250000000", date=f"2025-01-{k:02}", study=f"PRJ{k}", sample=f"SAMN{k}", species="Yarrowia lipolytica", lab=f"Laboratory {k}", selection="RANDOM", text="Dorado 0.8.1 SUP", files=[None]) | more
        rows = [run(k) for k in range(1, 11)] + [run(11, lab="laboratory 1", date="2025-02-01"), run(12, lab="Laboratory 2", date="2025-02-02"), run(13, text="Dorado 0.8.1 HAC"), run(14, text="Dorado 0.8.1 SUP duplex"), run(15, species="soil metagenome"),
                                                 run(16, date="2024-01-01"), run(17, bases="60000000"), run(18, study="S1"), run(19, sample="none")]
        filed = [dict(run_accession=r, read_count="50000", base_count="250000000", first_public="2025-01-05", study_accession=s, sample_accession="none", scientific_name=n, center_name=c, library_selection="RANDOM", url=f"x/{u}.bam")
                 for r, s, n, c, u in (("ERR1", "S9", "Escherichia coli", "Laboratory 5;Lab", "y"), ("ERR2", "S8", "Vitis vinifera", "Laboratory 20", "y"), ("ERR3", "S7", "Vitis vinifera", "Laboratory 21", "duplex_y"))]
        own = lambda sample, most: None if sample in ("SAMN3", "none") else (False, 2, f"GCA_{sample}", 20_000_000, "ONT")
        with mock.patch.object(gather, "describe", return_value=rows), mock.patch.object(gather, "archive", return_value=filed), mock.patch.object(gather, "headers", return_value=filed), mock.patch.object(gather, "used", return_value={"S1"}), mock.patch.object(gather, "book", return_value={}), \
                mock.patch.object(gather, "genome", side_effect=own), mock.patch.object(gather, "related", side_effect=lambda s, most: ([], 0) if s == "Vitis vinifera" else (["GCA_9.1"], 21_000_000)), \
                mock.patch.object(gather, "plastids", return_value=["NC_1.1"]), mock.patch.object(gather.time, "sleep"):
            got = gather.draw_told("ont-r10-sup", dict(seed="x", runs=[dict(run="ERR1", study="S9", date="2025-01-05", part="open")]))
        self.assertEqual(got["runs"][0], dict(run="ERR1", study="S9", date="2025-01-05", part="open"))
        new = got["runs"][1:]
        self.assertTrue({r["run"] for r in new} <= {f"SRR{k}" for k in (*range(1, 13), 19)} - {"SRR5"} | {"ERR2"})     # laboratory 5 was drawn before
        self.assertEqual(len({r["lab"].lower() for r in new}), len(new))
        self.assertEqual(len(new), 11)
        self.assertEqual([r["part"] for r in new], ["sealed"] * 4 + ["open"] * 7)
        self.assertTrue(all(("genomes" in r) == (r["run"] in ("SRR3", "SRR19", "ERR2")) for r in new))
        self.assertEqual([(r["run"], r["genomes"], r["url"]) for r in new if r.get("plastid")], [("ERR2", ["NC_1.1"], "x/y.bam")])
        self.assertEqual([r["study"] for r in new], sorted((r["study"] for r in new), key=gather.rank))

    def test_only_reads_from_the_chloroplast_are_left(self):
        rng = np.random.default_rng(3)
        leaf, rest = ("".join("ACGT"[k] for k in rng.integers(0, 4, n)) for n in (60_000, 400_000))
        record = lambda name, s: f"@{name} more\n{s}\n+\n{'I' * len(s)}\n"
        inside = [record(f"in{k}", leaf[a:a + 3000]) for k, a in enumerate(rng.integers(0, 57_000, 250))]
        outside = [record(f"across{k}", (leaf + leaf)[a:a + 3000]) for k, a in enumerate(rng.integers(57_800, 59_200, 10))] + [record(f"out{k}", rest[a:a + 3000]) for k, a in enumerate(rng.integers(0, 390_000, 700))] + [record(f"half{k}", leaf[a:a + 1500] + rest[a:a + 1500]) for k, a in enumerate(rng.integers(0, 50_000, 50))]
        with tempfile.TemporaryDirectory() as folder:
            reads = Path(folder) / "r.fastq"
            reads.write_text("".join(outside + inside))
            self.assertEqual(gather.belonging(reads, f">leaf\n{leaf}\n", Path(folder)), round(250 / 1010, 4))
            self.assertEqual(reads.read_text(), "".join(inside))
            reads.write_text("".join(outside + inside[:190]))
            with self.assertRaises(LookupError):
                gather.belonging(reads, f">leaf\n{leaf}\n", Path(folder))

    def test_what_a_chloroplast_holds_twice_stays_known(self):
        rng, back = np.random.default_rng(5), str.maketrans("ACGT", "TGCA")
        large, twice, small = ("".join("ACGT"[k] for k in rng.integers(0, 4, n)) for n in (30_000, 12_000, 8_000))
        leaf = large + twice + small + twice.translate(back)[::-1]
        near = "".join("ACGT"["ACGT".index(c) - 1] if k % 997 == 500 else c for k, c in enumerate(leaf))
        reads = "".join(f"@r{k}\n{leaf[a:a + 3000]}\n+\n{'I' * 3000}\n" for k, a in enumerate(rng.integers(0, len(leaf) - 3000, 800)))
        for sure, unknown in ((0, False), (20, True)):
            with tempfile.TemporaryDirectory() as folder, mock.patch.object(gather, "sequence", return_value=f">leaf\n{near}\n"):
                (Path(folder) / "r.fastq").write_text(reads)
                got = "".join(gather.corrected(["x"], Path(folder), Path(folder) / "r.fastq", sure=sure).split("\n")[1:])
            self.assertEqual(got.count("N") > 10_000, unknown)
            if not unknown:
                self.assertEqual(got[1000:-1000], leaf[1000:-1000])     # the ends are hardly covered

    def test_reads_of_the_host_alone_correct_no_parasite(self):
        rng = np.random.default_rng(6)
        host, parasite = ("".join("ACGT"[k] for k in rng.integers(0, 4, 20_000)) for _ in range(2))
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(gather, "sequence", return_value=f">parasite\n{parasite}\n"):
            (Path(folder) / "r.fastq").write_text("".join(f"@r{k}\n{host[a:a + 3000]}\n+\n{'I' * 3000}\n" for k, a in enumerate(rng.integers(0, 17_000, 100))))
            with self.assertRaises(LookupError):
                gather.corrected(["x"], Path(folder), Path(folder) / "r.fastq")

    def test_a_study_is_looked_at_once_for_each_way_its_reads_were_made(self):
        def run(k, study, name): return dict(run_accession=f"E{k}", study_accession=study, instrument_model="PromethION", url=f"x/{name}.gz")
        rows = [run(k, "A", f"PAW{k}_barcode{k:02}.dorado0.8.2.bm5.0.0.{m}.sim.fastq") for k, m in enumerate(("fast", "hac", "sup") * 3)] + [run(k, "B", f"isolate{k}.fastq") for k in range(20, 25)] + [run(30, "C", "s1_hac.bam"), run(31, "C", "s1_sup.bam")]
        got = gather.further(rows, {"A": "E0", "B": "E20", "C": "E30"}, shut={"C"})
        self.assertEqual({gather.setup(r["url"])[0] for r in got}, {("dorado", "hac", "sim"), ("dorado", "sim", "sup")})     # neither fast again, nor B, nor the sealed C
        self.assertEqual(len(got), 2)

    def test_names_of_one_laboratory_count_once(self):
        def run(k, lab): return dict(run=f"SRR{k}", reads="50000", bases="250000000", date="2025-01-01", study=f"PRJ{k}", sample=f"SAMN{k}", species="Yarrowia lipolytica", lab=lab, selection="RANDOM", text="Dorado 0.8.1 HAC", files=[None])
        rows = [run(1, "Riga Stradins University"), run(2, "National Institute of Research and Innovation"), run(3, "The University of Adelaide"), dict(run(4, "Aalborg University"), study="PRJEB85558")]
        past = {"ont-r10-sup": dict(runs=[dict(run="SRR9", study="PRJ9", lab="Adelaide University", date="2026-11-04", part="sealed")])}
        with mock.patch.object(gather, "describe", return_value=rows), mock.patch.object(gather, "archive", return_value=[]), mock.patch.object(gather, "headers", return_value=[]), mock.patch.object(gather, "used", return_value=set()), \
                mock.patch.object(gather, "book", return_value=past), mock.patch.object(gather, "genome", return_value=(False, 1, "GCA_1", 20_000_000, "ONT")), mock.patch.object(gather.time, "sleep"):
            got = gather.draw_told("ont-r10-hac", dict(seed="x", runs=[], told="2026-12-29", told_studies=3, told_refused={}))
        self.assertEqual(len(got["runs"]), 2)
        self.assertEqual([r["part"] for r in got["runs"] if r["study"] == "PRJEB85558"], ["open"])       # known before the draw
        self.assertEqual(got["told_before"], [dict(told="2026-12-29", told_studies=3, told_refused={})])

    def test_the_list_of_known_basecallers_says_how_each_is_known(self):
        said = lambda k, text, **more: dict(run=f"SRR{k}", study=f"PRJ{k}", species="E", lab="L", date="2025-01-01", reads="10", bases="100", text=text, files=[None]) | more
        texts = [said(1, "Dorado 0.8.1, dna_r10.4.1_e8.2_400bps_sup@v5.0.0"), said(2, "Dorado 0.8.1 SUP"), said(3, "Dorado"), said(4, "Dorado 1.0 HAC, duplex"), said(5, "Dorado 0.8.1 SUP"), said(7, "MinKNOW 25.05.14, high accuracy"), said(8, "", files=["a.dorado0.8.2.bm5.0.0.hac.sim.fastq.gz"])]
        named = [dict(run_accession="ERR1", study_accession="PRJ5", scientific_name="E", center_name="L", first_public="2025-01-01", read_count="10", base_count="100", url="x.bam", models=[gather.KINDS["ont-r10-sup"][0]]),
                 dict(run_accession="ERR2", study_accession="PRJ6", models=[])]
        runs = [dict(run="SRR1", study="PRJ1", part="sealed"), dict(run="ERR1", study="PRJ5", part="open", why=[])]
        with tempfile.TemporaryDirectory() as folder, mock.patch.object(gather, "HOME", Path(folder)), mock.patch.object(gather, "describe", return_value=texts), mock.patch.object(gather, "book", return_value={"ont-r10-sup": dict(runs=runs)}):
            (Path(folder) / "ont.jsonl").write_text("".join(gather.json.dumps(r) + "\n" for r in named))
            got = {r["study"]: r for r in gather.listed()}
        self.assertEqual({s: (r["proof"], r["model"][-10:], r.get("state"), r.get("plain", True)) for s, r in got.items()},
                         {"PRJ1": ("told", "sup@v5.0.0", "sealed, never open", True), "PRJ2": ("inferred", "sup@v5.0.0", None, True), "PRJ4": ("inferred", "hac@v5.2.0", None, False), "PRJ5": ("named", "sup@v5.0.0", "of use", True),
                          "PRJ7": ("inferred", "hac@v5.0.0", None, True), "PRJ8": ("told", "hac@v5.0.0", None, True)})

    def test_what_is_written_about_an_experiment(self):
        text = """<EXPERIMENT_PACKAGE><EXPERIMENT><TITLE>WGS of a yeast</TITLE><DESIGN><DESIGN_DESCRIPTION>Dorado 0.8.1 SUP</DESIGN_DESCRIPTION><LIBRARY_DESCRIPTOR><LIBRARY_NAME>Y1</LIBRARY_NAME><LIBRARY_SELECTION>RANDOM</LIBRARY_SELECTION></LIBRARY_DESCRIPTOR></DESIGN></EXPERIMENT>
            <Organization><Name>Somewhere</Name></Organization><STUDY alias="PRJNA7" accession="SRP1"/><SAMPLE><SAMPLE_NAME><SCIENTIFIC_NAME>Yarrowia lipolytica</SCIENTIFIC_NAME></SAMPLE_NAME><IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMN7</EXTERNAL_ID></IDENTIFIERS></SAMPLE>
            <RUN_SET><RUN accession="SRR7" total_spots="10" total_bases="1000" published="2025-03-01 10:00:00"><SRAFiles><SRAFile filename="y1_sup.fq.gz" supertype="Original"/><SRAFile filename="SRR7" supertype="Primary ETL"/></SRAFiles></RUN></RUN_SET></EXPERIMENT_PACKAGE>"""
        self.assertEqual(list(gather.told(gather.ElementTree.fromstring(text))), [dict(run="SRR7", reads="10", bases="1000", date="2025-03-01", study="PRJNA7", sample="SAMN7", species="Yarrowia lipolytica", lab="Somewhere", selection="RANDOM",
                                                                                       text="WGS of a yeast | Dorado 0.8.1 SUP | Y1", files=["y1_sup.fq.gz"])])

    def test_the_archive_record_alone_can_rule_out_a_run(self):
        row = self.rows(1)[0]
        self.assertIsNone(gather.unfit(row, "novaseq-x"))
        for change in (dict(library_source="METAGENOMIC"), dict(library_selection="Hybrid Selection"), dict(read_count="200000"), dict(base_count="260000000"), dict(read_count="")):
            self.assertIsNotNone(gather.unfit({**row, **change}, "novaseq-x"), change)


class Rules(unittest.TestCase):
    def test_how_accurate_a_run_is_does_not_matter(self):
        self.assertEqual(gather.refuse("novaseq-x", seen()), [])
        self.assertEqual(gather.refuse("novaseq-x", seen(errors=60_000, sure=9000.0)), [])

    def test_every_fault_is_found(self):
        for change in (dict(names="A00123"), dict(values={"2": .1, "11": .1, "25": .1, "37": .7}), dict(full=0.2), dict(cut=0.3), dict(adapter=0.7), dict(mapped=0.01), dict(differ=6000.0), dict(mixed=2000.0), dict(thin=0.9)):
            for sealed in (False, True):
                self.assertEqual(len(gather.refuse("novaseq-x", seen(**change), sealed)), 1, change)
        # A test takes runs as they come.
        for change in (dict(damage=0.8), dict(broken=[[1, 67]])):
            self.assertEqual([len(gather.refuse("novaseq-x", seen(**change), sealed)) for sealed in (False, True)], [1, 0])
        self.assertEqual(gather.refuse("novaseq-x", dict(refused="holds no pairs")), ["holds no pairs"])

    def test_real_hac_reads_are_not_taken_for_a_simpler_basecaller(self):
        for profile, share, refused in (("ont-r10-hac", .02, 1), ("ont-r10-hac", .14, 0), ("ont-r10-sup", .14, 1), ("ont-r10-sup", .38, 0)):
            values = {str(q): share / 10 if q >= 40 else (1 - share) / 38 for q in range(2, 50)}
            self.assertEqual(len(gather.refuse(profile, seen(names=None, values=values, errors=20_000))), refused, (profile, share))

    def test_the_file_of_the_laboratory_tells_the_basecaller_that_the_archive_lost(self):
        values = {str(q): .001 if q >= 40 else .99 / 38 for q in range(2, 50)}
        for url, told in (({}, None), (dict(url="x.fastq.gz"), gather.KINDS["ont-r10-hac"][0])):
            with tempfile.TemporaryDirectory() as folder, mock.patch.object(gather, "HOME", Path(folder)), mock.patch.object(gather, "fetch", side_effect=[["glance"], LookupError("stop")]), \
                    mock.patch.object(gather, "names", return_value=seen(names=None, values=values)):
                got = gather.get(dict(run="ERR1", **url), "ont-r10-hac")
            self.assertEqual("refused" in got, bool(url))      # only the described one is ruled out by its first reads
            if not url:
                self.assertEqual((got["names"], len(gather.refuse("ont-r10-hac", got))), (told, 1))

    def test_a_described_basecaller_must_fit_the_reads(self):
        model, poor, fair = gather.KINDS["ont-r10-sup"][0], *({str(q): share / 10 if q >= 40 else (1 - share) / 38 for q in range(2, 50)} for share in (.05, .3))
        for names, values, refused in ((None, poor, 1), (None, fair, 0), (model, poor, 0), (model, fair, 0)):
            self.assertEqual(len(gather.refuse("ont-r10-sup", seen(names=names, values=values, errors=40_000))), refused)

    def test_the_reads_alone_can_rule_out_a_run(self):
        facts = ("names", "values", "cycles", "full", "adapter")
        alone = lambda **change: gather.refuse("novaseq-x", {k: v for k, v in seen(**change).items() if k in facts})
        self.assertEqual(alone(), [])
        self.assertEqual([len(alone(**x)) for x in (dict(names="A00123"), dict(full=0.2), dict(adapter=0.7))], [1, 1, 1])

    def test_names_of_machines(self):
        whole = {str(q): 0.025 for q in range(2, 42)}
        strange = lambda profile, name, values=whole: bool(gather.refuse(profile, seen(names=name, values=values)))
        self.assertEqual([strange("hiseq-2500", n) for n in ("D00480L", "700463F", "HCGS_SEQ", "M02248", "VH00123", "ST-E00127", "K00102")], [False] * 3 + [True] * 4)
        self.assertEqual([strange("miseq", n) for n in ("M02248", "D00480", None)], [False, True, False])
        self.assertEqual([strange("novaseq-x", n, seen()["values"]) for n in ("LH00123", "lh00123", "LL00152", "A00123")], [False] * 3 + [True])

    def test_a_sequel_made_into_a_sequel_2_counts_as_one(self):
        strange = lambda name: any("another machine" in x for x in gather.refuse("sequel2-hifi", seen(names=name)))
        self.assertEqual([strange(n) for n in ("m64011", "m64011e", "m54283U", "m54214", "m84209")], [False, False, False, True, True])

    def test_a_miseq_filed_as_hiseq_is_found(self):
        hiseq = {**{str(q): 0.01 for q in range(24, 39)}, "39": 0.35, "40": 0.5}
        miseq = {**{str(q): 0.01 for q in range(24, 37)}, "37": 0.35, "38": 0.5, "40": 0.001}
        self.assertEqual([gather.kind("hiseq-2500", hiseq), gather.kind("hiseq-2500", miseq), gather.kind("miseq", miseq)], ["whole scale", None, "whole scale"])

    def test_file_names_with_special_signs_are_asked_for_as_they_are(self):
        with mock.patch.object(gather.urllib.request, "urlopen") as ask:
            gather.part_of("ftp.sra.ebi.ac.uk/vol1/RUN-1#PBE59291#1.bam", 100)
        sent = ask.call_args[0][0]
        self.assertEqual(sent.full_url, "https://ftp.sra.ebi.ac.uk/vol1/RUN-1%23PBE59291%231.bam")
        self.assertEqual(sent.get_header("Range"), "bytes=0-99")

    def test_nanopore_reads_name_their_basecaller(self):
        import gzip
        import struct
        from pathlib import Path
        from unittest import mock
        model = gather.KINDS["ont-r10-sup"][0]
        fastq = "".join(f"@r{i}\tst:Z:2024-11-06T15:48:35.955+00:00\tRG:Z:4257bc4b_{model}_SQK-NBD114-24\nACGT\n+\nI5I5\n" for i in range(9))
        read = lambda tags: struct.pack("<iiBBHHHiiii", -1, -1, 3, 0, 4680, 0, 4, 5, -1, -1, 0) + b"r1\0" + bytes([0x12, 0x48, 0x10]) + bytes([40, 20, 40, 20, 40]) + tags
        one = read(f"RGZ4257bc4b_{model}\0".encode())
        bam = b"BAM\1" + struct.pack("<i", 4) + b"@HD\n" + struct.pack("<i", 1) + struct.pack("<i", 2) + b"c\0" + struct.pack("<i", 9) + (struct.pack("<i", len(one)) + one) * 2
        with tempfile.TemporaryDirectory() as folder:
            for data, count, seq in ((gzip.compress(fastq.encode()), 9, "ACGT"), (gzip.compress(fastq.encode()[:-9]), 8, "ACGT"), (gzip.compress(bam) , 2, "ACGTA"), (gzip.compress(bam[:-5]), 1, "ACGTA")):
                with mock.patch.object(gather, "part_of", lambda *_: data):
                    path = gather.pores(dict(run="x", url="y"), Path(folder), 100)
                self.assertEqual((path.read_text().count("\n+\n"), path.read_text().split("\n")[1]), (count, seq))
                got = gather.names(path)
                self.assertEqual((got["names"], sorted(got["values"])), (model, [20, 40]))
        # A file that ends within a chain of small ones keeps the whole ones.
        both = gzip.compress(b"one") + gzip.compress(b"two")
        self.assertEqual([gather.unpacked(both), gather.unpacked(both[:-12]), gather.unpacked(b"plain")], [b"onetwo", b"onetwo"[:len(gather.unpacked(both[:-12]))], b"plain"])
        whole = {str(q): 0.02 for q in range(1, 50)}
        self.assertEqual([len(gather.refuse("ont-r10-sup", seen(names=n, values=whole, poor=1.0))) for n in (model, model.replace("sup", "hac"), model.replace("5.0", "5.2"))], [0, 1, 1])

    def test_hifi_reads_promise_99_percent(self):
        whole = {str(q): 0.01 for q in range(94)}
        self.assertEqual([len(gather.refuse("sequel2-hifi", seen(names="m64001e", values=whole, poor=x))) for x in (0.1, 0.9)], [0, 1])

    def test_kinds_of_quality_values(self):
        kind = lambda profile, *v: gather.kind(profile, {str(x): 0.1 for x in v})
        self.assertEqual([kind("novaseq-x", 2, 12, 24, 40), kind("novaseq-x", 0, 12, 24, 40), kind("novaseq-x", 9, 24, 41), kind("novaseq-x", 2, 11, 25, 37)], ["older", "older", "newer", None])
        self.assertEqual([kind("nextseq-2000", 2, 12, 26, 34), kind("nextseq-2000", 2, 12, 24, 40)], ["older", "newer"])
        self.assertEqual([kind("miseq", *range(2, 39)), kind("miseq", 2, 11, 25, 37)], ["whole scale", None])


class Facts(unittest.TestCase):
    def test_a_failed_cycle_stands_out_and_a_slow_decline_does_not(self):
        quality, wrong = np.linspace(38, 25, 100), np.linspace(0.001, 0.03, 100)
        self.assertEqual(gather.broken(quality, wrong), [])
        low, bad = quality.copy(), wrong.copy()
        low[40], bad[70] = 12, 0.3
        self.assertEqual(gather.broken(low, bad), [40, 70])

    def test_what_reads_tell_by_themselves(self):
        from pathlib import Path
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "a.fastq"
            read = lambda name, n, q: f"@{name}\n{'ACGT' * 50}\n+\n{chr(33 + q) * 200}\n".replace("ACGT" * 50, ("ACGT" * 50)[:n]).replace(chr(33 + q) * 200, chr(33 + q) * n)
            path.write_text(read("m64001e_210101_000000/1/ccs", 200, 40) * 3 + read("m64001e_210101_000000/2/ccs", 100, 10))
            got = gather.names(path)
        self.assertEqual((got["names"], got["values"], got["cycles"], got["full"], got["adapter"], got["poor"]), ("m64001e", {10: 0.14286, 40: 0.85714}, 200, 0.75, 0, 0.25))

    def test_only_poor_ends_count_as_cut(self):
        self.assertEqual([gather.trimmed(*x) for x in ((151, 400, 151), (150, 400, 151), (90, 90, 151), (92, 90, 151), (120, 400, 151), (60, 90, 151))], [False] * 4 + [True] * 2)

    def test_facts_of_a_small_run(self):
        from pathlib import Path
        import pysam
        rng = np.random.default_rng(1)
        genome = "".join(rng.choice(list("ACGT"), 6000))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "map.bam"
            reads = []
            for k in range(2400):  # 40 reads of 100 bases on every place, half of them on each strand
                at = int(rng.integers(0, 5900))
                s, q = list(genome[at:at + 100]), [40] * 100
                other = lambda b: "ACGT"["TACG".index(b)]
                for place in range(3000, 5000, 100):       # a fifth of the molecules carry another letter in twenty places
                    if at <= place < at + 100 and k % 5 == 0:
                        s[place - at] = other(s[place - at])
                if at <= 1000 < at + 100:
                    s[1000 - at] = other(s[1000 - at])     # the sample differs from its genome
                if at <= 2000 < at + 100 and k % 10 == 0:
                    s[2000 - at], q[2000 - at] = other(s[2000 - at]), 5   # errors that the machine doubts
                reads.append((at, k, "".join(s), q))
            with pysam.AlignmentFile(str(path), "wb", header=dict(HD=dict(VN="1.6", SO="coordinate"), SQ=[dict(SN="g", LN=6000)])) as f:
                for at, k, s, q in sorted(reads):
                    r = pysam.AlignedSegment(f.header)
                    r.query_name, r.query_sequence, r.flag, r.reference_id, r.reference_start, r.mapping_quality, r.cigartuples = f"m{k}", s, 16 * (k // 5 % 2), 0, at, 60, [(0, 100)]
                    r.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + x) for x in q))
                    f.write(r)
            pysam.index(str(path))
            out, good = gather.look(path, {"g": genome}, True)
        self.assertEqual(out["mapped"], 1.0)
        self.assertAlmostEqual(out["differ"], 1e6 / 6000, delta=1)
        # Four of twenty molecules on average, and at least three have to show it.
        self.assertTrue(8 <= out["mixed"] * 6000 / 1e6 <= 20.1, out["mixed"])
        self.assertFalse(good["g"][1000])
        self.assertTrue(good["g"][2000])
        self.assertGreater(out["errors"], 0)
        self.assertEqual(out["cut"], 0)


class Relatives(unittest.TestCase):
    def test_the_genome_of_a_relative_becomes_that_of_the_sample(self):
        from pathlib import Path
        rng = np.random.default_rng(3)
        sample = "".join(rng.choice(list("ACGT"), 60_000))

        def changed(text, share):
            out = []
            for b in text:
                x = rng.random() / share
                out.append(b if x >= 1 else rng.choice([c for c in "ACGT" if c != b]) if x < 0.8 else "" if x < 0.9 else b + "A")
            return "".join(out)
        relatives = {"far": changed(sample, 0.06), "near": changed(sample, 0.01), "strange": "".join(rng.choice(list("ACGT"), 60_000))}
        flip = str.maketrans("ACGT", "TGCA")
        with tempfile.TemporaryDirectory() as d:
            reads = Path(d) / "r.fastq"
            with reads.open("w") as f:
                for k in range(600):
                    at = int(rng.integers(0, 57_000))
                    s = changed(sample[at:at + 3000], 0.01)
                    s = s if k % 2 else s.translate(flip)[::-1]
                    f.write(f"@r{k}\n{s}\n+\n{'5' * len(s)}\n")
            with mock.patch.object(gather, "sequence", side_effect=lambda a: f">{a}\n{relatives[a]}\n"):
                got = gather.corrected(list(relatives), Path(d), reads)
        name, text = got.split()
        self.assertEqual(name, ">near")
        # Letter by letter, as every change that is left would shift what follows. The ends are hardly covered.
        middle = sample[1000:-1000]
        self.assertIn(middle, text)



class Wide(unittest.TestCase):
    def test_an_answer_that_breaks_off_is_asked_for_again(self):
        reply = mock.MagicMock()
        reply.__enter__.return_value.read.side_effect = [gather.http.client.IncompleteRead(b"half"), b"whole"]
        with mock.patch.object(gather.urllib.request, "urlopen", return_value=reply), mock.patch("time.sleep"):
            self.assertEqual(gather.ask("https://example.org"), b"whole")

    def test_every_kind_of_organism_is_drawn_and_partly_sealed(self):
        rows = lambda g, n, name: [dict(run_accession=f"{g}{i}", study_accession=f"S{g}{i}", sample_accession=f"B{i}", scientific_name=f"{name} x{i // 3}", strain="N2" if i % 2 else "wild", sample_title="", experiment_title="", center_name=f"{g} {i}",
                                        library_source="GENOMIC", library_selection="RANDOM", read_count="9000000", base_count="2700000000", first_public=f"{g} {i}") for i in range(n)]
        listed = {"fungi": rows("f", 30, "Mould"), "animals": rows("a", 30, "Caenorhabditis elegans")}
        with mock.patch.object(gather, "archive", side_effect=lambda p, g=None: listed[g]), mock.patch.object(gather, "used", return_value=set()), mock.patch("time.sleep"), \
                mock.patch.object(gather, "HOME", Path("nowhere")), mock.patch.object(gather, "genome", return_value=(False, 3, "GCA_1", 40_000_000, "")), mock.patch.object(gather, "genomes", return_value={}):
            out = gather.draw_wide("novaseq-6000", dict(runs=[]), ["fungi", "animals"])["runs"]
        fungi, animals = ([r for r in out if r["group"] == g] for g in ("fungi", "animals"))
        self.assertEqual((len(fungi), sum(r["part"] == "sealed" for r in fungi)), (10, 4))
        self.assertLessEqual(max(Counter(r["species"] for r in fungi).values()), 2)
        # Without a genome of their own only samples of the known strain are of use, and two of a species at most.
        self.assertEqual([r["genome"] for r in animals], ["GCA_000002985.3"] * 2)
        self.assertTrue(all(int(r["run"][1:]) % 2 for r in animals))

    def test_a_large_genome_is_judged_on_a_few_stretches(self):
        rng = np.random.default_rng(5)
        ref = {n: "".join(rng.choice(list("ACGT"), 40_000)) for n in ("one", "two")}
        with tempfile.TemporaryDirectory() as d, mock.patch.object(gather, "WINDOWS", (3, 10_000)):
            head = gather.pysam.AlignmentHeader.from_dict({"SQ": [dict(SN=n, LN=len(s)) for n, s in ref.items()]})
            with gather.pysam.AlignmentFile(f"{d}/map.bam", "wb", header=head) as f:
                for k, (i, a) in enumerate((i, a) for i in (0, 1) for a in range(0, 39_001, 500)):
                    r = gather.pysam.AlignedSegment(head)
                    r.query_name, r.reference_id, r.reference_start, r.mapping_quality, r.cigarstring = f"r{k}", i, a, 60, "1000M"
                    r.query_sequence = ref[("one", "two")[i]][a:a + 1000]
                    r.query_qualities = gather.pysam.qualitystring_to_array("I" * 1000)
                    f.write(r)
            gather.pysam.index(f"{d}/map.bam")
            files = gather.windows(Path(d), ref, "R1", False)
            with gather.pysam.FastxFile(f"{d}/ref.fa") as f:
                small = {r.name: r.sequence for r in f}
            with gather.pysam.FastxFile(str(files[0])) as f:
                reads = [r.sequence for r in f]
        self.assertEqual([len(s) for s in small.values()], [10_000] * 3)
        for n, s in small.items():
            name, at = n.rsplit("_", 1)
            self.assertEqual(ref[name][int(at):int(at) + 10_000], s)
        self.assertEqual(len(reads), 3 * 19)    # whole ones only, each beginning 500 after the last
        self.assertTrue(all(any(x in s for s in small.values()) for x in reads))


if __name__ == "__main__":
    unittest.main()
