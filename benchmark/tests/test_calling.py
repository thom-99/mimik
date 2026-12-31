import gzip
import tempfile
import unittest
from pathlib import Path

from behaviour import behave
from calling import FLANK, confident, overlap, shift, sites


class Calling(unittest.TestCase):
    def test_places_count_from_the_start_of_a_region(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "a.vcf").write_text("##x\n##contig=<ID=old>\n#CHROM\tPOS\nchr1\t1001\t.\tA\tG\nchr1\t2000\t.\tAC\tG\n")
            shift(d / "a.vcf", {"chr1": (1000, 2000)}, {"chr1": 1000}, d / "b.vcf")
            # The last variant reaches beyond the region.
            self.assertEqual((d / "b.vcf").read_text(), "##x\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\nchr1\t1\t.\tA\tG\n")

    def test_confident_places_keep_away_from_edges(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "a.bed").write_text(f"chr1\t0\t{10 * FLANK}\nchr2\t0\t9\n")
            self.assertEqual(confident(d / "a.bed", {"chr1": (100, 100 + 4 * FLANK)}, d / "b.bed"), 2 * FLANK)
            self.assertEqual((d / "b.bed").read_text(), f"chr1\t{FLANK}\t{3 * FLANK}\n")

    def test_kinds_and_shared_places(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "a.vcf.gz"
            with gzip.open(path, "wt") as f:
                f.write("#h\nc\t1\t.\tA\tG,T\t9\nc\t2\t.\tA\tAG\t9\n")
            self.assertEqual(sites(path), {"snv": ["c:1"], "indel": ["c:2"]})
        self.assertEqual(overlap([1, 2, 3], [2, 3, 4]), 0.5)
        self.assertEqual(overlap([], []), 0)


class Behaviour(unittest.TestCase):
    def calls(self, n, step=1):
        empty = dict(snv=[], indel=[])
        return {c: dict(found=empty, missed=dict(snv=[f"c:{i * 7919 * step % 10_000_000}" for i in range(n)], indel=[]), false=empty) for c in ("bcftools", "clair3")}

    def test_easier_and_harder_reads_are_named(self):
        found = behave({"real-a": self.calls(1000), "real-b": self.calls(1000, 3), "same-1": self.calls(1000, 7), "easy-1": self.calls(300, 11), "hard-1": self.calls(3000, 13)})
        kind = "bcftools missed snv"
        self.assertEqual({t: found[t][kind]["verdict"] for t in found}, dict(real="alike", same="alike", easy="easier", hard="harder"))
        self.assertEqual(found["same"]["bcftools false snv"]["why"], "too few errors")


if __name__ == "__main__":
    unittest.main()
