"""The program tells the truth about where a read of two molecules comes from."""

import gzip
import json
import random
import re
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


class Joined(unittest.TestCase):
    MIMIK, MODEL = (Path(__file__).resolve().parents[2] / p for p in ("target/release/mimik", "data/models/sequel2-hifi.mimik"))

    @unittest.skipUnless(MIMIK.exists() and MODEL.exists(), "needs the program and a model")
    def test_both_molecules_come_from_where_the_header_says(self):
        rng = random.Random(1)
        genome = {c: "".join(rng.choices("ACGT", k=60_000)) for c in ("one", "two")}
        with gzip.open(self.MODEL) as f:
            model = json.load(f)
        model["profile"].update(glue=1.0, glued=[0.1, 0.5, 0.9])
        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "g.fa").write_text("".join(f">{c}\n{x}\n" for c, x in genome.items()))
            (tmp / "m.mimik").write_bytes(gzip.compress(json.dumps(model).encode()))
            files = []
            for threads in ("1", "3"):
                subprocess.run([str(self.MIMIK), "dna", "--reference", str(tmp / "g.fa"), "--model", str(tmp / "m.mimik"), "--coverage", "4", "--seed", "1", "--threads", threads, "--output", str(tmp / threads)], check=True, capture_output=True)
                files.append((tmp / f"{threads}.fastq.gz").read_bytes())
        self.assertEqual(*files)
        lines = gzip.decompress(files[0]).decode().split("\n")
        self.assertGreater(len(lines), 80)
        for head, seq in zip(lines[::4], lines[1::4]):
            places, strands = (re.search(rf"{k}=(\S+)", head)[1].split(",") for k in ("ref", "strand"))
            self.assertEqual(len(places), 2)
            at = 0
            for place, strand in zip(places, strands):
                contig, start, end = re.fullmatch(r"(.+):(\d+)-(\d+)", place).groups()
                source = genome[contig][int(start) - 1:int(end)]
                if strand == "-":
                    source = source[::-1].translate(str.maketrans("ACGT", "TGCA"))
                part, known = seq[at:at + len(source)], {source[i:i + 15] for i in range(len(source))}
                at += len(source)
                self.assertGreater(np.mean([part[i:i + 15] in known for i in range(0, max(1, len(part) - 15), 5)]), 0.6)


if __name__ == "__main__":
    unittest.main()
