import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import bacteria


class Genes(unittest.TestCase):
    def test_fragments_are_sorted_by_what_they_touch(self):
        with tempfile.TemporaryDirectory() as d:
            bacteria.HOME = Path(d)
            run = Path(d) / "runs/r"
            run.mkdir(parents=True)
            (run / "genome.fa").write_text(">c x\n" + "ACGGT" * 2000 + "\n")
            places = [(101, 2000, "+", "protein_coding"), (2011, 4000, "+", "protein_coding"), (5001, 7000, "-", "protein_coding"), (8001, 9000, "+", "rRNA")]
            line = lambda i, x: f'c\tx\tgene\t{x[0]}\t{x[1]}\t.\t{x[2]}\t.\tgene_id "g{i}"; gene_biotype "{x[3]}";\n'
            (run / "genome.gtf").write_text("".join(line(i, x) for i, x in enumerate(places)) + line(0, (9500, 9900, "+", "protein_coding")))
            self.assertEqual([g[:3] for g in bacteria.genes("r")], [("c", 100, 2000), ("c", 2010, 4000), ("c", 5000, 7000), ("c", 8000, 9000)])
            # Read one runs against the gene. Within one, over an edge, on two, on the other strand, between genes, and ribosomal.
            f = [(0, 500, 200, 0)] * 90 + [(0, 20, 200, 0), (0, 1900, 200, 0), (0, 600, 200, 1), (0, 7500, 200, 0), (0, 8100, 200, 0), (0, 6000, 200, 1)]
            np.savez(run / "fragments.npz", f=np.array(f), names=["c"])
            self.assertEqual(bacteria.strand("r"), "reverse")
            self.assertEqual(bacteria.fragments("r", "real")[89:, 4].tolist(), [0, 1, 2, 3, 4, 0])
            x, kinds, size, _ = bacteria.within("r", "real")
            self.assertEqual(x.tolist(), [[0, 400, 200], [2, 800, 200]])
            self.assertEqual((kinds.tolist(), size.tolist()), ([91, 1, 1], [1900, 1990, 2000, 1000]))

    def test_the_runs_are_all_different(self):
        rows = list(bacteria.RUNS.values())
        self.assertEqual([sum(x["part"] == p for x in rows) for p in ("learn", "test")], [12, 12])
        self.assertTrue(all(len({x[k] for x in rows}) == 24 for k in ("run", "study", "species")))
        used = (bacteria.rna.ROOT / "benchmark/records/rna.json").read_text()
        self.assertFalse(any(x["study"] in used for x in rows), json.dumps(rows[0]))


if __name__ == "__main__":
    unittest.main()
