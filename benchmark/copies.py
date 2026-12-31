"""Molecules that the machine reads twice, measured on training runs. See reports/TRAPS.md.

python benchmark/copies.py measure NAME    keeps in copies.json their usual share in the training runs of a model
python benchmark/copies.py store NAME      puts it into the model, if it is "taken" there. All other tables stay as they are, byte for byte
"""

import json
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam

import label
import many

KEPT = many.HERE / "records/copies.json"


def share(run):
    """Share of molecules that begin and end where another one does, on the same strand."""
    seen, n = Counter(), 0
    with pysam.AlignmentFile(str(many.home(run) / "map.bam")) as f:
        for r in f:
            if not r.flag & 0xF04 and not r.is_reverse and r.is_proper_pair and r.template_length > 0 and r.mapping_quality >= 20:
                seen[r.reference_id, r.reference_start, r.template_length] += 1
                n += 1
    return sum(k - 1 for k in seen.values()) / n


def stored(text, share):
    """Text of a model with this share of copies."""
    text = re.sub(r',"copies":[^,}]*', "", text)
    assert text.endswith("]}}")
    return text[:-2] + f',"copies":{share}' + "}}" if share else text


def measure(name):
    kept = json.loads(KEPT.read_text())
    before = kept.get(name, dict(taken=False))      # NovaSeq 6000 learned from runs of the search by organism, so they are listed there
    learn = before.get("learned") or [r["run"] for r in many.parts(*many.TESTS.get(name, (name, "older")))[0]]
    with ProcessPoolExecutor(5) as pool:
        copies = round(float(np.median(list(pool.map(share, learn)))), 4)
    KEPT.write_text(json.dumps({**kept, name: {**before, "copies": copies}}, indent=1) + "\n")
    print(name, f"copies {copies:.3f} of the molecules, median of {len(learn)} runs")


def store(name):
    path, x = Path(f"data/models/{name}.mimik"), json.loads(KEPT.read_text())[name]
    label.store(path, stored(label.gzip.open(path).read().decode(), x["copies"] if x["taken"] else 0))


if __name__ == "__main__":
    {"measure": measure, "store": store}[sys.argv[1]](sys.argv[2])
