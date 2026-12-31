"""Repeats of two letters, such as CACACACA: how often a machine reads them too short or too long by whole units.

python benchmark/repeats.py add TRAINFOLDER PANEL MODEL=OUT...   gives models the table of these training reads, less what they do by themselves
python benchmark/repeats.py gap PANEL FOLDER...                  wrong lengths in simulated reads against the real ones of data/panel/PANEL

A sample may differ from the reference, and its two copies from each other. So every place has one or two true lengths and every class
of length one habit of the machine, and both are found in turns. See reports/REPEATS.md.
"""
import collections
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pysam

BINS = (9, 12, 16, 20, 28, 40)  # classes by length in letters, as in src/repeat.rs
MOST = 8                        # units that the table of a model reaches
FAR = 24                        # larger changes count as others
FLANK = 8                       # letters that a read must hold on either side
DEPTH = 8                       # reads that a place needs
SECOND = 2.0                    # what a second true length must explain better, as a logarithm
FEW = 40                        # reads that a class needs to be compared
# One unit and its copies, the last of them perhaps cut.
PAIR = re.compile(r"(?=((?<!N)([ACGT])(?!\2)([ACGT])(?:\2\3){3,}\2\3?))")
PANELS = Path("data/panel")


def places(seq):
    """Start and end of every repeat of two different letters. Neighbours may share one."""
    out, end = [], 0
    for m in PAIR.finditer(seq):
        if m.end(1) > end:
            out.append((m.start(), m.end(1)))
            end = m.end(1)
    return np.array(out, int).reshape(-1, 2)


def sequences(path):
    with pysam.FastxFile(str(path)) as f:
        return {r.name: r.sequence.upper() for r in f}


def observe(ref, bams, people=None):
    """Length and net changes of length by (person, contig, start) for all places with enough reads."""
    loci, found = {n: places(s) for n, s in ref.items()}, collections.defaultdict(list)
    for bam in bams:
        with pysam.AlignmentFile(str(bam)) as f:
            for r in f:
                if r.flag & 0xF04 or r.mapping_quality < 20 or r.reference_name not in loci:
                    continue
                table = loci[r.reference_name]
                i, j = np.searchsorted(table[:, 0], r.reference_start + FLANK), np.searchsorted(table[:, 1], r.reference_end - FLANK)
                if i >= j:
                    continue
                a, b, change, at = table[i:j, 0], table[i:j, 1], np.zeros(j - i, int), r.reference_start
                for op, n in r.cigartuples:
                    if op in (1, 2):  # an aligner may put the change one letter beside the repeat
                        end = at + (n if op == 2 else 0)
                        k = np.searchsorted(b + 1, at)
                        while k < j - i and a[k] - 1 <= end:
                            change[k] += n if op == 1 else -n
                            k += 1
                    if op in (0, 2, 3, 7, 8):
                        at += n
                who = people(r) if people else 0
                for k in range(i, j):
                    found[who, r.reference_name, k].append(change[k - i])
    return {(w, c, int(loci[c][k, 0])): (int(loci[c][k, 1] - loci[c][k, 0]), np.array(v)) for (w, c, k), v in found.items() if len(v) >= DEPTH}


def habit(found, truth=False, turns=25):
    """Chance of every change from -FAR to FAR and of all others by class, and the reads of every class. With `truth` every place has the
    length of the reference, as in simulated reads."""
    n = len(BINS)
    h = np.full((n, 2 * FAR + 2), 1e-4)
    h[:, FAR] = 0.9
    h[:, [FAR - 2, FAR + 2]] = 0.03
    h[:, [FAR - 1, FAR + 1]] = 0.01
    h /= h.sum(1, keepdims=True)
    at = lambda d: np.where(np.abs(d) <= FAR, d + FAR, 2 * FAR + 1)
    for _ in range(turns):
        new, reads = np.zeros_like(h), np.zeros(n)
        for size, x in found.values():
            own = [0] if truth else [d for d, _ in collections.Counter(x.tolist()).most_common(8)]
            row = lambda a: min(max(int(np.digitize(size + a, BINS)) - 1, 0), n - 1)
            p = {a: h[row(a)][at(x - a)] for a in own}
            some = [(np.log(p[a]).sum(), (a,)) for a in own] + [(np.log((p[a] + p[b]) / 2).sum() - SECOND, (a, b)) for i, a in enumerate(own) for b in own[i + 1:]]
            best = max(some, key=lambda s: s[0])[1]
            w = np.array([p[a] for a in best])
            for a, r in zip(best, w / w.sum(0)):
                np.add.at(new[row(a)], at(x - a), r)
                reads[row(a)] += r.sum()
        h = new + 0.001 * np.maximum(new.sum(1, keepdims=True), 1) / h.shape[1]
        h /= h.sum(1, keepdims=True)
    return h, reads


def table(real, made):
    """Whole-unit changes that real reads have and the model lacks, [class][change], as src/long.rs reads them."""
    rows = []
    for a, b in zip(real, made):
        row = np.array([max(0.0, a[FAR + 2 * k] - b[FAR + 2 * k]) if k else 0.0 for k in range(-MOST, MOST + 1)])
        row[MOST] = 1 - row.sum()
        rows += row.tolist()
    return rows


def persons(folder):
    """Which person a read comes from, where a folder holds several. What differs between people would count as errors otherwise."""
    folder = Path(folder)
    cells = next((p for p in (folder / "cells.json", Path("data/train") / folder.name.removesuffix("-own") / "cells.json") if p.exists()), folder / "cells.json")
    who = {"PAY87794": 3, "PAY87954": 3, "PAW87816": 5, "PAW88001": 5, "PAY77227": 6, "PBA16846": 6, "PAY12990": 7, "PBA20413": 7}
    cells = json.loads(cells.read_text()) if cells.exists() else {}
    return lambda r: who.get(cells.get(r.query_name), 0)


def simulated(model, panel, folder, deep=1, cores=2):
    """Reads of a model on the human genome of a panel, aligned."""
    info, ref = json.loads((panel / "panel.json").read_text()), panel / "ref.fa"
    cover = deep * info["target"]["bases"] / sum(map(len, sequences(ref).values()))
    program = os.environ.get("MIMIK") or "target/release/mimik"
    subprocess.run([program, "dna", "--reference", str(ref), "--model", str(model), "--coverage", f"{cover:.6f}", "--seed", "5", "--threads", str(cores), "--quiet", "--output", str(folder / "m")], check=True)
    with (folder / "map.sam").open("w") as f:
        subprocess.run(["minimap2", "-t", str(cores), "-ax", info["preset"], str(ref), str(folder / "m.fastq.gz")], stdout=f, stderr=subprocess.DEVNULL, check=True)
    return folder / "map.sam"


def add(train, panel, models):
    """The table comes from the training reads alone. The panel only lends its genome to the models' own reads."""
    train, panel = Path(train), PANELS / panel
    real, reads = habit(observe(sequences(train / "ref.fa"), [train / "train.bam"], persons(train)))
    for model, out in (m.split("=") for m in models):
        with gzip.open(model, "rt") as f:
            m = json.load(f)
        if m["profile"].get("pairs"):
            raise SystemExit(f"{model} has a table already")
        with tempfile.TemporaryDirectory(dir=Path(out).parent) as t:
            made, had = habit(observe(sequences(panel / "ref.fa"), [simulated(model, panel, Path(t))]), truth=True)
        m["profile"]["pairs"] = [round(x, 7) for x in table(real, made)]
        with open(out, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as f:
            f.write(json.dumps(m, separators=(",", ":")).encode())
        print(out, "wrong lengths, real and own:", ", ".join(f"{low}+ {1 - a[FAR]:.1%} {1 - b[FAR]:.1%}" for low, a, b in zip(BINS, real, made)), flush=True)


def gap(panel, folders):
    """Mean over the classes of the absolute logarithm of simulated over real shares of wrong lengths."""
    ref = sequences(PANELS / panel / "ref.fa")
    alignment = lambda f: next(p for p in (Path(f) / "map.bam", Path(f) / "map.sam") if p.exists())
    real, reads = habit(observe(ref, [alignment(PANELS / panel / h) for h in ("half-a", "half-b")], persons(PANELS / panel)))
    show = lambda name, h, n: name[-30:].ljust(32) + "".join(f"{1 - x[FAR]:7.1%} {int(k):6}" for x, k in zip(h, n))
    print(show("real", real, reads))
    for f in folders:
        h, n = habit(observe(ref, [alignment(f)]))
        ok = (reads >= FEW) & (n >= FEW)
        print(show(f, h, n), f"  gap {np.abs(np.log((1 - h[ok, FAR]) / (1 - real[ok, FAR]))).mean():.2f}", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["add"] and len(sys.argv) > 4:
        add(*sys.argv[2:4], sys.argv[4:])
    elif sys.argv[1:2] == ["gap"] and len(sys.argv) > 3:
        gap(sys.argv[2], sys.argv[3:])
    else:
        raise SystemExit(__doc__)
