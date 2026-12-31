"""What the reads and the archive tell about a sequencing run. No rule looks at how accurate a run is.

records/manifest.json lists the runs of the first draw, with their part and all reasons against them. gather.py drew the later ones."""

import re
from collections import Counter
from pathlib import Path

import numpy as np

ARCHIVE = "https://www.ebi.ac.uk/ena/portal/api/search"
FILE = Path(__file__).parent / "records/manifest.json"
# Reads tell their instrument by their name and by the quality values it can write. Archive labels are sometimes wrong.
PLATFORMS = {
    "hiseq-2500": dict(instrument="HiSeq 2500", names=r"D00\d+|HISEQ\d*|H2Y\w+", values=None),
    "miseq": dict(instrument="MiSeq", names=r"M\d{5}|MISEQ\d*", values=None),
    "nextseq-2000": dict(instrument="NextSeq 2000", names=r"VH\d+", values=(2, 12, 26, 34)),
    "novaseq-6000": dict(instrument="NovaSeq 6000", names=r"A\d{5}", values=(2, 11, 25, 37)),
    "novaseq-x": dict(instrument="NovaSeq X", names=r"LH\d+", values=(2, 12, 24, 40)),
    "ont-r10-hac": dict(instrument="PromethION", names=r".*hac@v5\.0\.0", values=None),
    "ont-r10-sup": dict(instrument="PromethION", names=r".*sup@v5\.0\.0", values=None),
    "revio-hifi": dict(instrument="Revio", names=r"m84\d{3}", values=(3, 10, 17, 22, 27, 35, 40)),
    "sequel2-hifi": dict(instrument="Sequel II", names=r"m64\d{3}", values=None),
    "sequel2-hifi-20kb": dict(instrument="Sequel II", names=r"m64\d{3}", values=None),
}
# Letters that damage changes in the first mate, and so their complements in the second: oxidised G, and C that lost its amine.
DAMAGE = {"oxidised": ("G", "T"), "deaminated": ("C", "T")}


def damage(reads, ref, least=30):
    """Share of the confident errors that come from damaged DNA. Damage sits on one strand of a molecule, so the first mate shows
    G as T and the second C as A. The machine does not know which mate it reads, so its errors show the opposite as often. Only
    the excess counts, however many errors there are."""
    flip, letters, errors = str.maketrans("ACGT", "TGCA"), Counter(), Counter()
    for r in reads:
        if r.flag & 0xF04 or not r.is_paired or r.mapping_quality < 20:
            continue
        dna, seq, q, back = ref[r.reference_name], r.query_sequence, r.query_qualities, r.is_reverse != r.is_read2
        for i, j in r.get_aligned_pairs(matches_only=True):
            if q[i] >= least and dna[j] != "N":
                a, b = (dna[j].translate(flip), seq[i].translate(flip)) if back else (dna[j], seq[i])  # as the first mate would show it
                letters[a] += 1
                errors[a, b] += a != b
    excess = 0
    for a, b in DAMAGE.values():
        x, y = a.translate(flip), b.translate(flip)
        excess += max(0, errors[a, b] - errors[x, y] * letters[a] / max(1, letters[x]))
    return excess / max(1, sum(errors.values()))


def lab(row):
    """The laboratory as far as the archive tells. Many entries hold only the number of a submission. The Joint Genome Institute
    leaves the field empty and files every library as a study of its own, under a code of four or five capitals."""
    centre = row.get("center_name", "").strip()
    if centre and not re.fullmatch(r"SUB\d+", centre):
        return centre.lower()
    return "jgi" if not centre and re.fullmatch(r"[A-Z]{4,5}", row.get("library_name", "")) else None


DEPTH, FLANK = 10, 5


def tally(reads, size):
    """Counts of A, C, G, T, N or deletion, and inserted bases, per strand and position."""
    code = np.full(256, 4)
    code[list(b"ACGT")] = range(4)
    seen = np.zeros((2, size, 6), np.int32)
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        table, letters = seen[int(r.is_reverse)], code[np.frombuffer(r.query_sequence.encode(), np.uint8)]
        p = i = 0
        for op, n in r.cigartuples:
            at = r.reference_start + p
            if op in (0, 7, 8):
                table[np.arange(at, at + n), letters[i:i + n]] += 1
            elif op == 2:
                table[at:at + n, 4] += 1
            elif op == 1:
                table[max(at - 1, 0), 5] += 1
            p += n if op in (0, 2, 3, 7, 8) else 0
            i += n if op in (0, 1, 4, 7, 8) else 0
    return seen


def agrees(seen, seq, share=0.25, each=3, least=DEPTH):
    """1 where the sample has the base of the reference, 0 where it differs or coverage is thin, FLANK bases wide.
    It differs where this share of the reads on each strand disagrees. Each strand needs some reads."""
    code = np.full(256, 4)
    code[list(b"ACGT")] = range(4)
    want = code[np.frombuffer(seq.encode(), np.uint8)]
    depth = seen[:, :, :5].sum(2)
    other = depth - seen[:, np.arange(len(seq)), want] + seen[:, :, 5]
    bad = (want == 4) | (depth.min(0) < each) | (depth.sum(0) < least) | (other >= share * depth).all(0)
    return (np.convolve(bad, np.ones(2 * FLANK + 1), "same") < 0.5).astype(np.uint8).tobytes()
