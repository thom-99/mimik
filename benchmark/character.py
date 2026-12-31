"""The character of every training run, which `mimik dna --vary-run` needs to make each simulation a run of its own.

Sequencing runs differ, and what differs hangs together: a run with poorer reads also has more errors. The character of a run is
a handful of numbers, measured against all training runs together: how the share of good and poor reads is tilted, how lengths or
fragments are, and how many errors reads hold beyond what their quality tells. src/character.rs draws new ones from them.

python benchmark/character.py measure PROFILE:KIND[:FOLDER]          the characters of the training runs
python benchmark/character.py store PROFILE:KIND[:FOLDER] MODEL      write them into a model

PROFILE and KIND are those of many.py, such as miseq:"whole scale". FOLDER takes the runs that a folder of data/train lists instead.
"""

import gzip
import json
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam

import label
import many

HOME = Path("data/anatomy")
CODE = np.full(256, 4, np.uint8)
CODE[[65, 67, 71, 84]] = range(4)
GROUPS, LEVELS, DEPTH = 16, 32, 1000
COLUMNS = "contig", "start", "end", "mate", "length", "quality", "known", "subs", "ins", "dels", "insert"


def errors(read, ref, mask):
    """Bases of a read at judgeable places, and its wrong, extra and missing ones."""
    seq, pos, at = CODE[np.frombuffer(read.query_sequence.encode(), np.uint8)], read.reference_start, 0
    known = subs = ins = dels = 0
    for op, size in read.cigartuples:
        if op in (0, 7, 8):
            ok = mask[pos:pos + size]
            known += int(ok.sum())
            subs += int(((seq[at:at + size] != ref[pos:pos + size]) & ok).sum())
        elif op in (1, 2) and size < 50 and mask[max(0, pos - 1)] and mask[min(len(mask) - 1, pos)]:
            ins, dels = ins + size * (op == 1), dels + size * (op == 2)
        pos += size * (op in (0, 2, 7, 8))
        at += size * (op in (0, 1, 4, 7, 8))
    return known, subs, ins, dels


class Set:
    """The reads of one run, each column of COLUMNS an attribute, and the depth of every sequence in steps of DEPTH bases. Reads of which
    less than half can be judged are left out."""

    def __init__(self, folder, ref, mask):
        rows, waiting, names = [], {}, list(ref)
        self.depth = {n: np.zeros(len(s) // DEPTH + 1) for n, s in ref.items()}
        with pysam.AlignmentFile(str(folder / "map.sam")) as bam:
            for r in bam:
                if r.flag & 0x904 or r.query_qualities is None or r.query_length < 30:
                    continue
                n, start, end = r.reference_name, r.reference_start, r.reference_end
                self.depth[n][start // DEPTH:end // DEPTH + 1] += 1
                row = [names.index(n), start, end, 1 + r.is_read2, r.query_length, np.asarray(r.query_qualities, int).mean(), *errors(r, ref[n], mask[n]), np.nan]
                mate = waiting.pop(r.query_name, None) if r.is_paired else None
                if mate is None and r.is_paired:
                    waiting[r.query_name] = row
                elif mate and mate[3] != row[3] and mate[0] == row[0]:
                    mate[-1] = row[-1] = max(mate[2], end) - min(mate[1], start)
                rows.append(row)
        sums = [np.concatenate([[0], np.cumsum(m)]) for m in mask.values()]
        data = np.array([r for r in rows if sums[r[0]][r[2]] - sums[r[0]][r[1]] >= 0.5 * (r[2] - r[1])], float)
        for i, name in enumerate(COLUMNS):
            setattr(self, name, data[:, i])
        self.paired = np.isfinite(self.insert).any()


def shares(seq):
    """GC share in steps of DEPTH bases, for the middle half of a sequence."""
    n = len(seq) // DEPTH + 1
    x = np.array([np.isin(seq[i * DEPTH:(i + 1) * DEPTH], (1, 2)).mean() if i * DEPTH < len(seq) else 0 for i in range(n)])
    x[:n // 4], x[n - n // 4:] = np.nan, np.nan
    return x[1:-1]


def cuts(values, n):
    """Edges between quality groups as the trainer sets them, finer at the bottom (bam.rs, split)."""
    return np.quantile(values, (np.arange(1, n) / n) ** 2)


def bend(seen, usual):
    """Smooth change of a histogram against the usual one: a slope and a curvature in the logarithm, over the rank of each bin.
    Single bins of one run hold too few reads to be trusted."""
    usual = usual / usual.sum()
    rank = np.cumsum(usual) - usual / 2
    basis = np.stack([np.ones(len(rank)), 2 * rank - 1, (2 * rank - 1) ** 2], 1)
    want, weight = np.log((seen + 0.5) / (usual * seen.sum() + 0.5)), np.sqrt(usual * seen.sum() + 0.5)
    return np.linalg.lstsq(basis * weight[:, None], want * weight, rcond=None)[0][1:]


EVEN = 0.03  # usual standard deviation of the GC share between places of 1 kb of one microbe


def leaning(depth, gc):
    """Change of the logarithm of depth with the GC share, by weighted least squares over places of 1 kb. Genomes cover any
    share, but each a narrow range of it. The less a genome varies the less it tells, so its slope is drawn to none."""
    ok = np.isfinite(gc)
    bins = np.arange(0.1, 0.9, 0.02)
    at = np.searchsorted(bins, gc[ok])
    n, total, middle = np.bincount(at, minlength=len(bins) + 1), np.bincount(at, depth[ok], len(bins) + 1), np.bincount(at, gc[ok], len(bins) + 1)
    use = (n >= 20) & (total > 0)
    if use.sum() < 3:
        return 0.0
    trust = 1 / (1 + (EVEN / np.std(gc[ok])) ** 2)
    return trust * float(np.polyfit(middle[use] / n[use], np.log(total[use] / n[use]), 1, w=np.sqrt(n[use]))[0])


def alone(args):
    """A run on the genome of its own sample. Coverage counts on the longest sequence only, as plasmids have copies of their own."""
    profile, kind, run, amount = args
    paired, folder = many.gather.KINDS[profile][2], HOME / f"{profile}-{kind.replace(' ', '-')}" / run
    ref, known = many.genome(run)
    if not (folder / "map.sam").exists():
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in ref.items()))
        got = sorted(many.molecules(many.home(run) / "map.bam", paired), key=lambda m: zlib.crc32(b"character " + m[0].split(None, 1)[0].encode()))
        got = [tuple(map(many.usual, m)) if profile in many.gather.VALUES else m for m in got[:amount]]
        many.align(folder, many.gather.preset(profile), "ref.fa", many.fastq(folder, "r", got), "map.sam")
    ref, known = {n: CODE[np.frombuffer(s.encode(), np.uint8)] for n, s in ref.items()}, {n: x == 1 for n, x in known.items()}
    found, main = Set(folder, ref, known), max(ref, key=lambda n: len(ref[n]))
    return found, leaning(found.depth[main][1:-1], shares(ref[main]))


def gathered(name, amount=30_000):
    """The training runs of a model of many.py and how their coverage follows GC. All give as many molecules."""
    profile, kind, folder = (name.split(":") + [""])[:3]
    learn = many.parts(profile, kind)[0]
    if folder:
        taught, book = json.loads((many.TRAINED / folder / "runs.json").read_text()), many.gather.book()[profile]
        learn = [r for r in book["runs"] + book.get("extra", []) if r["run"] in taught]
        if len(learn) != len(taught.keys() - {"human"}):
            raise SystemExit(f"{folder}: some of its runs are in no draw")
    runs = [r["run"] for r in learn if not r.get("plastid")]   # a chloroplast says little about coverage and lengths
    amount = amount if many.gather.KINDS[profile][2] else amount // 10
    with ProcessPoolExecutor(4) as pool:
        found = dict(zip(runs, pool.map(alone, [(profile, kind, r, amount) for r in runs])))
    return {r: x[0] for r, x in found.items()}, {r: x[1] for r, x in found.items()}


def characters(sets, lean):
    """One row of numbers for every run, measured against all of them together."""
    paired, mates = next(iter(sets.values())).paired, (1, 2) if next(iter(sets.values())).paired else (1,)
    n, size = (LEVELS, "insert") if paired else (GROUPS, "length")
    every = lambda f, m: np.concatenate([getattr(sets[p], f)[(sets[p].mate == m) & np.isfinite(getattr(sets[p], f))] for p in sets])
    edges, sizes = {m: cuts(every("quality", m), n) for m in mates}, np.quantile(every(size, 1), np.arange(1, 40) / 40)
    hist = lambda x, e: np.bincount(np.searchsorted(e, x, "right"), minlength=len(e) + 1).astype(float)
    usual = {m: hist(every("quality", m), edges[m]) for m in mates}
    long_ = hist(every(size, 1), sizes)
    # Errors that a read of each quality usually holds.
    rate = {}
    for m in mates:
        g = np.concatenate([np.searchsorted(edges[m], sets[p].quality[sets[p].mate == m], "right") for p in sets])
        known = np.bincount(g, np.concatenate([sets[p].known[sets[p].mate == m] for p in sets]), n)
        rate[m] = {k: np.bincount(g, np.concatenate([getattr(sets[p], k)[sets[p].mate == m] for p in sets]), n) / np.maximum(1, known) for k in ("subs", "ins", "dels")}
    out = {}
    for r, s in sets.items():
        row = []
        for m in mates:
            row += [*bend(hist(s.quality[s.mate == m], edges[m]), usual[m])]
        x = getattr(s, size)[(s.mate == 1) & np.isfinite(getattr(s, size))]
        row += [*bend(hist(x, sizes), long_)]
        for k in ("subs", "ins", "dels"):
            expected = sum((s.known[s.mate == m] * rate[m][k][np.searchsorted(edges[m], s.quality[s.mate == m], "right")]).sum() for m in mates)
            row.append(np.log((getattr(s, k).sum() + 1) / (expected + 1)))
        if paired:
            row.append(lean[r] - np.mean([lean[p] for p in sets]))
        out[r] = np.array(row)
    return out


def titles(paired):
    return [*(["quality 1 slope", "quality 1 curve", "quality 2 slope", "quality 2 curve", "fragment slope", "fragment curve"] if paired else ["quality slope", "quality curve", "length slope", "length curve"]),
            "substitutions", "insertions", "deletions", *(["GC and depth"] if paired else [])]


FEWEST = 4  # runs, see src/character.rs


def store(name, path):
    """Writes the characters of the training runs into a model."""
    path, found = Path(path), [[round(float(x), 6) for x in c] for c in characters(*gathered(name)).values()]
    if len(found) < FEWEST:
        raise SystemExit(f"{name}: {len(found)} comparable training runs do not tell how runs differ")
    label.store(path, label.know(gzip.decompress(path.read_bytes()).decode(), found))
    print(f"{name}: {len(found)} runs known")


def measure(name):
    found = characters(*gathered(name))
    print("| Run | " + " | ".join(titles(len(next(iter(found.values()))) == 10)) + " |")
    for n, c in found.items():
        print(f"| {n} | " + " | ".join(f"{x:+.2f}" for x in c) + " |")


if __name__ == "__main__":
    {"measure": measure, "store": store}[sys.argv[1]](*sys.argv[2:])
