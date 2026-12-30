"""Where in the genome are the reads wrong? See REGIONS.md. python contexts.py PROFILE LABEL, or python contexts.py human PANEL LABEL"""

import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam
from scipy.stats import t as student

import gather
import many

OUT = Path("data/contexts")
KINDS = "substitutions", "insertions", "deletions"
TRACKS = *KINDS, "promised", "depth"
WORD, AROUND, NEAR = 50, 101, 64
CONTEXTS = {
    "run of one letter": ["1", "2", "3", "4", "5", "6", "7", "8 to 9", "10 and more"],
    "tandem repeat": ["none", "unit of 2, short", "unit of 2, long", "unit of 3 to 6, short", "unit of 3 to 6, long"],
    "GC around": ["below 20%", "20 to 30%", "30 to 40%", "40 to 50%", "50 to 60%", "60 to 70%", "70 to 80%", "80% and more"],
    "variety of words": ["below 40%", "40 to 60%", "60 to 80%", "80% and more"],
    "repeated sequence": ["unique", "occurs again"],
}
FEWEST, FACTOR = 50, 1.5


def tandem(seq):
    """0 outside of tandem repeats, then 1 to 4 as in CONTEXTS. Units of one letter do not count."""
    out, single = np.zeros(len(seq), np.uint8), gather.stretches(seq)
    for unit in (6, 5, 4, 3, 2):
        same = np.zeros(len(seq), bool)
        same[unit:] = (seq[unit:] == seq[:-unit]) & (seq[unit:] < 4)
        edge = np.flatnonzero(np.diff(same.astype(np.int8), prepend=0, append=0))
        for a, b in zip(edge[::2], edge[1::2]):
            if b - a >= 2 * unit and single[a - unit:b].max() < b - a + unit and len(set(seq[a:a + unit].tolist())) > 1:
                out[a - unit:b] = (1 if unit == 2 else 3) + (b - a + unit > 15)
    return out


def around(x, size):
    """Mean of x over a window of `size` around every place, cut off at the ends."""
    total, at = np.concatenate([[0], np.cumsum(x, dtype=float)]), np.arange(len(x))
    a, b = np.maximum(at - size // 2, 0), np.minimum(at + size - size // 2, len(x))
    return (total[b] - total[a]) / (b - a)


def variety(seq):
    """Different words of four letters in the window around every place, as a share of the most possible."""
    s, n = np.minimum(seq, 3).astype(int), NEAR - 3
    words = s[:-3] * 64 + s[1:-2] * 16 + s[2:-1] * 4 + s[3:]
    at, last, former = np.arange(len(words)), {}, np.empty(len(words), int)
    for i, w in enumerate(words.tolist()):
        former[i], last[w] = last.get(w, -n), i
    # Word j is new in the windows that hold it but not the same word before it. These end at begin..end.
    begin, end = np.maximum(at, former + n), np.minimum(at + n, len(words))
    ok, change = begin < end, np.zeros(len(words) + 1, int)
    np.add.at(change, begin[ok], 1)
    np.add.at(change, end[ok], -1)
    share = np.cumsum(change)[:-1] / np.minimum(at + 1, n)
    return share[np.clip(np.arange(len(seq)) + NEAR // 2 - 4, min(n, len(words)) - 1, len(words) - 1)]


def contexts(refs):
    """For every sequence the class of each place in every kind of context."""
    words, out = {}, {}
    for n, s in refs.items():
        code = np.zeros(len(s) - WORD + 1, np.uint64)
        for i in range(WORD):
            code = code * np.uint64(6364136223846793005) + (s[i:len(s) - WORD + 1 + i].astype(np.uint64) + np.uint64(1442695040888963407))
        words[n] = code
    every, times = np.unique(np.concatenate(list(words.values())), return_counts=True)
    often = every[times > 1]
    for n, s in refs.items():
        runs = gather.stretches(s)
        twice = np.zeros(len(s) + 1, int)
        hit = np.flatnonzero(np.isin(words[n], often))
        np.add.at(twice, hit, 1)
        np.add.at(twice, hit + WORD, -1)
        out[n] = {"run of one letter": np.digitize(runs, [2, 3, 4, 5, 6, 7, 8, 10]), "tandem repeat": tandem(s),
                  "GC around": np.digitize(around((s == 1) | (s == 2), AROUND), np.arange(0.2, 0.81, 0.1)),
                  "variety of words": np.digitize(variety(s), [0.4, 0.6, 0.8]), "repeated sequence": (np.cumsum(twice)[:-1] > 0).astype(int)}
    return out


def tally(path, refs, known):
    """TRACKS for every place, from reads that are placed for sure."""
    out = {n: np.zeros((len(TRACKS), len(s) + 1), np.float32) for n, s in refs.items()}
    with pysam.AlignmentFile(str(path)) as f:
        for r in f:
            if r.flag & 0xF04 or r.mapping_quality < 20 or r.query_qualities is None or r.reference_name not in refs:
                continue
            x, seq = out[r.reference_name], refs[r.reference_name]
            s, q = gather.CODE[np.frombuffer(r.query_sequence.encode(), np.uint8)], 10 ** (-np.asarray(r.query_qualities, float) / 10)
            p, i = r.reference_start, 0
            for op, n in r.cigartuples:
                if op in (0, 7, 8):
                    x[4, p:p + n] += 1
                    x[3, p:p + n] += q[i:i + n]
                    off = p + np.flatnonzero(s[i:i + n] != seq[p:p + n])
                    x[0, off] += 1
                elif op == 1:
                    x[1, p] += 1
                elif op == 2:
                    x[2, p] += 1
                p += n if op in (0, 2, 3, 7, 8) else 0
                i += n if op in (0, 1, 4, 7, 8) else 0
    return {n: x[:, :-1] * known[n] for n, x in out.items()}


def summary(tracks, places, known):
    """By sequence, context and class: known places, sums of TRACKS, and pairs of reads that err together and that could."""
    rows = {}
    for n, x in tracks.items():
        wrong, depth = x[:3].sum(0), x[4]
        both, could = wrong * np.maximum(wrong - 1, 0), depth * np.maximum(depth - 1, 0)
        for c, names in CONTEXTS.items():
            cls = places[n][c]
            rows[n, c] = np.stack([np.bincount(cls, w, len(names)) for w in (known[n].astype(float), *x, both, could)])
    return rows


def of(archive, folder, label, careful=False):
    """Summary of one source of one run. The careful way leaves out places that may be variants of the sample, as the archive runs do."""
    if archive:
        with pysam.FastxFile(str(folder / "ref.fa")) as f:
            refs = {r.name: gather.CODE[np.frombuffer(r.sequence.upper().encode(), np.uint8)] for r in f}
        with np.load(folder / "known.npz") as z:
            known = {n: z[n] == 1 for n in refs}
    else:
        with pysam.FastxFile(str(folder / "ref.fa")) as f:
            refs = {r.name: gather.CODE[np.frombuffer(r.sequence.upper().encode(), np.uint8)] for r in f}
        data, known, at = np.frombuffer((folder / "mask.bin").read_bytes(), np.uint8), {}, 0
        for n, s in refs.items():
            known[n], at = data[at:at + len(s)] == 1, at + len(s)
    places, total = contexts(refs), None
    for l in label.split("+"):
        x = tally(many.realism.alignment(folder / l), refs, known)
        total = x if total is None else {n: total[n] + x[n] for n in x}
    if not archive:                                     # what no read of the sample covers is no ground for a comparison
        known = {n: known[n] & (total[n][4] > 0) for n in refs}
    if careful:
        # Where a quarter of the reads show the same sort of difference, the sample itself may differ from what is known of it.
        known = {n: known[n] & ~((total[n][:3].max(0) >= 2) & (around(total[n][:3].max(0), 3) * 3 >= 0.25 * total[n][4])) for n in refs}
        total = {n: x * known[n] for n, x in total.items()}
    return summary(total, places, known)


def job(args):
    return of(*args)


def interval(real, made, level=0.90):
    """How far one class stands out from the mean of its own unit in simulated reads, divided by the same in real reads, with an interval
    from leaving out one unit in turn. Both hold events and exposure by unit: (unit, class, 2). Units differ in their mean and in what
    classes they hold, so that plain sums over them would take one for the other."""
    def value(keep):
        r, m = real[keep].sum(0), made[keep].sum(0)
        rate = lambda x: x[:, 0] / np.maximum(x[:, 1], 1e-9)
        whole = (m[:, 0].sum() / m[:, 1].sum()) / (r[:, 0].sum() / r[:, 1].sum())
        due = lambda x: (x[keep][:, :, 1] * (x[keep][:, :, 0].sum(1) / np.maximum(x[keep][:, :, 1].sum(1), 1e-9))[:, None]).sum(0)
        out = lambda x, total: (total[:, 0] + 1e-9) / np.maximum(due(x), 1e-9)
        return np.log(out(made, m) / out(real, r)), whole, rate(r), rate(m), r[:, 0]
    n = len(real)
    middle, whole, a, b, events = value(np.arange(n))
    if n < 3:
        return dict(ratio=np.exp(middle), low=np.full(len(middle), np.nan), high=np.full(len(middle), np.nan), whole=whole, real=a, made=b, events=events)
    left = np.stack([value(np.delete(np.arange(n), i))[0] for i in range(n)])
    half = student.ppf(0.5 + level / 2, n - 1) * np.sqrt((n - 1) / n * ((left - left.mean(0)) ** 2).sum(0))
    return dict(ratio=np.exp(middle), low=np.exp(middle - half), high=np.exp(middle + half), whole=whole, real=a, made=b, events=events)


def compare(real, made):
    """All measures of units of real and simulated reads. A unit is a run, or a stretch of the genome of a single run."""
    out = {}
    for c, names in CONTEXTS.items():
        r, m = (np.stack([x[c] for x in side]) for side in (real, made))        # unit, row, class
        depth = 5
        for i, kind in enumerate((*KINDS, "all errors")):
            pick = (lambda x: x[:, 1:4].sum(1)) if i == 3 else (lambda x: x[:, 1 + i])
            out[c, kind] = interval(np.stack([pick(r), r[:, depth]], 2), np.stack([pick(m), m[:, depth]], 2))
        out[c, "promised"] = interval(np.stack([r[:, 4], r[:, depth]], 2), np.stack([m[:, 4], m[:, depth]], 2))
        # Depth is relative to the mean of its run, so that deep runs do not count more.
        scale = lambda x: np.stack([x[:, depth] / x[:, depth].sum(1, keepdims=True) * x[:, 0].sum(1, keepdims=True), x[:, 0]], 2)
        out[c, "depth"] = interval(scale(r), scale(m))
        out[c, "together"] = tuple(np.maximum(x[:, 6].sum(0), 0) / np.maximum(x[:, 7].sum(0), 1) / np.maximum(x[:, 1:4].sum((0, 1)) / np.maximum(x[:, depth].sum(0), 1), 1e-12) ** 2 for x in (r, m))
    return out


def weak(x, i):
    return x["events"][i] >= FEWEST and (x["ratio"][i] >= FACTOR and x["low"][i] > 1 or x["ratio"][i] <= 1 / FACTOR and x["high"][i] < 1)


def main():
    warnings.filterwarnings("ignore")
    OUT.mkdir(exist_ok=True)
    if sys.argv[1] == "human":
        panel, label = sys.argv[2:4]
        careful = "careful" in sys.argv
        folder = Path("data/panel") / panel
        with ProcessPoolExecutor(2) as pool:
            real, made = pool.map(job, [(False, folder, "half-a+half-b", careful), (False, folder, label, careful)])
        units = sorted({n for n, _ in real})
        units = [n for n in units if real[n, "GC around"][5].sum() > 0 and made[n, "GC around"][5].sum() > 0]
        sides = [[{c: x[n, c] for c in CONTEXTS} for n in units] for x in (real, made)]
        name = f"human-{panel}{'-careful' * careful}"
    else:
        name, label = sys.argv[1:3]
        profile, kind = many.TESTS[name]
        runs = [r["run"] for r in many.parts(profile, kind)[1]]
        if len(sys.argv) > 3:
            runs = sys.argv[3].split(",")
        for r in runs:
            many.write(profile, r, label, f"data/models/{name}.mimik")
        with ProcessPoolExecutor(4) as pool:
            got = list(pool.map(job, [(True, many.HOME / profile / r, l) for l in ("real", label) for r in runs]))
        add = lambda x: {c: sum(v for (_, k), v in x.items() if k == c) for c in CONTEXTS}
        sides, units = ([add(x) for x in got[:len(runs)]], [add(x) for x in got[len(runs):]]), runs
    out = compare(*sides)
    np.save(OUT / f"{name}.npy", dict(out=out, units=units, sides=sides), allow_pickle=True)
    print(name, label, len(units), "units; all errors, simulated to real:", round(float(out["GC around", "all errors"]["whole"]), 2))
    for (c, kind), x in out.items():
        if kind != "together":
            for i, cls in enumerate(CONTEXTS[c]):
                if weak(x, i):
                    print(f"  {c}: {cls:22} {kind:13} real {x['real'][i]:.2e} simulated {x['made'][i]:.2e} relative {x['ratio'][i]:.2f} ({x['low'][i]:.2f} to {x['high'][i]:.2f}) of {x['events'][i]:.0f}")
    print("  errors at one place, times chance, all contexts by run of one letter: real", np.round(out["run of one letter", "together"][0], 1), "simulated", np.round(out["run of one letter", "together"][1], 1), flush=True)


if __name__ == "__main__":
    main()
