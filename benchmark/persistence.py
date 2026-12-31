"""Does a molecule keep its character from end to end? See reports/PERSISTENCE.md. python persistence.py PROFILE [alone] LABEL ..."""

import sys
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pysam
from scipy.stats import rankdata, t as student
from sklearn.linear_model import PoissonRegressor

import gather
import many

SHORTEST, EDGE, WINDOW, NEAR, MOST = 4500, 200, 100, 100, 1500
ERRORS = "deletions", "insertions", "substitutions", "clustered"
COLUMNS = "bases", "quality", "uneven", "gc", "runs", "promised", *ERRORS       # of one third
SOFT = "quality", "uneven", "uneven beyond quality"


def events(read, seq, known):
    """Places of deletions, insertions and substitutions where the sample is known, with what is read there."""
    s, q = gather.CODE[np.frombuffer(read.query_sequence.encode(), np.uint8)], np.asarray(read.query_qualities, float)
    blocks = list(gather.steps(read))
    at = np.concatenate([np.arange(i, i + n) for i, _, n in blocks])
    on = np.concatenate([np.arange(p, p + n) for _, p, n in blocks])
    off = (s[at] != seq[on]) & known[on]
    gaps, more, p = {}, {}, read.reference_start
    for op, n in read.cigartuples:
        if op == 2 and known[p:p + n].all():
            gaps[p] = n
        if op == 1 and known[p - 1:p + 1].all():
            more[p] = n
        p += n if op in (0, 2, 3, 7, 8) else 0
    return q, at, on, (gaps, more, dict(zip(on[off].tolist(), s[at[off]].tolist())))


def thirds(read, found, seq, runs, known, common):
    """COLUMNS for every third of a molecule in reading direction, and the variance of the means of 1,000 bases over all of it. Errors that
    are in `common` do not count."""
    q, at, on, kinds = found
    kinds = [np.array([p for p, what in x.items() if (read.reference_name, i, p, what) not in common], int) for i, x in enumerate(kinds)]
    every = np.sort(np.concatenate(kinds))
    kinds.append(every[1:][np.diff(every) <= NEAR])
    cuts = np.linspace(read.reference_start + EDGE, read.reference_end - EDGE, 4).astype(int)
    out = np.zeros((3, len(COLUMNS)))
    for k, (a, b) in enumerate(zip(cuts, cuts[1:])):
        some = slice(*np.searchsorted(on, (a, b)))
        x, where = q[at[some]], on[some]
        sure = known[where]
        w = x[:len(x) // WINDOW * WINDOW].reshape(-1, WINDOW).mean(1)
        out[k] = [sure.sum(), x.mean(), w.std(), np.isin(seq[where], (1, 2)).mean(), (runs[where] >= 4).mean(), (10 ** (-x[sure] / 10)).sum(), *(((e >= a) & (e < b)).sum() for e in kinds)]
    w = q[:len(q) // 1000 * 1000].reshape(-1, 1000).mean(1)
    return (out[::-1] if read.is_reverse else out), w.var()


def table(job):
    """Molecules of one run and source: thirds, variance of window means, length. With `alone` an error counts only if no other molecule
    shows the same at that place, as a second strain or a repeat would."""
    profile, run, label, alone = job
    folder = many.HOME / profile / run
    with pysam.FastxFile(str(folder / "ref.fa")) as f:
        ref = {r.name: gather.CODE[np.frombuffer(r.sequence.upper().encode(), np.uint8)] for r in f}
    runs = {n: gather.stretches(s) for n, s in ref.items()}
    known = np.load(folder / "known.npz")
    known = {n: known[n].astype(bool) for n in known.files}
    rows, spread, sizes, reads, often = [], [], [], [], Counter()
    with pysam.AlignmentFile(str(many.realism.alignment(folder / label))) as f:
        for r in f:
            if r.flag & 0xF04 or r.mapping_quality < 20 or r.query_qualities is None or r.reference_length < SHORTEST or r.reference_name not in known:
                continue
            reads.append((r, events(r, ref[r.reference_name], known[r.reference_name])))
            often.update((r.reference_name, i, p, what) for i, x in enumerate(reads[-1][1][3]) for p, what in x.items())
            if len(reads) >= MOST:
                break
    common = {k for k, n in often.items() if n > 1} if alone else set()
    for r, found in reads:
        n = r.reference_name
        x, v = thirds(r, found, ref[n], runs[n], known[n], common)
        if x[:, 0].min() >= 500:
            rows.append(x), spread.append(v), sizes.append(r.reference_length)
    return np.array(rows), np.array(spread), np.array(sizes, float)


def rest(y, x):
    """What is left of the ranks of y after a straight line in x."""
    x = np.column_stack([np.ones(len(y)), *(rankdata(c) for c in x.T)])
    y = rankdata(y)
    return y - x @ np.linalg.lstsq(x, y, rcond=None)[0]


def beyond(y, by, bins=20):
    """y minus its median among molecules with about the same value of `by`."""
    group = np.minimum((rankdata(by) - 1) * bins // len(by), bins - 1)
    return y - np.array([np.median(y[group == g]) if (group == g).any() else 0 for g in range(bins)])[group.astype(int)]


def shared(count, extra):
    """How much more counts of the first and the last third exceed what is expected together than by chance."""
    mean = []
    for k in (0, 2):
        x = (extra[k] - extra[k].mean(0)) / np.maximum(extra[k].std(0), 1e-9)
        mean.append(PoissonRegressor(alpha=1e-3, max_iter=500).fit(x, count[k]).predict(x))
    return float(((count[0] - mean[0]) * (count[2] - mean[1])).mean() / (mean[0] * mean[1]).mean())


def measure(data):
    """What lasts from the first third to the last, by characteristic."""
    x, _, size = data
    of = {c: x[:, :, i].T for i, c in enumerate(COLUMNS)}
    length = np.log(size)
    side = [np.column_stack([length, of["gc"][k], of["runs"][k]]) for k in range(3)]
    link = lambda a: float(np.corrcoef(rest(a[0], np.hstack([side[0], side[2]])), rest(a[2], np.hstack([side[0], side[2]])))[0, 1])
    uneven = np.log(of["uneven"] + 0.05)
    out = {"quality": link(of["quality"]), "uneven": link(uneven), "uneven beyond quality": link([beyond(uneven[k], of["quality"][k]) for k in range(3)])}
    for e in ERRORS:
        plain = [np.column_stack([np.log(of["bases"][k]), side[k]]) for k in range(3)]
        out[e] = shared(of[e], plain)
        promise = [np.log(of["promised"][k] + 1e-3) for k in range(3)]
        out[e + " beyond quality"] = shared(of[e], [np.column_stack([plain[k], promise[k], promise[k] ** 2]) for k in range(3)])
    return out


def interval(d, level=0.90):
    """Mean over runs with an interval from leaving out one run in turn."""
    d = np.asarray(d, float)
    n = len(d)
    left = np.array([np.delete(d, i).mean() for i in range(n)])
    half = student.ppf(0.5 + level / 2, n - 1) * np.sqrt((n - 1) / n * ((left - left.mean()) ** 2).sum())
    return d.mean(), d.mean() - half, d.mean() + half


def main():
    warnings.filterwarnings("ignore")
    alone = "alone" in sys.argv
    profile, *labels = [x for x in sys.argv[1:] if x != "alone"]
    test = many.TESTS[profile]
    runs = [r["run"] for r in many.parts(profile, test[1] if test[0] == profile else test[0])[1]]
    runs = [r for r in runs if all(many.realism.alignment(many.HOME / profile / r / l).exists() for l in ("real", *labels))]
    jobs = [(profile, r, l, alone) for l in ("real", *labels) for r in runs]
    with ProcessPoolExecutor(4) as pool:
        data = dict(zip(((l, r) for _, r, l, _ in jobs), pool.map(table, jobs)))
    np.save(many.HOME.parent / f"persistence-{profile}{'-alone' * alone}.npy", data, allow_pickle=True)
    found = {k: measure(v) for k, v in data.items()}
    print(profile, len(runs), "runs, molecules:", [len(data["real", r][0]) for r in runs])
    print(f"{'lasts from first to last third':32} {'real':>6} " + " ".join(f"{l:>28}" for l in labels))
    for c in found["real", runs[0]]:
        real = np.array([found["real", r][c] for r in runs])
        cells = []
        for l in labels:
            m, lo, hi = interval(np.array([found[l, r][c] for r in runs]) - real)
            cells.append(f"{real.mean() + m:6.3f} ({lo:+.3f} to {hi:+.3f}){'*' if hi < 0 and -m >= 0.3 * abs(real.mean()) else '+' if lo > 0 else ' '}")
        print(f"{c:32} {real.mean():6.3f} " + " ".join(f"{x:>28}" for x in cells))


if __name__ == "__main__":
    main()
