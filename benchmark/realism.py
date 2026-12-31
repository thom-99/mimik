"""Can a classifier tell simulated reads from real ones? 0.5 is guessing, 1 is always right.

Every set went through the same mapping. Molecules are described by their sequence, their qualities, their alignment, or all of
it together. A classifier learns on some stretches of the genome and is judged on others, so it never meets the same molecule,
nor one that overlaps it. Only places count where both sets have molecules and most bases can be judged. Otherwise a simulator
that covers a reference evenly would be found out by where its reads lie: pieces of a genome are cut with margins in which no
real read lies. Names, order and file format are never seen. Controls tell what the numbers mean:

real/real      two real runs. No simulator can be asked to do better than this
halves         two random halves of one real run. Must be 0.5, otherwise the test itself is unfair
shuffled       the same molecules with random labels. Must be 0.5, otherwise something leaks
moved quality  real reads whose qualities were shifted along the read. Must be found, otherwise the test is blind

pixi run realism PANEL [TOOL ...]     judge a panel
pixi run realism summary PANEL ...    one verdict for the panels of all genomes of a platform
"""

import hashlib
import json
import sys
import warnings
import zipfile
import zlib
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
import pysam
from scipy.stats import rankdata, t as student

from fidelity import split, together
from provenance import HERE, aside, replace, sha

PANELS = Path("data/panel")
STRETCH = 50_000
MOST = 6000  # molecules of each set, more change the area by less than runs differ
GROUPS = ("sequence", "quality", "alignment", "all")
# An area this much above that of real runs still counts as close. Judged by whole runs, of which some are needed.
MARGIN, LEVEL, FEWEST = 0.05, 0.05, 4
PARTS = 10
CODE = np.full(256, 4, np.uint8)
CODE[[65, 67, 71, 84]] = range(4)


def segments(x, n=PARTS):
    """Means of equal parts of an array, from the first to the last base read."""
    edges = np.linspace(0, len(x), n + 1).astype(int)
    total = np.concatenate([[0.0], np.cumsum(x, dtype=float)])
    return (total[edges[1:]] - total[edges[:-1]]) / np.maximum(1, np.diff(edges))


def describe(read, ref, mask):
    """Numbers for one mate in the order in which it was read, by group."""
    seq = CODE[np.frombuffer(read.query_sequence.encode(), np.uint8)]
    q = np.asarray(read.query_qualities, float)
    n, pos, at = len(seq), read.reference_start, 0
    wrong, known = np.zeros(n, bool), np.zeros(n, bool)
    subs = ins = dels = long_ = events = 0
    clips = [0, 0]
    for i, (op, size) in enumerate(read.cigartuples):
        if op in (0, 7, 8):
            r, ok = ref[pos:pos + size], mask[pos:pos + size]
            bad = (seq[at:at + size] != r) & ok
            wrong[at:at + size] |= bad
            known[at:at + size] = ok
            subs += int(bad.sum())
            pos, at = pos + size, at + size
        elif op == 4:
            clips[i > 0] = size
            at += size
        elif op in (1, 2):
            if mask[max(0, pos - 1)] and mask[min(len(mask) - 1, pos)] and size < 50:
                ins, dels, events = ins + size * (op == 1), dels + size * (op == 2), events + 1
                long_ += size > 1
                wrong[min(at, n - 1)] = True
            pos += size * (op == 2)
            at += size * (op == 1)
        elif op == 5:
            clips[i > 0] += size
    if read.is_reverse:
        seq, q, wrong, known, clips = (3 - seq[::-1].astype(int)) % 5, q[::-1], wrong[::-1], known[::-1], clips[::-1]
    seq = seq.astype(int)
    same = np.concatenate([[0], np.flatnonzero(np.diff(seq)) + 1, [n]])
    runs = np.diff(same)
    pairs = np.bincount(seq[:-1] * 5 + seq[1:], minlength=25)[:24] / max(1, n - 1)
    z = q - q.mean()
    var = (z * z).mean() + 1e-6
    low = np.diff(np.concatenate([[0], (q < np.median(q) - 8).astype(int), [0]]))
    dips = np.flatnonzero(low == -1) - np.flatnonzero(low == 1)
    where, bases = np.flatnonzero(wrong), max(1, int(known.sum()))
    space = np.diff(where)
    sequence = [n, *np.bincount(seq, minlength=5)[:4] / n, *pairs, runs.max(), runs[runs >= 3].sum() / n]
    quality = [q.mean(), var ** 0.5, q.min(), *np.quantile(q, (0.05, 0.25, 0.5, 0.75, 0.95)), *[(z[k:] * z[:-k]).mean() / var if n > k + 1 else 0 for k in (1, 2, 4, 8, 16, 32)],
               np.abs(np.diff(q)).mean(), len(dips), dips.max() if len(dips) else 0, len(np.unique(q)), *segments(q)]
    alignment = [subs / bases, ins / bases, dels / bases, events / bases, long_, *clips, len(where), (space < 5).mean() if len(space) else -1, space.max() if len(space) else n,
                 np.median(space) if len(space) else n, *segments(wrong)]
    link = [q[where].mean() if len(where) else -1, q[where].min() if len(where) else -1, q[where].mean() - q.mean() if len(where) else 0, (q[where] < np.quantile(q, 0.1)).mean() if len(where) else -1,
            (10 ** (-q / 10)).sum() / n, np.corrcoef(segments(q), segments(wrong))[0, 1] if len(where) and q.std() > 0 else 0]
    return sequence, quality, alignment, link


def alignment(folder):
    """The mapped reads of a set. Older sets hold them as text."""
    return next((p for p in (Path(folder) / "map.bam", Path(folder) / "map.sam") if p.exists()), Path(folder) / "map.bam")


def digest(arrays):
    code = hashlib.sha256()
    for name, x in arrays.items():
        code.update(f"{name} {x.dtype} {x.shape} ".encode() + x.tobytes())
    return code.hexdigest()


def load(folder, ref, mask, paired):
    """Features of all molecules and where they lie. They are kept beside the alignment until anything they come from changes."""
    source, kept = alignment(folder), folder / "features.npz"
    origin = f"{source.name} {source.stat().st_size} {source.stat().st_mtime_ns} {sha(HERE / 'realism.py')} {digest(ref)} {digest(mask)} {paired}"
    if kept.exists():
        try:
            with np.load(kept) as z:
                if str(z["origin"]) == origin:
                    return [z[g] for g in "abcd"], z["place"]
        except (OSError, EOFError, ValueError, KeyError, zipfile.BadZipFile, zlib.error):
            print(f"{kept} is damaged and is made again", flush=True)
    groups, place = measure(source, ref, mask, paired)
    replace(kept, lambda p: np.savez(p, origin=origin, place=place, **dict(zip("abcd", groups))))
    return groups, place


def measure(source, ref, mask, paired):
    rows, place, open_ = [], [], {}
    names = list(ref)
    with pysam.AlignmentFile(str(source)) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.query_qualities is None or r.query_length < 30:
                continue
            part = describe(r, ref[r.reference_name], mask[r.reference_name])
            if not paired:
                group, ends = [part], (r.reference_start, r.reference_end)
                extra = []
            elif (mate := open_.pop(r.query_name, None)) is None:
                open_[r.query_name] = r.is_read2, part, r.reference_name, r.reference_start, r.reference_end
                continue
            else:
                if mate[2] != r.reference_name or mate[0] == r.is_read2:
                    continue
                group = [part, mate[1]] if mate[0] else [mate[1], part]
                ends = min(mate[3], r.reference_start), max(mate[4], r.reference_end)
                extra = [ends[1] - ends[0]]
            rows.append([np.concatenate([g[k] for g in group] + ([extra] if k == 2 else [])) for k in range(4)])
            place.append((names.index(r.reference_name), *ends, int(100 * mask[r.reference_name][ends[0]:ends[1]].mean())))
    return [np.nan_to_num(np.array([x[k] for x in rows], np.float32)) for k in range(4)], np.array(place)


def folds(places, sizes, k=5, stretch=STRETCH):
    """Which fold each molecule belongs to, and whether it reaches into a stretch of another fold. Neighbouring stretches differ."""
    offset = np.concatenate([[0], np.cumsum([-(-s // stretch) for s in sizes])])
    first, last = offset[places[:, 0]] + places[:, 1] // stretch, offset[places[:, 0]] + (places[:, 2] - 1) // stretch
    # Long reads need longer stretches than short ones, so blocks of stretches form a fold.
    block = max(1, int(np.ceil(np.quantile(places[:, 2] - places[:, 1], 0.95) * 4 / stretch)))
    return (first // block) % k, (first // block) != (last // block), first // block


def models(seed):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return dict(trees=HistGradientBoostingClassifier(max_iter=150, learning_rate=0.08, random_state=seed), linear=make_pipeline(StandardScaler(), LogisticRegression(max_iter=300, alpha=10)))


def areas(score, label):
    """The bootstrap changes weights, but never the order of scores or which scores tie."""
    _, group = np.unique(score, return_inverse=True)
    negative, positive = label == 0, label == 1

    def weighted(weight=None):
        w = np.ones(len(group)) if weight is None else weight
        zero, one = np.bincount(group, w * negative), np.bincount(group, w * positive)
        below = np.cumsum(zero) - zero
        return float(((below + zero / 2) * one).sum() / max(1e-12, zero.sum() * one.sum()))

    return weighted


def area(score, label, weight=None):
    """Probability that a molecule of the second set gets the higher score. Ties count half."""
    return areas(score, label)(weight)


def alike(a, b, least=50):
    """Which molecules of two sets lie where both have some and at least half of the bases can be judged."""
    def groups(p):
        # Index each contig once, keeping the original row numbers for the masks.
        ids = p[:, 0]
        order = np.argsort(ids, kind="stable")
        cuts = np.flatnonzero(np.diff(ids[order])) + 1
        return {ids[i[0]]: i for i in np.split(order, cuts) if len(i)}

    keep = [np.zeros(len(p), bool) for p in (a, b)]
    middle = [p[:, 1:3].mean(1) for p in (a, b)]
    x, y = groups(a), groups(b)
    for c in x.keys() & y.keys():
        rows = x[c], y[c]
        ends = [np.quantile(m[i], (0.01, 0.99)) for m, i in zip(middle, rows)]
        low, high = max(z[0] for z in ends), min(z[1] for z in ends)
        for k, m, p, i in zip(keep, middle, (a, b), rows):
            k[i] = (m[i] >= low) & (m[i] <= high) & (p[i, 3] >= least)
    return keep


def pick(set_, group):
    return np.concatenate(set_, 1) if group == "all" else set_[GROUPS.index(group)]


def tell(a, b, sizes, group="all", seed=1, shuffled=False, repeats=200, judge=None):
    """Area under the curve for two sets, the better of two kinds of classifier chosen without looking at the judged part, and
    its 95% interval from drawing whole blocks of the genome again. Every fifth of the genome is judged in turn, or, if `judge`
    marks contigs, only those, and the classifier learns from the others."""
    (xa, pa), (xb, pb) = [([g[k] for g in x], p[k]) for (x, p), k in zip((a, b), alike(a[1], b[1]))]
    rng = np.random.default_rng(seed)
    n = min(len(pa), len(pb), MOST)
    keep = [np.sort(rng.permutation(len(p))[:n]) for p in (pa, pb)]
    x, places = np.concatenate([pick(xa, group)[keep[0]], pick(xb, group)[keep[1]]]), np.concatenate([pa[keep[0]], pb[keep[1]]])
    y = np.repeat([0, 1], n)
    if shuffled:
        y = rng.permutation(y)
    fold, across, block = folds(places, sizes)
    if judge is not None:
        fold, across = np.where(np.asarray(judge)[places[:, 0]], 5, fold), np.zeros(len(y), bool)
    out, used = np.full(len(y), np.nan), []
    for f in range(5) if judge is None else [5]:
        i, j = np.flatnonzero((fold != f) & ~across), np.flatnonzero((fold == f) & ~across)
        inner = fold[i] == min(set(fold[i]))
        score = {}
        for name, m in models(seed).items():
            m.fit(x[i][~inner], y[i][~inner])
            score[name] = area(m.predict_proba(x[i][inner])[:, 1], y[i][inner])
        best = max(score, key=score.get)
        used.append(best)
        p = models(seed)[best].fit(x[i], y[i]).predict_proba(x[j])[:, 1]
        # Scores of different folds are compared by their rank within the fold. Equal scores share a rank, or their order would tell.
        out[j] = rankdata(p) / len(p)
    ok = ~np.isnan(out)
    out, y, block = out[ok], y[ok], block[ok]
    blocks, index = np.unique(block, return_inverse=True)
    weighted = areas(out, y)
    draws = [weighted(np.bincount(rng.integers(0, len(blocks), len(blocks)), minlength=len(blocks))[index].astype(float)) for _ in range(repeats)]
    return dict(auc=weighted(), low=float(np.quantile(draws, 0.025)), high=float(np.quantile(draws, 0.975)), molecules=int(n), blocks=len(blocks), classifier=max(set(used), key=used.count))


def halves(set_, seed=1):
    x, p = set_
    order = np.random.default_rng(seed).permutation(len(p))
    parts = order[: len(p) // 2], order[len(p) // 2:]
    return [([g[np.sort(i)] for g in x], p[np.sort(i)]) for i in parts]


def shifted(source, target):
    """Real reads whose qualities moved half a read further. Every quality value stays, their link to errors is gone."""
    with pysam.AlignmentFile(str(source)) as a, pysam.AlignmentFile(str(target), "w", template=a) as b:
        for r in a:
            if not r.is_secondary and not r.is_supplementary and r.query_qualities is not None:
                q = list(r.query_qualities)
                r.query_qualities = q[len(q) // 2:] + q[: len(q) // 2]
                b.write(r)


def panel(name, tools=()):
    warnings.filterwarnings("ignore")
    root = PANELS / name
    info = json.loads((root / "panel.json").read_text())
    with pysam.FastxFile(str(root / "ref.fa")) as f:
        text = {r.name: r.sequence.upper() for r in f}
    ref = {n: CODE[np.frombuffer(s.encode(), np.uint8)] for n, s in text.items()}
    data, mask = np.frombuffer((root / "mask.bin").read_bytes(), np.uint8) if (root / "mask.bin").exists() else None, {}
    for n, s in ref.items():
        mask[n], data = (data[:len(s)] == 1, data[len(s):]) if data is not None else (np.ones(len(s), bool), None)
    sizes, paired = [len(s) for s in ref.values()], info["preset"] == "sr"
    simulated = [*info["baselines"], *sorted(p.name for p in root.glob("candidate-*") if "@" not in p.name)]
    simulated = [n for n in simulated if (root / n / "map.sam").exists() and (not tools or n.removeprefix("candidate-").rsplit("-", 1)[0] in tools)]
    book = json.loads(Path(__file__).with_name("manifest.json").read_text())
    judged, calibration, _ = split(info["real"], book["runs"] + [dict(run=r[0], part=r[3]) for d in book["draws"].values() for r in d["runs"]])
    first = judged[0]
    (root / "moved").mkdir(exist_ok=True)
    shifted(root / first / "map.sam", root / "moved/map.sam")
    names = [*info["real"], *simulated, "moved"]
    with ProcessPoolExecutor(4) as pool:
        sets = dict(zip(names, pool.map(load, [root / n for n in names], *([x] * len(names) for x in (ref, mask, paired)))))
    moved = sets["moved"]
    out = []

    def add(kind, a, b, x, y, groups=GROUPS, **more):
        for g in groups:
            out.append(dict(kind=kind, a=a, b=b, features=g, **tell(x, y, sizes, g, **more)))
            print(kind, a, b, g, f"{out[-1]['auc']:.3f} ({out[-1]['low']:.3f} to {out[-1]['high']:.3f})", out[-1]["classifier"], flush=True)
    one, two = halves(sets[first])
    add("halves", first, first, one, two)
    add("moved quality", first, "moved", sets[first], moved)
    for a, b in product(calibration, judged):
        add("real/real", a, b, sets[a], sets[b], GROUPS if len(calibration) < 3 else ("all",))
    for s, r in product(simulated, judged):
        add("simulated", s, r, sets[s], sets[r], GROUPS if r == first else ("all",))
    if simulated:
        add("shuffled", first, simulated[-1], sets[first], sets[simulated[-1]], shuffled=True)
    aside(root / "realism.json", "judged again")
    (root / "realism.json").write_text(json.dumps(out, indent=1))
    return out


def closer(tables, tool, margin=MARGIN, level=LEVEL):
    """Is a tool as hard to tell from the judged runs as other real runs are? For every judged run, the mean area of the tool
    minus the mean area of the calibration runs of the same genome. Judged runs are the units, and every run is left out once.
    `tables` holds the rows of one panel for each genome."""
    ours, theirs = [], []
    for rows in tables:
        rows = [r for r in rows if r["features"] == "all"]
        judged = sorted({r["b"] for r in rows if r["kind"] == "simulated"})
        others = sorted({r["a"] for r in rows if r["kind"] == "real/real"})
        real = {(r["a"], r["b"]): r["auc"] for r in rows if r["kind"] == "real/real"}
        ours += [np.mean([r["auc"] for r in rows if r["kind"] == "simulated" and r["b"] == j and r["a"].removeprefix("candidate-").rsplit("-", 1)[0] == tool]) for j in judged]
        theirs.append([[real[c, j] for j in judged] for c in others])
    if not any(theirs):
        return dict(verdict="description", why="no other real run to compare with", mean=float(np.mean(ours)), real=None)
    theirs, ours = together(theirs), np.array(ours)
    if min(theirs.shape) < FEWEST:
        return dict(verdict="inconclusive", why=f"{theirs.shape[1]} judged and {theirs.shape[0]} calibration runs, {FEWEST} of each are needed", mean=float(ours.mean()), real=float(np.nanmean(theirs)))

    def value(a, b):
        some = (~np.isnan(b)).any(0)
        return (a[some] - np.nanmean(b[:, some], 0)).mean()
    spread = lambda x: (len(x) - 1) / len(x) * ((x - x.mean()) ** 2).sum()
    x = spread(np.array([value(np.delete(ours, j), np.delete(theirs, j, 1)) for j in range(len(ours))]))
    y = spread(np.array([value(ours, np.delete(theirs, i, 0)) for i in range(len(theirs))]))
    df = (x + y) ** 2 / max(1e-300, x * x / (len(ours) - 1) + y * y / (len(theirs) - 1))
    middle, half = value(ours, theirs), student.ppf(1 - level, df) * np.sqrt(x + y)
    verdict = "as close" if middle + half < margin else "further" if middle - half > margin else "inconclusive"
    return dict(verdict=verdict, extra=float(middle), low=float(middle - half), high=float(middle + half), mean=float(ours.mean()), real=float(np.nanmean(theirs)), runs=list(theirs.shape[::-1]))


def sound(rows):
    """Whether the controls came out as they must. A result counts only then."""
    bad = [f"{r['kind']} {r['features']}: {r['auc']:.3f}" for r in rows if r["kind"] in ("halves", "shuffled") and not r["low"] - 0.02 <= 0.5 <= r["high"] + 0.02]
    # Shifted qualities can only be seen where qualities and errors are looked at together, or where quality falls along the read.
    bad += [f"moved quality all: {r['auc']:.3f}" for r in rows if r["kind"] == "moved quality" and r["features"] == "all" and r["low"] < 0.6]
    return bad


def summary(names):
    """Verdicts over the panels of all genomes of a platform."""
    tables = [json.loads((PANELS / n / "realism.json").read_text()) for n in names]
    failed = [f"{n}: {x}" for n, t in zip(names, tables) for x in sound(t)]
    tools = sorted({r["a"].removeprefix("candidate-").rsplit("-", 1)[0] for t in tables for r in t if r["kind"] == "simulated"})
    lines = ["| Tool | Area, tool against real | Area, real against real | Further away than a real run by (90% interval) | Verdict |", "|---|---:|---:|---|---|"]
    for t in tools:
        c = closer(tables, t)
        lines.append(f"| {t} | {c['mean']:.3f} | {'-' if c['real'] is None else f"{c['real']:.3f}"} | " + (f"{c['extra']:+.3f} ({c['low']:+.3f} to {c['high']:+.3f})" if "extra" in c else c["why"]) + f" | {c['verdict']} |")
    return "\n".join([*lines, "", "Controls hold" if not failed else "Controls fail, so nothing above counts: " + "; ".join(failed)])


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        print(summary(sys.argv[2:]))
    else:
        panel(sys.argv[1], sys.argv[2:])
        print(summary(sys.argv[1:2]))
