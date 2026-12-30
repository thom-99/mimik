"""Every simulated experiment gets a run character of its own, instead of the average of all runs.

Sequencing runs differ, and what differs hangs together: a run with poorer reads also has more errors. The character of a run is
a handful of numbers, measured against all training runs together: how the share of good and poor reads is tilted, how lengths or
fragments are, and how many errors reads hold beyond what their quality tells. A new character is the average run plus a random
blend of the distances of the training runs from it. The blend is drawn once for each experiment, so everything moves together
as it does between real runs, with the same variances and correlations. The network is shared and nothing is trained.

python benchmark/character.py measure PROFILE MODEL              the characters of the training runs
python benchmark/character.py store PROFILE MODEL                write them into a model, for `mimik dna --vary-run`
python benchmark/character.py draw PROFILE MODEL LABEL N         N experiments, each with its own character and seed
python benchmark/character.py copy PROFILE MODEL                 experiments with the character of every run, to test the idea
python benchmark/character.py judge PROFILE LABEL OTHER          which of two ways predicts unseen runs better
python benchmark/character.py loo PROFILE                        every run predicted from the others, without any simulation

Runs of many.py lie on genomes of their own. For them, `loo`, `measure` and `store` take PROFILE:KIND, such as miseq:"whole scale".
PROFILE:KIND:FOLDER takes the runs that a folder of data/train lists in its runs.json.
"""

import gzip
import json
import sys

import numpy as np

import anatomy
from anatomy import HOME
from portrait import Set, names, shares, stats, sums, windows

GROUPS, LEVELS, SPANS, INSERTS = 16, 32, 8, 16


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


def bent(table, change, usual):
    """The histogram of a model after such a change."""
    usual = usual / usual.sum()
    rank = np.cumsum(usual) - usual / 2
    new = table * np.exp((2 * rank - 1) * change[0] + (2 * rank - 1) ** 2 * change[1])
    return new * table.sum() / new.sum()


def fitted(level, share, one, two, rounds=30):
    """Joint weights of both mates' levels, [fragment group][level 1][level 2], with these sums for each mate over all fragments.
    Both mates vary together, so changing one after the other would count what they share twice."""
    level = level.copy()
    for _ in range(rounds):
        level *= (one / np.maximum(1e-12, np.einsum("s,sab->a", share, level)))[None, :, None]
        level *= (two / np.maximum(1e-12, np.einsum("s,sab->b", share, level)))[None, None, :]
    return level


# Middle numbers of errors of the classes of a read, see CLEAN in src/illumina/mod.rs.
CLASSES = 10
ERRORS = np.array([0, 1, 2, *(1.5 * 2.0 ** np.arange(1, CLASSES - 2))])


def crowded(clean, factor):
    """Classes of reads with `factor` times as many errors in all. Where classes say how many errors a read gets, no other table
    can change that. Every level of quality is tilted alike, so better reads stay better."""
    tilted = lambda s: (lambda x: x / x.sum(1, keepdims=True))(clean * np.exp(s * np.log1p(ERRORS)))
    wanted, low, high = factor * (clean / clean.sum(1, keepdims=True) @ ERRORS).sum(), -3.0, 3.0
    for _ in range(50):
        middle = (low + high) / 2
        low, high = (middle, high) if (tilted(middle) @ ERRORS).sum() < wanted else (low, middle)
    return tilted(low)


EVEN = 0.03  # usual standard deviation of the GC share between places of 1 kb of one microbe


def leaning(depth, gc, own=False):
    """Change of the logarithm of depth with the GC share, by weighted least squares over places of 1 kb. Runs on genomes of their
    `own` cover any share, but each a narrow range of it. The less a genome varies the less it tells, so its slope is drawn to none."""
    ok = np.isfinite(gc)
    bins = np.arange(0.1, 0.9, 0.02) if own else np.arange(0.3, 0.66, 0.05)
    at = np.searchsorted(bins, gc[ok])
    n, total, middle = np.bincount(at, minlength=len(bins) + 1), np.bincount(at, depth[ok], len(bins) + 1), np.bincount(at, gc[ok], len(bins) + 1)
    use = (n >= 20) & (total > 0)
    if use.sum() < 3:
        return 0.0
    trust = 1 / (1 + (EVEN / np.std(gc[ok])) ** 2) if own else 1
    return trust * float(np.polyfit(middle[use] / n[use], np.log(total[use] / n[use]), 1, w=np.sqrt(n[use]))[0])


def alone(args):
    """A run on the genome of its own sample. Coverage counts on the longest sequence only, as plasmids have copies of their own."""
    import many
    import pysam
    import zlib
    profile, kind, run, amount = args
    paired, folder = many.gather.KINDS[profile][2], HOME / f"{profile}-{kind.replace(' ', '-')}" / run
    ref, known = many.genome(run)
    if not (folder / "map.sam").exists():
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in ref.items()))
        got = sorted(many.molecules(many.home(run) / "map.bam", paired), key=lambda m: zlib.crc32(b"character " + m[0].split(None, 1)[0].encode()))
        got = [tuple(map(many.usual, m)) if profile in many.gather.VALUES else m for m in got[:amount]]
        many.align(folder, many.gather.preset(profile), "ref.fa", many.fastq(folder, "r", got), "map.sam")
    ref, known = {n: anatomy.CODE[np.frombuffer(s.encode(), np.uint8)] for n, s in ref.items()}, {n: x == 1 for n, x in known.items()}
    rows, at = anatomy.rows(folder, ref, known, paired), 0
    main = max(ref, key=lambda n: len(ref[n]))
    for n, s in ref.items():
        size = max(0, len(s) // anatomy.DEPTH - 1)
        if n == main:
            depth, gc = rows["depth"][at:at + size], shares({n: s})
        at += size
    return Set(profile, run, {**rows, "depth": depth}, sums(known)), leaning(depth, gc, own=True)


def gathered(profile, kind, amount=30_000, folder=None):
    """The training runs of a model of many.py and how their coverage follows GC. All give as many molecules."""
    import many
    from concurrent.futures import ProcessPoolExecutor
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


def known(name):
    """Characters of the training runs of a model, or of all runs at hand where none is marked as one."""
    profile, kind, folder = (name.split(":") + ["", ""])[:3]
    if kind:
        sets, lean = gathered(profile, kind, folder=folder)
        return characters(profile, list(sets), sets=sets, lean=lean)
    real = names(profile, "mimik")[0]
    return characters(profile, [r for r in real if r.startswith("train-")] or real)


def characters(profile, runs, pool=None, sets=None, lean=None):
    """One row of numbers for every run, measured against the runs in `pool`."""
    pool = pool or runs
    sets = sets or {n: Set(profile, n) for n in {*runs, *pool}}
    paired, mates = next(iter(sets.values())).paired, (1, 2) if next(iter(sets.values())).paired else (1,)
    n, size = (LEVELS, "insert") if paired else (GROUPS, "length")
    every = lambda f, m: np.concatenate([getattr(sets[p], f)[(sets[p].mate == m) & np.isfinite(getattr(sets[p], f))] for p in pool])
    edges, sizes = {m: cuts(every("quality", m), n) for m in mates}, np.quantile(every(size, 1), np.arange(1, 40) / 40)
    hist = lambda x, e: np.bincount(np.searchsorted(e, x, "right"), minlength=len(e) + 1).astype(float)
    usual = {m: hist(every("quality", m), edges[m]) for m in mates}
    long_ = hist(every(size, 1), sizes)
    # Errors that a read of each quality usually holds.
    rate = {}
    for m in mates:
        g = np.concatenate([np.searchsorted(edges[m], sets[p].quality[sets[p].mate == m], "right") for p in pool])
        known = np.bincount(g, np.concatenate([sets[p].known[sets[p].mate == m] for p in pool]), n)
        rate[m] = {k: np.bincount(g, np.concatenate([getattr(sets[p], k)[sets[p].mate == m] for p in pool]), n) / np.maximum(1, known) for k in ("subs", "ins", "dels")}
    if lean is None:
        gc = windows(profile)
        lean = {p: leaning(sets[p].depth, gc) for p in sets}
    out = {}
    for r in runs:
        s, row = sets[r], []
        for m in mates:
            row += [*bend(hist(s.quality[s.mate == m], edges[m]), usual[m])]
        x = getattr(s, size)[(s.mate == 1) & np.isfinite(getattr(s, size))]
        row += [*bend(hist(x, sizes), long_)]
        for k in ("subs", "ins", "dels"):
            expected = sum((s.known[s.mate == m] * rate[m][k][np.searchsorted(edges[m], s.quality[s.mate == m], "right")]).sum() for m in mates)
            row.append(np.log((getattr(s, k).sum() + 1) / (expected + 1)))
        if paired:
            row.append(lean[r] - np.mean([lean[p] for p in pool]))
        out[r] = np.array(row)
    return out


def titles(paired):
    return [*(["quality 1 slope", "quality 1 curve", "quality 2 slope", "quality 2 curve", "fragment slope", "fragment curve"] if paired else ["quality slope", "quality curve", "length slope", "length curve"]),
            "substitutions", "insertions", "deletions", *(["GC and depth"] if paired else [])]


def fresh(known, rng):
    """The character of a run that nobody has seen. Mean and covariance are those of the training runs, a little wider because both
    were estimated from few runs. Every relationship between characteristics is kept, as only whole runs are blended. No characteristic
    goes further beyond the training runs than half their range, because nothing is known out there. `loo` compares such rules."""
    x = np.array(list(known.values()))
    n, low, high = len(x), x.min(0), x.max(0)
    room = (high - low) / 2 + 1e-9
    while True:
        y = x.mean(0) + rng.normal(0, np.sqrt((1 + 1 / n) / (n - 1)), n) @ (x - x.mean(0))
        if ((y >= low - room) & (y <= high + room)).all():
            return y


def dress(model, character):
    """A model with this character. Only its small tables change."""
    p, c = model["profile"], np.asarray(character)
    table = lambda k, *shape: np.array(p[k], float).reshape(*shape)
    if p["platform"] == "illumina":
        level, insert = table("level", INSERTS, LEVELS, LEVELS), table("insert", -1)
        share = np.bincount(np.minimum(np.arange(len(insert)) // 100, INSERTS - 1), insert, INSERTS)
        level, share = level / level.sum((1, 2), keepdims=True), share / share.sum()
        one, two = np.einsum("s,sab->a", share, level), np.einsum("s,sab->b", share, level)
        p["level"] = fitted(level, share, bent(one, c[0:2], one), bent(two, c[2:4], two)).ravel().tolist()
        gc = np.array(p["gc"], float) * np.exp(c[9] * (np.arange(101) / 100 - 0.45))
        p["gc"] = (gc / gc.max()).tolist()
        p["insert"] = bent(insert, c[4:6], insert).tolist()
        if p.get("exact"):
            p["clean"] = crowded(table("clean", -1, CLASSES), float(np.exp(c[6]))).ravel().tolist()
        else:
            p["lift"] = [x * float(np.exp(c[6])) for x in p["lift"]]
        for k, by in (("ins", c[7]), ("del", c[8])):
            p[k] = np.minimum(np.array(p[k], float) * np.exp(by), 0.5).tolist()
    else:
        groups, lengths, odds = table("groups", SPANS, GROUPS), table("lengths", -1), table("odds", 10, -1)
        usual = groups.sum(0)
        p["groups"] = np.stack([bent(g, c[0:2], usual) for g in groups]).ravel().tolist()
        p["lengths"] = bent(lengths, c[2:4], lengths).tolist()
        exact, called = OUTCOMES
        odds[:, exact + 1:called] *= np.exp(c[5])
        odds[:, FOREIGN:] *= np.exp(c[5])
        odds[:, :exact] *= np.exp(c[6])
        odds[:, called + 1] *= np.exp(c[4])
        p["odds"] = odds.ravel().tolist()
    return model


# Outcomes of a run (net.rs, PARTS): shorter ones, `exact`, longer ones, from `called` on the right base and the wrong one, and from
# FOREIGN on one or more extra bases behind it.
OUTCOMES, FOREIGN = (3, 7), 12


def read(path):
    with gzip.open(path) as f:
        return json.load(f)


def write(model, path):
    path.write_bytes(gzip.compress(json.dumps(model).encode(), 6, mtime=0))
    return path


def draw(profile, source, label, n, runs=None):
    from pathlib import Path
    real, _ = names(profile, "mimik")
    learned = characters(profile, runs or [r for r in real if r.startswith("train-")] or real)
    folder = HOME / profile / "models"
    folder.mkdir(exist_ok=True)
    for i in range(1, int(n) + 1):
        model = write(dress(read(Path(source)), fresh(learned, np.random.default_rng([i, 7]))), folder / f"{label}-{i}.mimik")
        anatomy.simulate(profile, label, model, i)
        print(profile, label, i, len(anatomy.load(profile, f"{label}-{i}")["data"]), "reads", flush=True)


FEWEST = 4  # runs, see src/character.rs


def store(profile, path):
    """Writes the characters of the training runs into a model. They must be runs that can be compared, so of one genome, or each of
    its own."""
    from pathlib import Path
    from label import know, store as put
    if ":" not in profile and not any(r.startswith("train-") for r in names(profile, "mimik")[0]):
        raise SystemExit(f"{profile}: no training run at hand")
    path, found = Path(path), [[round(float(x), 6) for x in c] for c in known(profile).values()]
    if len(found) < FEWEST:
        raise SystemExit(f"{profile}: {len(found)} comparable training runs do not tell how runs differ")
    put(path, know(gzip.decompress(path.read_bytes()).decode(), found))
    print(f"{profile}: {len(found)} runs known")


def copy(profile, source):
    """Every run once, imitated by nothing but its character."""
    from pathlib import Path
    real, _ = names(profile, "mimik")
    pool = [r for r in real if r.startswith("train-")] or real
    folder = HOME / profile / "models"
    folder.mkdir(exist_ok=True)
    for i, (run, c) in enumerate(characters(profile, real, pool).items(), 1):
        model = write(dress(read(Path(source)), c), folder / f"as-{i}.mimik")
        anatomy.simulate(profile, "as", model, i)
        anatomy.load(profile, f"as-{i}")
        print(profile, "as", i, run, np.round(c, 2), flush=True)


def miss(ensemble, value):
    """Continuous ranked probability score: how far a set of predictions is from what came, with credit for the right spread."""
    x = np.asarray(ensemble, float)
    return np.abs(x - value).mean() - np.abs(x[:, None] - x).sum() / (2 * len(x) * (len(x) - 1))


def afar(ensemble, value):
    """Energy score: the same for all characteristics at once. Only it sees whether they go together as in real runs."""
    x = np.asarray(ensemble, float)
    between = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1)).sum() / (len(x) * (len(x) - 1))
    return np.sqrt(((x - value) ** 2).sum(-1)).mean() - between / 2


def loo(profile, times=400):
    """Every run is left out once and predicted from the others: by their average, as a pooled model does, by a new character, and by a
    character whose numbers are drawn apart from each other. Mean score over all characteristics, in units of their spread. The
    last two can only differ in the joint score."""
    real = [] if ":" in profile else names(profile, "mimik")[0]
    x = np.array(list((characters(profile, real, [r for r in real if r.startswith("train-")] or real) if real else known(profile)).values()))
    if len(x) < 4:
        raise SystemExit(f"{profile} has {len(x)} runs, too few to leave one out")
    x, rng, out = x / np.where(x.std(0, ddof=1) > 0, x.std(0, ddof=1), 1), np.random.default_rng(1), dict(average=[], character=[], apart=[])
    for i in range(len(x)):
        rest = np.delete(x, i, 0)
        new = np.array([fresh(dict(enumerate(rest)), rng) for _ in range(times)])
        ways = dict(average=np.repeat(rest.mean(0)[None], times, 0), character=new, apart=np.stack([rng.permutation(c) for c in new.T], 1))
        for way, y in ways.items():
            out[way].append(float(np.mean([miss(y[:, j], x[i, j]) for j in range(x.shape[1])])))
            out.setdefault(f"{way}, jointly", []).append(float(afar(y, x[i])))
    return out


def judge(profile, *labels):
    """Score of each way on unseen runs, in units of the usual spread between real runs. Lower is better."""
    gc, real = windows(profile), names(profile, "mimik")[0]
    R = {n: stats(Set(profile, n), gc) for n in real}
    keys = [k for k in next(iter(R.values())) if all(r[k] is not None for r in R.values()) and np.std([r[k] for r in R.values()]) > 0]
    unit = {k: np.std([r[k] for r in R.values()], ddof=1) for k in keys}
    out = {}
    for label in labels:
        S = [stats(Set(profile, n), gc) for n in names(profile, label)[1]]
        out[label] = {n: {k: float(miss([s[k] for s in S], R[n][k]) / unit[k]) for k in keys if all(s[k] is not None for s in S)} for n in real}
    return out


if __name__ == "__main__":
    what, profile, *rest = sys.argv[1:]
    if what == "measure":
        real = [] if ":" in profile else names(profile, "mimik")[0]
        found = characters(profile, real, [r for r in real if r.startswith("train-")] or real) if real else known(profile)
        print("| Run | " + " | ".join(titles(len(next(iter(found.values()))) == 10)) + " |")
        for n, c in found.items():
            print(f"| {n} | " + " | ".join(f"{x:+.2f}" for x in c) + " |")
    elif what == "loo":
        found = loo(profile)
        gain = np.array(found["average"]) - found["character"]
        print(f"{profile}: {len(gain)} runs, " + ", ".join(f"{k} {np.mean(v):.3f}" for k, v in found.items()) + f"; the character is better than the average for {(gain > 0).sum()} runs, "
              f"and better than one drawn apart for {(np.array(found['apart, jointly']) > found['character, jointly']).sum()}")
        (HOME / profile.replace(":", "-").replace(" ", "-") / "loo.json").write_text(json.dumps(found))
    elif what == "judge":
        found = judge(profile, *rest)
        for label, runs in found.items():
            for n, x in runs.items():
                print(f"{label:10s} {n:32s} {np.mean(list(x.values())):.3f}")
        (HOME / profile / "judge.json").write_text(json.dumps(found))
    else:
        dict(draw=draw, copy=copy, store=store)[what](profile, *rest)
