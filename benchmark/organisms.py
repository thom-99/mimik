"""Does learning from many kinds of organisms help on a kind that a model never saw? The rule is in reports/ORGANISMS.md.

python benchmark/organisms.py sets MODEL     training data without every kind in turn, and with all
python benchmark/organisms.py judge MODEL    models named SEED.mimik in those folders, against the former and the finished one
"""

import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import gather
import many

# Machine, kind of quality values, folder and names of the former models, folder with human reads, the kind that the former model knows,
# and seeds.
TESTS = {
    "sequel2-hifi": ("sequel2-hifi", "whole scale", "sequel2-hifi-whole-scale-many/ends-{}", "sequel2-hifi-20kb", "bacteria", 3),
    "novaseq-6000": ("novaseq-6000", "older", "novaseq-6000-many/former-{}", "novaseq-6000-many", "human", 2),
    "novaseq-x": ("novaseq-x", "older", "novaseq-x-older-many/former-{}", None, "bacteria", 2),
    "novaseq-x-q9": ("novaseq-x", "newer", "novaseq-x-newer-many/former-{}", None, "bacteria", 2),
    "nextseq-2000": ("nextseq-2000", "older", "nextseq-2000-older-many/former-{}", None, "bacteria", 2),
    "nextseq-2000-q40": ("nextseq-2000", "newer", "nextseq-2000-newer-many/former-{}", None, "bacteria", 2),
    "miseq": ("miseq", "whole scale", "miseq-whole-scale-many/former-{}", None, "bacteria", 2),
}
FEWEST = 2      # usable runs that a kind needs to count


def groups(name):
    """Runs to judge by kind of organism. Bacteria that the former model learned from never count."""
    profile, kind, _, _, home, _ = TESTS[name]
    out = {}
    for r in many.usable(profile, kind, wide=True):
        if "group" in r:
            out.setdefault(r["group"], []).append(r["run"])
    if home == "bacteria":
        out["bacteria"] = [r["run"] for r in many.parts(profile, kind)[1]]
    return out


def folder(name, without):
    return many.TRAINED / f"{TESTS[name][0]}-{TESTS[name][1].replace(' ', '-')}-varied-{without}"


def models(name, group):
    """Every model that is held against runs of one kind, by label."""
    _, _, former, _, home, seeds = TESTS[name]
    out = {f"former-{s}": many.TRAINED / f"{former.format(s)}.mimik" for s in range(1, seeds + 1)}
    out["finished"] = Path(f"data/models/{name}.mimik")
    without = "none" if group == home else group
    out |= {f"varied-{without}-{s}": folder(name, without) / f"{s}.mimik" for s in range(1, seeds + 1)}
    if home != "bacteria" and group != "bacteria":
        out |= {f"bacteria-{s}": folder(name, "only-bacteria") / f"{s}.mimik" for s in range(1, seeds + 1)}
    return out


def interval(change, level=many.LEVEL):
    """Mean over runs, and its interval by leaving out every run in turn."""
    n, left = len(change), np.array([np.delete(change, i).mean() for i in range(len(change))])
    half = many.student.ppf(1 - level, n - 1) * np.sqrt((n - 1) / n * ((left - left.mean()) ** 2).sum())
    return change.mean(), change.mean() - half, change.mean() + half


def judge(name, jobs=4):
    profile, own = TESTS[name][0], TESTS[name][4]
    paired = gather.KINDS[profile][2]
    tasks = [(g, run, label, path) for g, runs in groups(name).items() for run in runs for label, path in models(name, g).items()]
    with ProcessPoolExecutor(jobs) as pool:
        # One program at a time prepares the genome and the real reads of a run.
        list(pool.map(many.stage, *zip(*{(profile, t[1]) for t in tasks})))
        list(pool.map(many.write, *zip(*[(profile, t[1], t[2], t[3]) for t in tasks])))
        sets = sorted({(t[1], t[2]) for t in tasks} | {(t[1], "real") for t in tasks})
        seen = dict(zip(sets, pool.map(many.features, [(many.HOME / profile / run, label, paired) for run, label in sets])))
        far = dict(zip([(t[1], t[2]) for t in tasks], pool.map(many.compared, [seen[t[1], t[2]] for t in tasks], [seen[t[1], "real"] for t in tasks])))
    mean = lambda run, what: float(np.mean([x for (r, label), x in far.items() if r == run and label.startswith(what)]))
    out, new = {}, []
    for g, runs in groups(name).items():
        rows = {k: [mean(r, k) for r in runs] for k in ("former", "finished", "varied", "bacteria") if k != "bacteria" or any(label.startswith(k) for r, label in far if r in runs)}
        out[g] = dict(runs=runs, counts=g != own and len(runs) >= FEWEST, **{k: [round(x, 3) for x in v] for k, v in rows.items()})
        print(f"{g:10} {len(runs)} runs  " + "  ".join(f"{k} {np.mean(v):.2f}" for k, v in rows.items()) + "   varied minus former " + " ".join(f"{b - a:+.2f}" for a, b in zip(rows["former"], rows["varied"])), flush=True)
        if out[g]["counts"]:
            new += [(b - a, b - c) for a, b, c in zip(rows["former"], rows["varied"], rows["finished"])]
    for other, k in (("former", 0), ("finished", 1)):
        middle, low, high = interval(np.array([x[k] for x in new]))
        out[f"unseen kinds, varied minus {other}"] = [round(x, 3) for x in (middle, low, high)]
        print(f"kinds that the former model never saw, {len(new)} runs: varied minus {other} {middle:+.2f} ({low:+.2f} to {high:+.2f})")
    Path(f"data/organisms-{name}.json").write_text(json.dumps(out, indent=1))


def main():
    warnings.filterwarnings("ignore")
    what, name = sys.argv[1:3]
    profile, kind, _, human, home, _ = TESTS[name]
    if what == "sets":
        for without in sys.argv[3:] or ["none", *(g for g in groups(name) if g != "bacteria" or home != "bacteria"), *(["only-bacteria"] if home != "bacteria" else ["human"] if human else [])]:
            many.varied(profile, kind, without, human)
    if what == "judge":
        judge(name)


if __name__ == "__main__":
    main()
