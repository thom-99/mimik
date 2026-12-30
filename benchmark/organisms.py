"""Does learning from many kinds of organisms help on a kind that a model never saw? The rule is in ORGANISMS.md.

python benchmark/organisms.py sets PROFILE     training data without every kind in turn, and with all
python benchmark/organisms.py judge PROFILE    models named SEED.mimik in those folders, against the former and the finished one
"""

import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import gather
import many

# Kind of quality values, folder and names of the former models, folder with human reads, and the kind that the former model knows.
TESTS = {
    "sequel2-hifi": ("whole scale", "sequel2-hifi-whole-scale-many/ends-{}", "sequel2-hifi-20kb", "bacteria", 3),
    "novaseq-6000": ("older", "novaseq-6000-many/former-{}", "novaseq-6000-many", "human", 2),
}
FEWEST = 2      # usable runs that a kind needs to count


def groups(profile):
    """Runs to judge by kind of organism. Bacteria that the former model learned from never count."""
    kind = TESTS[profile][0]
    out = {}
    for r in many.usable(profile, kind, wide=True):
        if "group" in r:
            out.setdefault(r["group"], []).append(r["run"])
    if TESTS[profile][3] == "bacteria":
        out["bacteria"] = [r["run"] for r in many.parts(profile, kind)[1]]
    return out


def folder(profile, without):
    return many.TRAINED / f"{profile}-{TESTS[profile][0].replace(' ', '-')}-varied-{without}"


def models(profile, group):
    """Every model that is held against runs of one kind, by label."""
    _, former, _, home, seeds = TESTS[profile]
    out = {f"former-{s}": many.TRAINED / f"{former.format(s)}.mimik" for s in range(1, seeds + 1)}
    out["finished"] = Path(f"data/models/{profile}.mimik")
    without = "none" if group == home else group
    out |= {f"varied-{without}-{s}": folder(profile, without) / f"{s}.mimik" for s in range(1, seeds + 1)}
    if home != "bacteria" and group != "bacteria":
        out |= {f"bacteria-{s}": folder(profile, "only-bacteria") / f"{s}.mimik" for s in range(1, seeds + 1)}
    return out


def interval(change, level=many.LEVEL):
    """Mean over runs, and its interval by leaving out every run in turn."""
    n, left = len(change), np.array([np.delete(change, i).mean() for i in range(len(change))])
    half = many.student.ppf(1 - level, n - 1) * np.sqrt((n - 1) / n * ((left - left.mean()) ** 2).sum())
    return change.mean(), change.mean() - half, change.mean() + half


def judge(profile, jobs=4):
    paired, own = gather.KINDS[profile][2], TESTS[profile][3]
    tasks = [(g, run, label, path) for g, runs in groups(profile).items() for run in runs for label, path in models(profile, g).items()]
    with ProcessPoolExecutor(jobs) as pool:
        # One program at a time prepares the genome and the real reads of a run.
        list(pool.map(many.stage, *zip(*{(profile, t[1]) for t in tasks})))
        list(pool.map(many.write, *zip(*[(profile, t[1], t[2], t[3]) for t in tasks])))
        sets = sorted({(t[1], t[2]) for t in tasks} | {(t[1], "real") for t in tasks})
        seen = dict(zip(sets, pool.map(many.features, [(many.HOME / profile / run, label, paired) for run, label in sets])))
        far = dict(zip([(t[1], t[2]) for t in tasks], pool.map(many.compared, [seen[t[1], t[2]] for t in tasks], [seen[t[1], "real"] for t in tasks])))
    mean = lambda run, name: float(np.mean([x for (r, label), x in far.items() if r == run and label.startswith(name)]))
    out, new = {}, []
    for g, runs in groups(profile).items():
        rows = {name: [mean(r, name) for r in runs] for name in ("former", "finished", "varied", "bacteria") if name != "bacteria" or any(label.startswith(name) for r, label in far if r in runs)}
        out[g] = dict(runs=runs, counts=g != own and len(runs) >= FEWEST, **{k: [round(x, 3) for x in v] for k, v in rows.items()})
        print(f"{g:10} {len(runs)} runs  " + "  ".join(f"{k} {np.mean(v):.2f}" for k, v in rows.items()) + "   varied minus former " + " ".join(f"{b - a:+.2f}" for a, b in zip(rows["former"], rows["varied"])), flush=True)
        if out[g]["counts"]:
            new += [(b - a, b - c) for a, b, c in zip(rows["former"], rows["varied"], rows["finished"])]
    for name, k in (("former", 0), ("finished", 1)):
        middle, low, high = interval(np.array([x[k] for x in new]))
        out[f"unseen kinds, varied minus {name}"] = [round(x, 3) for x in (middle, low, high)]
        print(f"kinds that the former model never saw, {len(new)} runs: varied minus {name} {middle:+.2f} ({low:+.2f} to {high:+.2f})")
    Path(f"data/organisms-{profile}.json").write_text(json.dumps(out, indent=1))


def main():
    warnings.filterwarnings("ignore")
    what, profile = sys.argv[1:3]
    kind, _, human, home, _ = TESTS[profile]
    if what == "sets":
        for without in sys.argv[3:] or ["none", *(g for g in groups(profile) if g != "bacteria" or home != "bacteria"), "only-bacteria" if home != "bacteria" else "human"]:
            many.varied(profile, kind, without, human)
    if what == "judge":
        judge(profile)


if __name__ == "__main__":
    main()
