"""Do variant callers behave alike on simulated and on real reads? Uses the calls that calling.py saved.

A simulator that makes calling too easy is as wrong as one that makes it too hard, so both are named. Rates of missed and
false calls are divided by those of real reads of the same depth. Blocks of the genome are drawn again for the intervals,
the same blocks for real and simulated reads, because both share the sample's variants.

alike          the ratio is surely within the margin
easier, harder surely outside it
inconclusive   cannot be told. The estimate says in which direction it points

python benchmark/behaviour.py FOLDER ...   folders in data/calling
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path("data/calling")
MARGIN, LEVEL, BLOCK, DRAWS = 1.25, 0.05, 100_000, 2000
FEWEST = 20  # errors in real reads, below which a ratio means nothing
KINDS = [(c, e, t) for c in ("bcftools", "clair3") for e in ("missed", "false") for t in ("snv", "indel")]


def blocks(places, index):
    """Number of places in each block."""
    out = np.zeros(len(index))
    for p in places:
        chrom, at = p.rsplit(":", 1)
        out[index[chrom, int(at) // BLOCK]] += 1
    return out


def compare(real, simulated, draws, tests):
    """Ratio of error counts with an interval that holds for all tests of a family together."""
    ratio = lambda w: np.log((w @ simulated + 0.5) / (w @ real + 0.5))
    value, spread = float(ratio(np.ones(len(real)))), ratio(draws)
    low, high = np.quantile(spread, [LEVEL / tests, 1 - LEVEL / tests])
    bound = np.log(MARGIN)
    name = "alike" if -bound < low and high < bound else "easier" if high < -bound else "harder" if low > bound else "inconclusive"
    return dict(ratio=float(np.exp(value)), low=float(np.exp(low)), high=float(np.exp(high)), verdict=name)


def behave(sets, seed=1):
    """Verdicts for every tool in saved calls. Halves of the real run are averaged, and so are the seeds of a tool."""
    places = [p for s in sets.values() for c in s.values() for e in c.values() for t in e.values() for p in t]
    index = {k: i for i, k in enumerate(sorted({(p.rsplit(":", 1)[0], int(p.rsplit(":", 1)[1]) // BLOCK) for p in places}))}
    draws = np.random.default_rng(seed).multinomial(len(index), np.ones(len(index)) / len(index), DRAWS)
    groups = {}
    for name in sets:
        groups.setdefault(name.rsplit("-", 1)[0], []).append(name)
    count = lambda names, kind: np.mean([blocks(sets[n][kind[0]][kind[1]][kind[2]], index) for n in names], 0)
    out = {}
    for tool, names in groups.items():
        # The two halves of the real run show what the depth of one set allows to be seen.
        pairs = (names[:1], names[1:]) if tool == "real" else (groups["real"], names)
        for kind in KINDS:
            a, b = count(pairs[0], kind), count(pairs[1], kind)
            out.setdefault(tool, {})[" ".join(kind)] = dict(verdict="inconclusive", ratio=None, why="too few errors") if a.sum() < FEWEST else compare(a, b, draws, len(KINDS))
    return out


def show(name, result):
    lines = [f"## {name}", "", "| Caller, error, variant | " + " | ".join("second half of the real run" if t == "real" else t for t in result) + " |", "|---|" + "---|" * len(result)]
    for kind in next(iter(result.values())):
        cells = [result[t][kind] for t in result]
        lines.append(f"| {kind} | " + " | ".join("too few errors" if c["ratio"] is None else f"{c['ratio']:.2f} ({c['low']:.2f} to {c['high']:.2f}) {c['verdict']}" for c in cells) + " |")
    return "\n".join(lines)


if __name__ == "__main__":
    for folder in sys.argv[1:] or sorted(p.name for p in ROOT.iterdir() if (p / "calls.json").exists()):
        found = behave(json.loads((ROOT / folder / "calls.json").read_text()))
        (ROOT / folder / "behaviour.json").write_text(json.dumps(found, indent=1))
        print(show(folder, found), end="\n\n")
