"""Does a sample hold several copies of its genome, a second strain, or neither? Told by the shares of the other letter. See reports/ALLELES.md."""

import numpy as np
from scipy.special import betaln, gammaln

LEAST, DEPTH = 2, 8         # reads with the same other letter that make a place count, and confident reads that a place needs
DEEP = 12                   # confident reads that a place needs where copies differ, as with fewer too many differences show in a single read
SPREAD = 0.02               # reads of a place are a little more alike than chance, as copies of a molecule and mapping favour one letter
SHAPES = {                  # shares of the other letter by number of copies, and how often each occurs where one copy or two differ
    "two copies": [((1 / 2,), (1,))],
    "three copies": [((1 / 3, 2 / 3), (2 / 3, 1 / 3))],
    "four copies": [((1 / 4, 3 / 4), (3 / 4, 1 / 4)), ((1 / 2,), (1,))],
}
PARTS = [round(x, 3) for x in np.arange(0.05, 0.96, 0.025) if abs(x - 0.5) > 0.08]     # of a second strain; around one half it looks like two copies


def places(seen, want):
    """Confident reads and those with the most frequent other letter, at every place that is covered. `seen` holds counts by strand,
    place and letter."""
    both = seen.sum(0).astype(int)
    depth, other = both.sum(1), both.copy()
    known = np.flatnonzero(want < 4)
    other[known, want[known]] = 0
    ok = (want < 4) & (depth >= DEPTH)
    return depth[ok], other.max(1)[ok]


def chance(n, k, share):
    """Of k in n reads, given that at least LEAST show the letter."""
    a, b = share * (1 / SPREAD - 1), (1 - share) * (1 / SPREAD - 1)
    log = lambda k: gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) + betaln(k + a, n - k + b) - betaln(a, b)
    hidden = sum(np.exp(log(np.full_like(k, i))) for i in range(LEAST))
    return np.exp(log(k)) / np.maximum(1 - hidden, 1e-9), hidden


def single(n, share):
    """Chance that exactly one of n reads shows the letter."""
    a, b = share * (1 / SPREAD - 1), (1 - share) * (1 / SPREAD - 1)
    return np.exp(np.log(n) + betaln(1 + a, n - 1 + b) - betaln(a, b))


def strict(seen, indels, want, runs):
    """Places that are covered too thinly to tell, or may differ between copies: two confident reads with the same other letter, or two reads and a sixth of all with an
    insertion or a deletion outside of runs of one letter, where machines make them too."""
    both = seen.sum(0).astype(int)
    thin = both.sum(1) < DEEP
    known = np.flatnonzero(want < 4)
    both[known, want[known]] = 0
    depth, gaps = indels
    return thin | (both.max(1) >= LEAST) | (gaps >= LEAST) & (gaps >= depth / 6) & (runs < 4)


def fit(columns, weight):
    """Shares of the given sorts of places by expectation and maximisation, and how likely the data are."""
    w = np.full(columns.shape[1], 1 / columns.shape[1])
    for _ in range(200):
        each = columns * w
        total = np.maximum(each.sum(1), 1e-300)
        w = (each / total[:, None] * weight[:, None]).sum(0) / weight.sum()
    return w, float((np.log(np.maximum((columns * w).sum(1), 1e-300)) * weight).sum())


def judge(depth, other):
    """What the sample is, the places per million bases where copies or strains differ and LEAST reads show it, those where the genome is wrong, and the errors
    per million bases that differences still add where at least DEEP reads tell, because a single one shows them."""
    sites, pick = max(1, len(depth)), other >= LEAST
    if pick.sum() < 50:
        return dict(sort="one copy", differ=0.0, wrong=0.0, left=0.0)
    pairs, weight = np.unique(np.stack([np.minimum(depth[pick], 200), np.minimum(other[pick], 200)]), axis=1, return_counts=True)
    n, k = pairs.astype(float)
    wrong, _ = chance(n, k, 0.99)
    flat = 1 / (n - LEAST + 1)
    results = {}
    for name, sorts in [*SHAPES.items(), *((f"second strain of {m:.0%}", [((m,), (1,))]) for m in PARTS)]:
        columns, unseen = [], []
        for shares, often in sorts:
            found = [chance(n, k, s) for s in shares]
            shown = [o * (1 - h) for o, (_, h) in zip(often, found)]
            total = np.maximum(sum(shown), 1e-9)
            columns.append(sum(c * s for (c, _), s in zip(found, shown)) / total)
            # Places with a single read of the other letter pass as errors of the machine. Each adds one to that many bases.
            unseen.append(sum(o * single(n, s) for o, s in zip(often, shares)) / total / n)
        w, likely = fit(np.stack([*columns, wrong, flat], 1), weight)
        free = len(sorts) + 1 + name.startswith("second")
        found = sum(w[:len(sorts)]) * weight.sum()
        missed = sum(w[i] * float((weight * u)[n >= DEEP].sum()) for i, u in enumerate(unseen))
        results[name] = (likely - free / 2 * np.log(weight.sum()), found, w[len(sorts)] * weight.sum(), missed)
    best = max(results, key=lambda x: results[x][0])
    _, found, wrong, missed = results[best]
    return dict(sort=best, **{k: round(float(1e6 * v), 1) for k, v in dict(differ=found / sites, wrong=wrong / sites, left=missed / max(1, (depth >= DEEP).sum())).items()})
