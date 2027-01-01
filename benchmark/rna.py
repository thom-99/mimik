"""How laboratories turn RNA into fragments, learned from public runs, for `mimik rna`.

    rna.py prepare RUN...    adapters off, expression by Salmon, places of the pairs on the main transcript of each gene
    rna.py learn RUN...      habits of each library: fragment lengths, letters at the ends, GC, place along the transcript, lumps
    rna.py library           src/rna.json from the habits of all runs that teach, also those of bacteria.py
    rna.py simulate RUN BIN  pairs of Mimik from the expression of a run, prepared in the same way
    rna.py judge             are they closer to the run than another real run is? The rule is in reports/RNA.md

Works in data/rna. records/rna.json names the runs. runs/RUN/RUN_1.fastq.gz and _2 are the reads, ref/SPECIES.tx.fa.gz the transcripts of GENCODE and
ref/SPECIES.salmon their index. Needs salmon, fastp, numpy and pysam."""
import gzip
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
HOME = ROOT / "data/rna"
RUNS = {x["run"]: x for x in json.loads((ROOT / "benchmark/records/rna.json").read_text())} if (ROOT / "benchmark/records/rna.json").exists() else {}
PARTS, SIZES = 20, [1000, 2000, 4000, 8000]
BEFORE, AROUND = 8, 20
LONGEST = 1000
PRIMER = 6
CLEAR = 0.35
WINDOWS = [25, 50, 100, 200, 400, 800]
STEPS = np.array([0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 900, 1300, 1900, 2800, 4000])
CODE = np.full(256, 4, np.int8)
CODE[[65, 67, 71, 84]] = range(4)


def call(*command):
    subprocess.run([str(x) for x in command], check=True, capture_output=True)


def transcripts(species):
    out = {}
    with gzip.open(HOME / f"ref/{species}.tx.fa.gz", "rt") as f:
        for block in f.read().split(">")[1:]:
            head, seq = block.split("\n", 1)
            out[head.split()[0]] = seq.replace("\n", "").upper()
    return out


def expression(folder, species, files):
    """Pairs without adapters, and what Salmon makes of them. Salmon drops pairs whose reads run past each other, so adapters go first."""
    cut = [folder / f"cut_{i}.fastq.gz" for i in (1, 2)]
    call("fastp", "-i", files[0], "-I", files[1], "-o", cut[0], "-O", cut[1], "-Q", "-G", "-l", 20, "--detect_adapter_for_pe", "-w", 4, "-z", 1, "-j", folder / "cut.json", "-h", "/dev/null")
    call("salmon", "quant", "-i", HOME / f"ref/{species}.salmon", "-l", "A", "-1", cut[0], "-2", cut[1], "-p", 4, "-o", folder / "salmon")
    return cut


def main_transcripts(table):
    """The most abundant transcript of every gene with reads, and its share of the gene."""
    genes = defaultdict(list)
    for line in Path(table).read_text().splitlines()[1:]:
        name, _, _, tpm, reads = line.split("\t")
        if float(reads) > 0:
            genes[name.split("|")[1]].append((float(tpm), float(reads), name))
    return {max(v)[2]: max(v)[0] / sum(x[0] for x in v) for v in genes.values() if sum(x[0] for x in v) > 0}


def place(folder, seqs, names, cut):
    """Transcript, start, length and direction of read one, for every pair that fits one main transcript."""
    import pysam
    out = folder / "main"
    out.mkdir(exist_ok=True)
    names = sorted(names)
    (out / "main.fa").write_text("".join(f">{n}\n{seqs[n]}\n" for n in names))
    call("salmon", "index", "-t", out / "main.fa", "-i", out / "index", "-p", 4, "--keepDuplicates")
    call("salmon", "quant", "-i", out / "index", "-l", "A", "-1", cut[0], "-2", cut[1], "-p", 4, "-o", out / "quant", "--writeBam", out / "map.bam")
    pairs, number = defaultdict(list), {n: i for i, n in enumerate(names)}
    # Bases that differ from the transcript, and all, by their distance from either end of the fragment.
    differ = np.zeros((2, 2 * PRIMER, 2))
    with pysam.AlignmentFile(str(out / "map.bam")) as f:
        for r in f:
            seq, whole = r.query_sequence, seqs[r.reference_name] if not r.is_unmapped else ""
            start = r.reference_start if not r.is_reverse else r.reference_start + len(seq or "") - 1
            if seq and r.is_proper_pair and 0 <= r.reference_start and r.reference_start + len(seq) <= len(whole) and len(seq) >= 2 * PRIMER:
                for i in range(2 * PRIMER):
                    read, true = (seq[-1 - i], whole[start - i]) if r.is_reverse else (seq[i], whole[start + i])
                    differ[int(r.is_reverse), i] += read != true, 1
            if r.is_read1 and not r.is_unmapped and not r.mate_is_unmapped and r.reference_id == r.next_reference_id and r.template_length:
                pairs[r.query_name].append((number[r.reference_name], min(r.reference_start, r.next_reference_start), abs(r.template_length), not r.is_reverse))
    rows = [v[0] for v in pairs.values() if len(v) == 1]
    np.savez_compressed(out / "places.npz", places=np.array(rows, np.int32), names=names, lengths=[len(seqs[n]) for n in names], differ=differ)


class Fragments:
    """The fragments on main transcripts that hold nine tenths of their gene, and the letters around them."""

    def __init__(self, folder, shares, seed=1, least=500):
        self.rng = np.random.default_rng(seed)
        z = np.load(folder / "main/places.npz")
        names, self.size, p = [str(n) for n in z["names"]], z["lengths"].astype(np.int64), z["places"].astype(np.int64)
        good = np.array([shares[n] >= 0.9 for n in names]) & (self.size >= least)
        p = p[good[p[:, 0]] & (p[:, 2] <= LONGEST) & (p[:, 1] >= 0) & (p[:, 1] + p[:, 2] <= self.size[p[:, 0]])]
        self.along = float(p[:, 3].mean())
        # Primers have six letters. What differs further inside comes from the sample and the machine.
        rate = z["differ"][:, :, 0] / np.maximum(z["differ"][:, :, 1], 1) if "differ" in z else np.zeros((2, 2 * PRIMER))
        self.primers = np.maximum(0, rate[:, :PRIMER] - rate[:, PRIMER + 1 :].mean(1, keepdims=True)).tolist()
        # Copies of a molecule would look like a favourite place.
        self.places = np.unique(p, axis=0)
        seqs = [CODE[np.frombuffer(s.encode(), np.uint8)] for s in (folder / "main/main.fa").read_text().split("\n")[1::2]]
        first = np.concatenate([[0], np.cumsum(self.size + 2 * AROUND)])
        self.first = first[:-1] + AROUND
        self.letters = np.full(first[-1] + AROUND, 4, np.int8)
        for at, s in zip(self.first, seqs):
            self.letters[at : at + len(s)] = s
        self.gc = np.concatenate([[0], np.cumsum((self.letters == 1) | (self.letters == 2))])

    def capped(self, rows, most):
        """At most so many fragments of each transcript, or a few would decide everything."""
        rows = rows[self.rng.permutation(len(rows))]
        rows = rows[np.argsort(rows[:, 0], kind="stable")]
        return rows[np.arange(len(rows)) - np.searchsorted(rows[:, 0], rows[:, 0]) < most]

    def look(self, transcript, start, size):
        """Letters around both ends, each read into the fragment, and GC percent."""
        at, i = self.first[transcript] + start, np.arange(AROUND)
        back = self.letters[(at + size)[:, None] + BEFORE - i - 1]
        gc = np.rint(100 * (self.gc[at + size] - self.gc[at]) / size).astype(int)
        return self.letters[at[:, None] + i - BEFORE], np.where(back < 4, 3 - back, 4), gc


def weight(seen, ends, gc):
    out = gc[seen[2]]
    for x, e in zip(seen, ends):
        out = out * np.concatenate([e, np.ones((AROUND, 1))], 1)[np.arange(AROUND), x].prod(1)
    return out


def habits(folder, shares):
    """Real fragments are held against random ones of the same transcript, so expression cancels out."""
    data = Fragments(folder, shares)
    rng, size = data.rng, data.size
    whole = data.capped(data.places[size[data.places[:, 0]] >= 3000], 2000)
    # A long fragment has fewer places to start from.
    insert = np.bincount(whole[:, 2], 1 / (1 - (whole[:, 2] - 1) / size[whole[:, 0]]), LONGEST + 1)
    t, start, long_ = data.capped(data.places, 500)[:, :3].T
    room, kind = size[t] - long_ + 1, np.searchsorted(SIZES, size[t])
    count = np.ones((len(SIZES) + 1, PARTS))
    np.add.at(count, (kind, np.minimum(((start + 0.5) / room * PARTS).astype(int), PARTS - 1)), 1)
    profile = count / count.mean(1, keepdims=True)
    # Two other places of the same transcript for each, spread along it as the real ones are.
    draw = rng.random((len(t), 2))
    part = np.stack([(draw[:, [j]] > np.cumsum(profile / PARTS, 1)[kind]).sum(1) for j in (0, 1)], 1).clip(0, PARTS - 1)
    other = ((part + rng.random(part.shape)) / PARTS * room[:, None]).astype(int).clip(0, (room - 1)[:, None])
    real, random = data.look(t, start, long_), data.look(np.repeat(t, 2), other.ravel(), np.repeat(long_, 2))

    def table(seen, w=None):
        return np.stack([((seen == a) * (1 if w is None else w[:, None])).sum(0) for a in range(4)], 1) + 1.0

    def smooth(x):
        k = np.exp(-0.5 * (np.arange(-6, 7) / 2.5) ** 2)
        return np.convolve(np.pad(x, 6, mode="edge"), k / k.sum(), "valid")

    # Weights of letters and GC are fitted together until the random fragments look like the real ones.
    ends, gc = [np.ones((AROUND, 4)) for _ in "53"], np.ones(101)
    wanted, curve = [table(x) for x in real[:2]], np.bincount(real[2], minlength=101)
    low, high = np.searchsorted(np.cumsum(curve) / curve.sum(), [0.005, 0.995])
    for _ in range(40):
        w = weight(random, ends, gc)
        w *= len(t) / w.sum()
        for e, seen, want in zip(ends, random, wanted):
            e *= np.sqrt(want / table(seen, w))
            e /= np.exp(np.log(e).mean(1, keepdims=True))
            np.clip(e, 0.05, 20, out=e)
        gc *= np.sqrt(smooth(curve) / np.maximum(smooth(np.bincount(random[2], w, 101)), 1e-9))
        gc[:low], gc[high:] = gc[low], gc[high]
        gc /= gc[int(np.average(np.arange(101), weights=curve))]
    return dict(insert=insert.tolist(), gc=gc.tolist(), ends=[e.ravel().tolist() for e in ends], places=profile.ravel().tolist(),
                transcripts=(count - 1).sum(1).tolist(), left=left(data, ends, gc, profile, rng.choice(long_, 12)), primers=data.primers, along=data.along, borders=borders(data))


def borders(data, most=300, gain=8.0):
    """RNA often starts later or ends earlier than annotated, which shows as a step in the counts of fragments. For each transcript its length,
    how far from its start the step lies and what share of the molecules reaches beyond it, and the same from its end. Without a step 0 and 1.
    The counts are held against the usual course along transcripts of this run, and a step must be worth `gain` in log likelihood."""
    n = np.bincount(data.places[:, 0], minlength=len(data.size))
    cut, rows, out = np.append(0, np.cumsum(n)), [], []
    for i in np.flatnonzero((n >= 200) & (data.size >= 600)):
        p = data.places[cut[i] : cut[i + 1]]
        p = p[data.rng.permutation(len(p))[:most]]
        rows.append((int(data.size[i]), p[:, 1], data.size[i] - p[:, 1] - p[:, 2], p[:, 2].mean()))
    if len(rows) < 50:
        return out
    parts = np.array([np.histogram(start / (long_ - f), PARTS, (0, 1))[0] + 0.5 for long_, start, _, f in rows])
    usual = np.median(parts / parts.sum(1, keepdims=True), 0)
    usual = np.append(0, np.cumsum(usual / usual.sum()))
    for long_, start, end, f in rows:
        share = lambda x: np.interp(x / (long_ - f), np.arange(PARTS + 1) / PARTS, usual)
        best, steps = (0, 0, 1, 0, 1), STEPS[STEPS < 0.7 * long_]
        for a in steps:
            for b in steps[long_ - a - steps >= max(0.25 * long_, 1.2 * f)]:
                before, behind = (start < a).sum(), ((end < b) & (start >= a)).sum()
                x, y, inside = share(a), 1 - share(long_ - f - b), len(start) - before - behind
                if 1 - x - y < 0.05 or inside < 5:
                    continue
                level = inside / (1 - x - y)
                k, m = min(1, before / (x * level)) if a else 1, min(1, behind / (y * level)) if b else 1
                worth = before * np.log(max(k, 1e-3)) + behind * np.log(max(m, 1e-3)) - len(start) * np.log(k * x + 1 - x - y + m * y) - gain * ((k < 1) + (m < 1))
                if worth > best[0]:
                    best = (worth, int(a), float(k), int(b), float(m))
        out.append([long_, *best[1:]])
    return out


def left(data, ends, gc, profile, sizes):
    """Spread of the counts of windows beyond chance and beyond these habits, in the typical transcript. A few extreme ones would decide a mean."""
    n = np.bincount(data.places[:, 0], minlength=len(data.size))
    rich = data.rng.permutation(np.flatnonzero((n >= 200) & (data.size >= 1000) & (data.size <= 8000)))[:400]
    some = data.capped(data.places[np.isin(data.places[:, 0], rich)], 200)
    rest = [[] for _ in WINDOWS]
    for i in rich:
        x = some[some[:, 0] == i]
        top = int(data.size[i] - np.percentile(x[:, 2], 75))
        at, want = np.arange(top), np.zeros(top)
        for z in sizes:
            ok = at[at + z <= data.size[i]]
            want[ok] += weight(data.look(np.full(len(ok), i), ok, np.full(len(ok), z)), ends, gc)
        want *= profile[np.searchsorted(SIZES, data.size[i])][np.minimum((at + 0.5) / top * PARTS, PARTS - 1).astype(int)]
        seen = np.bincount(x[x[:, 1] < top, 1], minlength=top).astype(float)
        want *= seen.sum() / want.sum()
        for j, window in enumerate(WINDOWS):
            if top >= 4 * window:
                a, b = (v[: top // window * window].reshape(-1, window).sum(1) for v in (seen, want))
                rest[j].append(((a - b) ** 2 - a).sum() / (b**2).sum())
    return [round(float(np.median(x)), 3) if x else 0.0 for x in rest]


def rounded(x):
    return [float(f"{v:.3g}") for v in np.ravel(x)]


def smoothed(insert):
    """Fragment lengths without the noise of single bases."""
    k = np.exp(-0.5 * (np.arange(-20, 21) / 4) ** 2)
    out = np.convolve(insert, k / k.sum(), "same")
    out[0] = 0
    out[out < out.max() * 1e-4] = 0
    return out / out.sum()


def lumps(rest):
    """Spreads that leave this unevenness in windows of 50 and 400 bases, from simulations of teaching runs with known spreads (variances
    0, 0.094, 0.245 and 0.672 fine). Large lumps are capped, so the more there are, the less each adds. The first value comes from the measure itself."""
    fine = np.interp(rest[1], [0.049, 0.120, 0.234, 0.445, 0.97], [0, 0.094, 0.245, 0.672, 1.718])
    wide = max(0, rest[4] - 0.013 - 0.063 * fine) / 0.6
    return [float(np.sqrt(np.log1p(x))) for x in (fine, wide)]


def one(h, rest):
    w = smoothed(h["insert"])
    return dict(insert=rounded(w / w.max()), gc=rounded(h["gc"]), ends=[rounded(e) for e in h["ends"]], places=rounded(h["places"]), lumps=rounded(lumps(rest)), primers=[rounded(p) for p in h["primers"]])


def clear(all_):
    """The steps of these runs by length of the transcript. Small ones also come from lumps, which have their own number. A third is enough."""
    rows = [[n, a if k < CLEAR else 0, k if k < CLEAR else 1, b if m < CLEAR else 0, m if m < CLEAR else 1] for h in all_ for n, a, k, b, m in h["borders"]]
    return sorted(rows)[::3]


def reach(rows, long_=250):
    """What steps alone do to the course along transcripts, [size][part]. It is taken out of the course, or they would count twice."""
    out = np.ones((len(SIZES) + 1, PARTS))
    n, a, k, b, m = np.reshape(rows, (-1, 5)).T[:, :, None]
    start = (np.arange(PARTS) + 0.5) / PARTS * (n - long_)
    w = np.where(start < a, k, 1) * np.where(start + long_ > n - b, m, 1)
    for i in range(len(SIZES) + 1):
        some = w[(np.searchsorted(SIZES, n[:, 0]) == i) & (w.sum(1) > 0)]
        if len(some) >= 50:
            out[i] = (some / some.mean(1, keepdims=True)).mean(0)
    return out


def stepping(all_):
    """For bacteria, the half of the runs in which more genes have a step. Mimik puts one step on an RNA, but learns them from genes, and on an RNA with
    several genes it shows in one of them at most. With this half, its genes have about as many as those of the median run."""
    share = [(np.array(h["borders"])[:, [2, 4]] < CLEAR).mean() for h in all_]
    return [h for h, x in zip(all_, share) if x >= np.median(share)]


def library(all_, steps_of=None):
    """The usual library is the mean of all runs: of quantiles for lengths, of logarithms for weights, and the median for what is left and for primers."""
    q = (np.arange(20000) + 0.5) / 20000
    steps = clear(steps_of or all_)
    all_ = [h | {"places": np.reshape(h["places"], (-1, PARTS)) / reach(steps)} for h in all_]
    lengths = np.mean([np.interp(q, np.cumsum(smoothed(h["insert"])), np.arange(LONGEST + 1)) for h in all_], 0)
    mean = lambda x: np.exp(np.mean(np.log(x), 0))
    # Runs with few transcripts of a size count less there.
    trust = np.clip([h["transcripts"] for h in all_], 1, 2000)
    places = [np.average([np.reshape(h["places"], (-1, PARTS))[i] for h in all_], axis=0, weights=trust[:, i]) for i in range(len(SIZES) + 1)]
    usual = dict(insert=np.bincount(np.rint(lengths).astype(int), minlength=LONGEST + 1), gc=mean([h["gc"] for h in all_]),
                 ends=[mean([h["ends"][i] for h in all_]) for i in (0, 1)], places=places, primers=np.median([h["primers"] for h in all_], 0))
    return dict(usual=one(usual, np.median([h["left"] for h in all_], 0)), runs=[one(h, h["left"]) for h in all_], borders=[rounded(x) for x in steps])


def measures(folder, reads, shares, seqs):
    """What the rule compares, of real or simulated pairs. See reports/RNA.md."""
    rng = np.random.default_rng(1)
    z = np.load(folder / "main/places.npz")
    names, size, p = [str(n) for n in z["names"]], z["lengths"].astype(int), z["places"].astype(int)
    good = np.array([shares[n] >= 0.9 for n in names])
    p = np.unique(p[good[p[:, 0]] & (p[:, 2] <= LONGEST)], axis=0)
    hundredths = np.arange(5, 100, 5)

    def capped(rows, most):
        rows = rows[rng.permutation(len(rows))]
        rows = rows[np.argsort(rows[:, 0], kind="stable")]
        return rows[np.arange(len(rows)) - np.searchsorted(rows[:, 0], rows[:, 0]) < most]

    letters = np.zeros((2, 15, 4))
    for i, path in enumerate(reads):
        with gzip.open(path, "rt") as f:
            for k, line in zip(range(800_000), f):
                if k % 4 == 1 and len(line) > 20:
                    for c in range(15):
                        if line[c] != "N":
                            letters[i, c, "ACGT".index(line[c])] += 1
    c = capped(p[size[p[:, 0]] >= 1000], 300)
    part = np.minimum(((c[:, 1] + 0.5) / (size[c[:, 0]] - c[:, 2] + 1) * PARTS).astype(int), PARTS - 1)
    # Depth of a hundred fragments, in windows of 50 bases.
    n, uneven = np.bincount(p[:, 0], minlength=len(size)), {}
    for i in np.flatnonzero((n >= 100) & (size >= 1000) & (size <= 5000)):
        x = p[np.searchsorted(p[:, 0], i) : np.searchsorted(p[:, 0], i + 1)]
        x = x[rng.permutation(len(x))[:100]]
        step = np.bincount(x[:, 1], minlength=size[i] + 1) - np.bincount(np.minimum(x[:, 1] + x[:, 2], size[i]), minlength=size[i] + 1)
        depth = np.cumsum(step)[: size[i] // 50 * 50].reshape(-1, 50).mean(1)
        uneven[names[i]] = depth.std() / depth.mean()
    some = capped(p, 50)
    some = some[rng.permutation(len(some))[:60_000]]
    gc = [100 * sum(map(seqs[names[t]][a : a + f].count, "GC")) / f for t, a, f, _ in some]
    return dict(length=np.percentile(capped(p[size[p[:, 0]] >= 2000], 500)[:, 2], hundredths), letters=100 * letters / letters.sum(2, keepdims=True),
                place=100 * np.bincount(part, minlength=PARTS) / len(c), uneven=uneven, gc=np.percentile(gc, hundredths))


def apart(a, b):
    """Five distances of set b from the real run a."""
    both = a["uneven"].keys() & b["uneven"].keys()
    far = lambda k: np.abs(a[k] - b[k]).mean()
    uneven = np.log(np.median([b["uneven"][k] for k in both]) / np.median([a["uneven"][k] for k in both]))
    return [far("length") / a["length"][9], far("letters"), far("place"), abs(uneven), far("gc")]


def main():
    task, runs = sys.argv[1], sys.argv[2:]
    folder = lambda run: HOME / "runs" / run
    shares = lambda run: json.loads((folder(run) / "main.json").read_text())
    if task == "prepare":
        for run in runs:
            d, seqs = folder(run), transcripts(RUNS[run]["species"])
            cut = expression(d, RUNS[run]["species"], [d / f"{run}_{i}.fastq.gz" for i in (1, 2)])
            (d / "main.json").write_text(json.dumps(main_transcripts(d / "salmon/quant.sf")))
            place(d, seqs, shares(run), cut)
    elif task == "learn":
        for run in runs:
            (folder(run) / "habits.json").write_text(json.dumps(habits(folder(run), shares(run))))
    elif task == "library":
        read = lambda home, file: [json.loads((home / "runs" / x["run"] / "habits.json").read_text()) for x in json.loads(file.read_text()) if x["part"] == "learn"]
        animals = library(read(HOME, ROOT / "benchmark/records/rna.json"))
        # Wrong letters near primers were measured on human and mouse only.
        bacteria = [h | {"primers": animals["usual"]["primers"]} for h in read(HOME / "bac", ROOT / "benchmark/records/rna-bacteria.json")]
        bacteria = library(bacteria, stepping(bacteria))
        (ROOT / "src/rna.json").write_text(json.dumps(dict(animals=animals, bacteria=bacteria), separators=(",", ":")) + "\n")
    elif task == "simulate":
        run, program = runs
        x, d, out = RUNS[run], folder(run), folder(run) / "mimik"
        out.mkdir(exist_ok=True)
        pairs = json.loads((d / "salmon/aux_info/meta_info.json").read_text())["num_mapped"]
        call(program, "rna", "--transcriptome", HOME / f"ref/{x['species']}.tx.fa.gz", "--expression", d / "salmon/quant.sf", "--model", x["model"], "--reads", pairs,
             "--read-length", x["cycles"], "--strand", x["strand"], "--seed", 1, "--output", out / "reads", "--overwrite")
        cut = expression(out, x["species"], [out / f"reads_R{i}.fastq.gz" for i in (1, 2)])
        place(out, transcripts(x["species"]), shares(run), cut)
    elif task == "judge":
        judge([r for r, x in RUNS.items() if x["part"] == "test"], folder, shares)
    else:
        sys.exit(__doc__)


def judge(runs, folder, shares):
    seqs, seen = {s: transcripts(s) for s in {RUNS[r]["species"] for r in runs}}, {}
    for r in runs:
        ours, x = folder(r) / "mimik", (shares(r), seqs[RUNS[r]["species"]])
        seen[r] = measures(folder(r), [folder(r) / f"{r}_{i}.fastq.gz" for i in (1, 2)], *x), measures(ours, [ours / f"reads_R{i}.fastq.gz" for i in (1, 2)], *x)
    closer = np.zeros(5, int)
    for r in runs:
        mimik = apart(*seen[r])
        other = np.median([apart(seen[r][0], seen[q][0]) for q in runs if q != r and RUNS[q]["species"] == RUNS[r]["species"]], 0)
        closer += mimik < other
        print(r, *(f"{a:.3f} | {b:.3f}" for a, b in zip(mimik, other)), sep=" | ")
    for name, n in zip(("fragment length", "letters", "place", "evenness", "GC"), closer):
        print(f"{name}: closer than another real run in {n} of {len(runs)},", "passed" if 3 * n >= 2 * len(runs) else "failed")


if __name__ == "__main__":
    main()
