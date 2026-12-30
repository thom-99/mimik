"""Learning from many runs and judging by others. Every run lies on the genome of its own sample, see gather.py.

many.py train PROFILE KIND            data/train/PROFILE-KIND-many: pieces of the genomes of all training runs, equally deep
many.py mix PROFILE KIND HUMAN MB [one]   data/train/PROFILE-KIND-mixed: half the bases from human cells in data/train/HUMAN, half from all training
                                      runs. With "one" the human cells count as one laboratory among the others
many.py write PROFILE KIND LABEL MODEL [vary]   reads of a model on the genome of every validation run
many.py judge PROFILE KIND LABEL ...  is a simulated run as close to a real one as another real run is?
many.py rehearse MODEL                all steps of the final test, on validation runs
many.py final MODEL                   once, on the sealed runs, after the freeze. Results are kept in final2.json
many.py show                          them as a table

Runs count in the order of the draw. The first VALID of a kind are for validation, but at most half of them, the others for training.
A later draw leaves both parts as they were and fills up the validation first, again with at most half of its runs.

The question has to be asked across genomes, as no two runs share one. For two real runs i and j, a classifier learns to tell
reads of i from reads of j. Then simulated reads take the place of j, on the genome of j. Both times the genomes are the same two,
so whatever they add is in both numbers. The classifier sees qualities and errors, but neither the bases nor what comes from the
library: short reads are cut to one length, and only whole ones from longer fragments count. Clipped ends of long reads are left out.
The difference is taken in units of d', which has no upper end where areas do: 0.76 stands for one, 0.92 for two and 0.98 for three
standard deviations between two sets."""

import collections
import fcntl
import gzip
import hashlib
import json
import os
import subprocess
import sys
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam
from scipy.stats import norm, t as student

import gather
import realism
from freeze import frozen
from provenance import HERE, NOTE, aside, make, replace, sha, version
from regions import ROOT as TRAINED

HOME = Path("data/many")
MIMIK = Path("target/release/mimik")
VALID = 8
SAME = {"miseq"}     # its last letter is much worse than all others, so only runs with the same number of cycles go together. Others may differ by one
CUT = {"novaseq-x": 145, "nextseq-2000": 145, "novaseq-6000": 145, "hiseq-2500": 249}   # common length of short reads in a comparison, all cycles but the last otherwise
# Bases of genome from every training run by paired or not, the depth, and how far molecules may reach beyond a piece.
PIECES, SPAN, DEEP, MARGIN = 2, {True: 70_000, False: 270_000}, 15, {True: 2_000, False: 40_000}
MOLECULES = {True: 8000, False: 1500}
CLIPS = [5, 6]        # where `realism.measure` keeps the clipped ends of long reads
GENOME = 3_000_000    # of every genome in a panel
# Models that a final test is about, with the runs they are held against. Two platforms write other quality values since their
# last update, and a model writes one kind. NovaSeq 6000 is not here, as its model passed the first final test and stayed.
TESTS = {"miseq": ("miseq", "whole scale"), "nextseq-2000": ("nextseq-2000", "older"), "nextseq-2000-q40": ("nextseq-2000", "newer"),
         "novaseq-x": ("novaseq-x", "older"), "novaseq-x-q9": ("novaseq-x", "newer"), "revio-hifi": ("revio-hifi", "older"), "sequel2-hifi": ("sequel2-hifi", "whole scale"),
         "ont-r10-sup": ("ont-r10-sup", "whole scale"), "ont-r10-hac": ("ont-r10-hac", "whole scale")}
RESULTS, FORMER = HERE / "final2.json", Path("data/models-before-20261229")
WANTED, FEWEST = 8, 4 # runs in a final test, and those that a verdict needs
SAME_RUN = 0.2        # d' between halves of one run, at which something is wrong with the comparison itself
NEAR = 0.3            # d' by which a simulated run may lie further away than a real one
LEVEL = 0.05


def usable(profile, kind, part="open", wide=False):
    """Runs of one kind without fault, in the order of the draw. The open ones say how many cycles are usual. Those drawn by kind of
    organism are left out unless asked for, so that former trainings can be repeated."""
    of = lambda part: [r for r in gather.book()[profile]["runs"] if r["part"] == part and r.get("kind") == kind and r.get("why") == [] and (wide or "group" not in r)]
    runs, cycles = of(part), [r["seen"]["cycles"] for r in of("open")]
    if not runs or not gather.KINDS[profile][2]:
        return runs
    most = max(sorted(set(cycles)), key=cycles.count)
    return [r for r in runs if abs(r["seen"]["cycles"] - most) <= (profile not in SAME)]


def parts(profile, kind):
    """Runs for training and for validation. Those with a laboratory in their record come from the third draw. A run that a finished final
    test has opened can test nothing any more, so it may teach. Chloroplasts only teach, as few reads come from them."""
    learn, valid = [r for r in usable(profile, kind, "sealed") if r.get("tested")] + [r for r in usable(profile, kind) if r.get("plastid")], []
    for late in (False, True):
        runs = [r for r in usable(profile, kind) if ("lab" in r) == late and not r.get("plastid")]
        first = min(VALID - len(valid), len(runs) // 2)
        learn, valid = learn + runs[first:], valid + runs[:first]
    return learn, valid


def home(run):
    return gather.HOME / "runs" / run


def genome(run):
    """Sequence and places that agree with it."""
    with pysam.FastxFile(str(home(run) / "ref.fa")) as f:
        ref = {r.name: r.sequence for r in f}
    with np.load(home(run) / "known.npz") as z:
        return ref, {n: z[n] for n in ref}


def pieces(known, span, count, seed):
    """Places of a genome to learn from, at random among those that are mostly known. Few long ones are missing in broken genomes."""
    rng, out = np.random.default_rng(seed), []
    names = sorted(known, key=lambda n: -len(known[n]))
    for size in (span, span // 2, span // 4, span // 8):
        while sum(b - a for _, a, b in out) < span * count - size // 2:
            free = [(n, a) for n in names for a in range(0, len(known[n]) - size + 1, size) if known[n][a:a + size].mean() > 0.7 and not any(n == m and a < y and x < a + size for m, x, y in out)]
            if not free:
                break
            n, a = free[rng.integers(len(free))]
            out.append((n, a, a + size))
    return out


def molecules(bam, paired, places=None, keep=1.0):
    """Whole molecules as FASTQ text by where they begin. `places` limits them, `keep` thins them by name."""
    out, mates = [], {}
    with pysam.AlignmentFile(str(bam)) as f:
        for k, r in ((k, r) for k, p in enumerate(places or [None]) for r in (f.fetch(p[0], p[1], p[2] + (MARGIN[True] if paired else 0)) if p else f)):
            if r.flag & 0x904 or r.query_qualities is None or zlib.crc32(b"keep " + r.query_name.encode()) >= keep * 2**32:
                continue
            text = f"@{r.query_name}\n{r.get_forward_sequence()}\n+\n{pysam.array_to_qualitystring(r.get_forward_qualities())}\n"
            if not paired:
                if places is None or places[k][1] <= r.reference_start < places[k][2]:
                    out.append((text,))
            elif (mate := mates.pop((k, r.query_name), None)) is None:
                mates[k, r.query_name] = text, r.reference_name, r.reference_start
            elif mate[1] == r.reference_name and (places is None or places[k][1] <= min(mate[2], r.reference_start) < places[k][2]):
                out.append((text, mate[0]) if r.is_read1 else (mate[0], text))
    return out


def fastq(folder, name, records):
    files = [folder / f"{name}_{i + 1}.fq" for i in range(len(records[0]))]
    for f, texts in zip(files, zip(*records)):
        f.write_text("".join(texts))
    return [f.name for f in files]


def shorter(text, length):
    """The first bases of a read."""
    return "\n".join(x[:length] if k in (1, 3) else x for k, x in enumerate(text.rstrip("\n").split("\n"))) + "\n"


# Some files hold another number for the same quality, 41 for 40 or 0 for 2. A model of both would mix them in one file.
SAME_VALUE = str.maketrans({chr(33 + a): chr(33 + b) for a, b in ((41, 40), (0, 2))})


def usual(text):
    *rest, quality = text.rstrip("\n").split("\n")
    return "\n".join([*rest, quality.translate(SAME_VALUE)]) + "\n"


def cut(records, length):
    """Whole reads only, all cut to one length. Trimmed ones would tell what somebody did to a run later."""
    return [m for m in ([shorter(t, length) for t in m] for m in records) if all(len(t.split("\n", 2)[1]) == length for t in m)]


def align(folder, preset, ref, files, out, sort=False):
    """The same mapping for all reads, real or not."""
    with (folder / "map.log").open("a") as log:
        maps = subprocess.Popen(["minimap2", "-t", "2", "-ax", preset, "-R", "@RG\\tID:1\\tSM:1", ref, *files], cwd=folder, stdout=subprocess.PIPE, stderr=log)
        try:
            subprocess.run(["samtools", *(["sort", "-m", "256M"] if sort else ["view", "-1" if out.endswith("bam") else "-h", "-F", "0x904"]), "-o", out, "-"], cwd=folder, stdin=maps.stdout, stderr=log, check=True)
        finally:        # without a reader the mapper ends as well
            maps.stdout.close()
            failed = maps.wait()
        if failed:
            raise OSError(f"mapping failed in {folder}")


def kinds(profile, kind):
    """Runs that may teach by kind of organism. Bacteria of the first draws keep their validation runs apart."""
    out = {}
    for row in parts(profile, kind)[0] + [r for r in usable(profile, kind, wide=True) if "group" in r]:
        out.setdefault(row.get("group", "bacteria"), []).append(row)
    return out


def varied(profile, kind, without, human=None):
    """Training data of all kinds of organisms but one, or of a single kind with `only-KIND`. Human reads count as one kind."""
    have = kinds(profile, kind)
    chosen = {g: rows for g, rows in have.items() if (g == without[5:] if without.startswith("only-") else g != without)}
    print(f"{profile} without {without}:", {g: len(rows) for g, rows in chosen.items()})
    people = human if human and without != "human" and not without.startswith("only-") else None
    train(profile, kind, [r for rows in chosen.values() for r in rows], f"varied-{without}", people, len(chosen))


def train(profile, kind, learn=None, name="many", human=None, shares=1):
    """Pieces of the genomes of all training runs in one alignment. All runs give as many bases at the same depth, so that neither a
    deep run nor its genome counts more than others. Reads of a folder with human ones may join, one of `shares` as many as all others."""
    paired, preset = gather.KINDS[profile][2], gather.preset(profile)
    root = TRAINED / f"{profile}-{kind.replace(' ', '-')}-{name}"
    aside(root, "built again")
    root.mkdir(parents=True)
    table, bams, texts, all_ = {}, [], ([], []), 0
    learn = learn or parts(profile, kind)[0]
    most = max((r["seen"]["cycles"] for r in learn), default=0) if paired else 0
    for row in learn:
        run = row["run"]
        ref, known = genome(run)
        places = pieces(known, SPAN[paired], PIECES, zlib.crc32(run.encode()))
        if not places:
            raise SystemExit(f"{run} has no stretch that is mostly known")
        length = sum(b - a for _, a, b in places)
        got = molecules(home(run) / "map.bam", paired, places)
        if paired and (row["seen"]["tail"] < 0.3 or profile == "hiseq-2500" and row["seen"]["cycles"] < most):
            # Adapters were cut off, even single bases of them. The last base of a whole read is then never the first one of the adapter,
            # and looks wrong wherever that was due. Without its last base the read is as good as any. The last base of a HiSeq is much
            # worse than all others, and would teach the last but one of longer reads.
            got = [tuple(shorter(t, row["seen"]["cycles"] - 1) for t in m) for m in got]
        if profile in gather.VALUES:
            got = [tuple(map(usual, m)) for m in got]
        depth = sum(len(t.split("\n", 2)[1]) for m in got for t in m) / max(1, length)
        if depth > DEEP:
            got = [m for m in got if zlib.crc32(b"deep " + m[0].split(None, 1)[0].encode()) < DEEP / depth * 2**32]
        if not got:
            continue
        for texts_, hidden in zip(texts, (False, True)):
            texts_.append("".join(f">{run}_{n}_{a}\n{''.join(c if k else 'N' for c, k in zip(s, known[n][a:e])) if hidden else s}\n" for n, a, b in places for e in [min(len(ref[n]), b + MARGIN[paired])] for s in [ref[n][a:e]]))
        (root / "own.fa").write_text(texts[0][-1])
        align(root, preset, "own.fa", fastq(root, "own", got), f"{run}.bam", sort=True)
        bams.append(f"{run}.bam")
        all_ += sum(len(t.split("\n", 2)[1]) for m in got for t in m)
        table[run] = dict(species=row["species"], molecules=len(got), genome=length, depth=round(min(depth, DEEP), 1))
        print(run, table[run], flush=True)
    if human:
        source = TRAINED / human
        with pysam.AlignmentFile(str(source / "train.bam")) as f:
            share = min(0.99999, all_ / shares / sum(r.query_length or 0 for r in f if not r.flag & 0x904))
        subprocess.run(["samtools", "view", "-b", "-s", f"{7 + share:.5f}", "-o", str(root / "human.bam"), str(source / "train.bam")], check=True)
        bams.append("human.bam")
        table["human"] = round(share, 3)
        for texts_, file in zip(texts, ("ref.fa", "masked.fa")):
            texts_.append((source / file).read_text())
    (root / "ref.fa").write_text("".join(texts[0]))
    (root / "masked.fa").write_text("".join(texts[1]))
    subprocess.run(["samtools", "merge", "-f", "-c", "-o", "train.bam", *bams], cwd=root, check=True)
    subprocess.run(["samtools", "index", "train.bam"], cwd=root, check=True)
    for f in [*bams, "own.fa", *(p.name for p in root.glob("own_*.fq"))]:
        (root / f).unlink()
    (root / "runs.json").write_text(json.dumps(table, indent=1))


def mix(profile, kind, human, million, one=False):
    """Long reads of human cells and of all training runs, half the bases each or as many from the cells as from any other laboratory. Every laboratory gives as many, from places in its genome
    that lie apart, so that a model learns neither one genome nor one laboratory by heart. Runs of one laboratory share its part."""
    source, root = TRAINED / human, TRAINED / f"{profile}-{kind.replace(' ', '-')}-mixed"
    aside(root, "built again")
    root.mkdir(parents=True)
    learn = parts(profile, kind)[0]
    labs = collections.Counter(r.get("lab") or r["run"] for r in learn)
    people = million * 1e6 / (len(labs) + 1 if one else 2)
    with pysam.AlignmentFile(str(source / "train.bam")) as f:
        share = min(0.99999, people / sum(r.query_length or 0 for r in f if not r.flag & 0x904))
    subprocess.run(["samtools", "view", "-b", "-s", f"{7 + share:.5f}", "-o", str(root / "human.bam"), str(source / "train.bam")], check=True)
    bams, texts, table = ["human.bam"], ([(source / "ref.fa").read_text()], [(source / "masked.fa").read_text()]), {"human": round(share, 3)}
    for row in learn:
        run = row["run"]
        each = (million * 1e6 - people) / len(labs) / labs[row.get("lab") or run]
        ref, known = genome(run)
        # The fewer letters a run gives, the shorter its stretch, as thin reads teach no errors.
        size = min(SPAN[False], round(each / DEEP))
        places = pieces(known, size, max(1, round(each / DEEP / size)), zlib.crc32(run.encode()))
        got = molecules(home(run) / "map.bam", False, places)
        keep = each / sum(len(m[0].split("\n", 2)[1]) for m in got)
        got = [m for m in got if zlib.crc32(b"deep " + m[0].split(None, 1)[0].encode()) < keep * 2**32]
        for texts_, hidden in zip(texts, (False, True)):
            texts_.append("".join(f">{run}_{n}_{a}\n{''.join(c if k else 'N' for c, k in zip(s, known[n][a:e])) if hidden else s}\n" for n, a, b in places for e in [min(len(ref[n]), b + MARGIN[False])] for s in [ref[n][a:e]]))
        (root / "own.fa").write_text(texts[0][-1])
        align(root, gather.preset(profile), "own.fa", fastq(root, "own", got), f"{run}.bam", sort=True)
        bams.append(f"{run}.bam")
        table[run] = dict(species=row["species"], molecules=len(got), megabases=round(sum(len(m[0].split("\n", 2)[1]) for m in got) / 1e6, 1), genome=sum(b - a for _, a, b in places))
        print(run, table[run], flush=True)
    (root / "ref.fa").write_text("".join(texts[0]))
    (root / "masked.fa").write_text("".join(texts[1]))
    subprocess.run(["samtools", "merge", "-f", "-c", "-o", "train.bam", *bams], cwd=root, check=True)
    subprocess.run(["samtools", "index", "train.bam"], cwd=root, check=True)
    for f in [*bams, "own.fa", *(p.name for p in root.glob("own_*.fq"))]:
        (root / f).unlink()
    (root / "runs.json").write_text(json.dumps(table, indent=1))


def length_of(profile, run):
    """The last base is left out, as runs without adapters lack one of the four there."""
    return CUT.get(profile) or next(r["seen"]["cycles"] for r in gather.book()[profile]["runs"] if r["run"] == run) - 1


def stage(profile, run):
    """The genome of a run for judging, with its real reads on it. Runs are cut to the same number of molecules."""
    paired, folder = gather.KINDS[profile][2], HOME / profile / run
    source = home(run) / "map.bam"
    # Real reads from before 30 December 2026 have no note of their origin, but were all checked.
    if (folder / "real").exists() and not ((folder / "real" / NOTE).exists() and source.exists()):
        return folder
    inputs = dict(stage="real reads", source=[source.stat().st_size, source.stat().st_mtime_ns], genome=GENOME, molecules=MOLECULES[paired],
                  length=length_of(profile, run) if paired else None, preset=gather.preset(profile), aligner=version("minimap2"))
    make(folder / "real", inputs, lambda new: real(profile, run, new))
    return folder


def mapped(folder, preset, files):
    """Maps reads and tells what came of it."""
    align(folder, preset, "../ref.fa", files, "map.bam")
    count = 0
    for f in files:
        with pysam.FastxFile(str(folder / f)) as reads:
            count += sum(1 for _ in reads)
    on = int(subprocess.run(["samtools", "view", "-c", "map.bam"], cwd=folder, capture_output=True, text=True, check=True).stdout)
    if not on:
        raise OSError(f"no read of {folder} lies on its genome")
    return dict(output="map.bam", reads=count, mapped=on)


def real(profile, run, new):
    paired, folder = gather.KINDS[profile][2], new.parent
    ref, known = genome(run)
    names, left = [], GENOME
    for n in sorted(ref, key=lambda n: -len(ref[n])):
        if left > 0 and len(ref[n]) >= 10_000:
            names.append(n)
            left -= len(ref[n])
    replace(folder / "ref.fa", lambda p: p.write_text("".join(f">{n}\n{ref[n][:GENOME]}\n" for n in names)))
    replace(folder / "known.npz", lambda p: np.savez_compressed(p, **{n: known[n][:GENOME] for n in names}))
    got = [m for m in molecules(home(run) / "map.bam", paired, [(n, 0, min(len(ref[n]), GENOME) - (0 if paired else 1)) for n in names])]
    got.sort(key=lambda m: zlib.crc32(b"real " + m[0].split(None, 1)[0].encode()))
    if paired:
        got = cut(got, length_of(profile, run))
    return mapped(new, gather.preset(profile), fastq(new, "m", got[:int(1.5 * MOLECULES[paired])]))


def write(profile, run, label, model, more=(), seed=11):
    """Reads of a model on the genome of a run."""
    paired, folder = gather.KINDS[profile][2], stage(profile, run)
    program = Path(os.environ.get("MIMIK") or MIMIK).resolve()
    row = next(r for r in gather.book()[profile]["runs"] if r["run"] == run)
    with pysam.FastxFile(str(folder / "ref.fa")) as f:
        size = sum(len(r.sequence) for r in f)
    cycles = row["seen"]["cycles"]
    if paired:  # a model may know shorter reads only
        with gzip.open(model) as f:
            cycles = min(cycles, max(json.load(f)["profile"]["lengths"]))
    bases = 1.7 * MOLECULES[paired] * (2 * cycles if paired else row["length"])
    ask = ["--coverage", f"{bases / size:.6f}", "--seed", str(seed), "--threads", "2", *(["--read-length", str(cycles)] if paired else []), *more]
    inputs = dict(stage="simulated reads", model=sha(model), program=sha(program), reference=sha(folder / "ref.fa"), arguments=ask, length=length_of(profile, run) if paired else None,
                  preset=gather.preset(profile), aligner=version("minimap2"))

    def build(new):
        subprocess.run([str(program), "dna", "--reference", "../ref.fa", "--model", str(Path(model).resolve()), "--output", "m", *ask], cwd=new, check=True, capture_output=True)
        files = ["m_R1.fastq.gz", "m_R2.fastq.gz"] if paired else ["m.fastq.gz"]
        if paired:
            with pysam.FastxFile(str(new / files[0])) as a, pysam.FastxFile(str(new / files[1])) as b:
                texts = [tuple(f"@{r.name}\n{r.sequence}\n+\n{r.quality}\n" for r in m) for m in zip(a, b)]
            files = fastq(new, "m", cut(texts, length_of(profile, run)))
        return mapped(new, gather.preset(profile), files)
    make(folder / label, inputs, build)


def sequence_length(folder):
    with pysam.AlignmentFile(str(realism.alignment(folder))) as f:
        return next(r.query_length for r in f if r.query_sequence)


def features(args):
    """What the classifier sees of one set: qualities, errors and how they go together."""
    folder, label, paired = args
    with pysam.FastxFile(str(folder / "ref.fa")) as f:
        ref = {r.name: realism.CODE[np.frombuffer(r.sequence.encode(), np.uint8)] for r in f}
    with np.load(folder / "known.npz") as z:
        mask = {n: z[n] == 1 for n in ref}
    (_, quality, alignment, link), place = realism.load(folder / label, ref, mask, paired)
    # Fragment lengths come from the library, and what is left of adapters at the ends of long reads from whoever trimmed them.
    alignment = np.delete(alignment, -1 if paired else CLIPS, 1)
    x = np.concatenate([quality, alignment, link], 1)
    long_ = place[:, 2] - place[:, 1] >= int(sequence_length(folder / label)) + 20 if paired else np.ones(len(x), bool)
    x = x[(place[:, 3] >= 50) & long_]
    return x[np.random.default_rng(1).permutation(len(x))[:MOLECULES[paired]]]


def apart(a, b, seed=1):
    """How far two sets lie apart, in d'."""
    return deviations(areas(a, b, seed), min(len(a), len(b)))


def compared(a, b, seed=1):
    """The same, remembered by everything that goes into it, so a changed number, rule or tool never meets an old result."""
    import sklearn
    code = hashlib.sha256(repr((a.shape, a.dtype, b.shape, b.dtype, seed, sha(__file__), sha(realism.__file__), sklearn.__version__, np.__version__)).encode())
    code.update(a.tobytes() + b.tobytes())
    kept = HOME / "compared" / code.hexdigest()[:2] / f"{code.hexdigest()}.json"
    if kept.exists():
        return json.loads(kept.read_text())["d"]
    halves = areas(a, b, seed)
    kept.parent.mkdir(parents=True, exist_ok=True)
    n = min(len(a), len(b))
    d = float(deviations(halves, n))
    replace(kept, lambda p: p.write_text(json.dumps(dict(d=d, areas=halves, molecules=n, seed=seed))))
    return d


def deviations(areas, n):
    # An area of one would be infinitely far, so half a pair of molecules is left in doubt.
    return 2**0.5 * norm.ppf(np.clip(np.mean(areas), 1 / n, 1 - 1 / n))


def areas(a, b, seed):
    """Trees learn from one half and are judged by the other, and the other way round."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    n = min(len(a), len(b))
    x, y, half = np.concatenate([a[:n], b[:n]]), np.repeat([0, 1], n), np.tile(np.arange(n) % 2, 2)
    out = []
    for h in (0, 1):
        m = HistGradientBoostingClassifier(max_iter=100, learning_rate=0.1, random_state=seed).fit(x[half != h], y[half != h])
        out.append(float(realism.area(m.predict_proba(x[half == h])[:, 1], y[half == h])))
    return out


def interval(table, level=LEVEL):
    """Mean of a table of run pairs, whose rows and columns are the same runs, and its interval. A run in two pairs counts once, so
    every run is left out in turn."""
    n, value = len(table), lambda keep: np.nanmean(table[np.ix_(keep, keep)])
    all_, left = np.arange(n), None
    left = np.array([value(np.delete(all_, k)) for k in range(n)])
    half = student.ppf(1 - level, n - 1) * np.sqrt((n - 1) / n * ((left - left.mean()) ** 2).sum())
    middle = value(all_)
    return middle, middle - half, middle + half


def verdict(low, high, margin=NEAR):
    return "as close" if high < margin else "further" if low > margin else "inconclusive"


def judge(profile, runs, labels, most=6):
    """Every run i against others j. Simulated reads stand for j."""
    paired, n = gather.KINDS[profile][2], len(runs)
    folders = [stage(profile, r) for r in runs]
    # Every run meets the same number of others.
    pairs = [(i, (i + d) % n) for i in range(n) for d in range(1, min(most, n - 1) + 1)]
    with ProcessPoolExecutor(int(os.environ.get("JOBS", 4))) as pool:
        jobs = [(f, label, paired) for label in ("real", *labels) for f in folders]
        sets = dict(zip([(j[1], j[0].name) for j in jobs], pool.map(features, jobs)))
        tasks = [(i, j, label) for i, j in pairs for label in ("real", *labels)] + [(i, i, label) for i in range(n) for label in labels]
        found = dict(zip(tasks, pool.map(compared, [sets[label, runs[j]] for i, j, label in tasks], [sets["real", runs[i]] for i, j, label in tasks])))
        halves = list(pool.map(compared, [sets["real", r][::2] for r in runs], [sets["real", r][1::2] for r in runs]))
    table = {label: np.full((n, n), np.nan) for label in ("real", *labels)}
    for (i, j, label), x in found.items():
        table[label][i, j] = x
    out = dict(profile=profile, runs=runs, real=round(float(np.nanmean(table["real"])), 3), halves=round(float(np.mean(halves)), 3), tools={})
    for label in labels:
        own = np.diag(table[label]).copy()
        across = table[label].copy()
        np.fill_diagonal(across, np.nan)
        middle, low, high = interval(across - table["real"])
        out["tools"][label] = dict(across=round(float(np.nanmean(across)), 3), extra=round(middle, 3), low=round(low, 3), high=round(high, 3), verdict=verdict(low, high), own=round(float(own.mean()), 3), each=[round(float(x), 2) for x in own])
    return out, table


def show(out):
    print(f"{out['profile']}: {len(out['runs'])} runs, two real runs lie {out['real']:.2f} apart, halves of one {out['halves']:.2f}")
    for label, m in out["tools"].items():
        print(f"  {label:16} {m['across']:.2f}, further than a real run by {m['extra']:+.2f} ({m['low']:+.2f} to {m['high']:+.2f}): {m['verdict']}. From the run on the same genome {m['own']:.2f}  {m['each']}")


def unseal(profile, kind):
    """Opens sealed runs in the order of the draw until enough can be compared or none is left. No run is passed over because the
    network failed."""
    left = None
    while (missing := WANTED - len(usable(profile, kind, "sealed"))) > 0:
        rows = [r for r in gather.book()[profile]["runs"] if r["part"] == "sealed" and "group" not in r]   # other kinds of organisms are for a test of their own
        closed = sum("why" not in r for r in rows)
        if not closed:
            return
        if closed == left:
            raise SystemExit("The archive does not answer. Start again later, nothing is lost")
        left = closed
        # Some faultless runs have another number of cycles and do not count here.
        gather.gather(profile, sum(r.get("why") == [] and r["kind"] == kind for r in rows) + missing, "sealed", kind)


def keep(name, out):
    """Adds a result. Several models may be tested at once."""
    gather.HOME.mkdir(parents=True, exist_ok=True)
    with (gather.HOME / "lock").open("w") as gate:
        fcntl.flock(gate, fcntl.LOCK_EX)
        kept = json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
        if name in kept:
            raise SystemExit(f"{name} was tested already")
        RESULTS.write_text(json.dumps({**kept, name: out}, indent=1) + "\n")


def test(name, sealed):
    """The new model and the one it replaces against runs that neither learned from. A verdict needs enough runs and a sound comparison."""
    (profile, kind), kept = TESTS[name], json.loads(RESULTS.read_text()) if RESULTS.exists() else {}
    if sealed:
        frozen()
        if name in kept:
            raise SystemExit(f"{name} was tested already. Its runs are used up")
        unseal(profile, kind)
    runs = [r["run"] for r in (usable(profile, kind, "sealed") if sealed else parts(profile, kind)[1])][:WANTED]
    if len(runs) < 2:
        raise SystemExit(f"{name}: {len(runs)} runs are of use, a comparison needs two")
    # Reads of another model or program must never be taken for these.
    models = dict(new=Path(f"data/models/{name}.mimik"), former=FORMER / f"{profile}.mimik")
    labels = {k: f"{k}-{sha(p)[:8]}-{sha(MIMIK)[:8]}" for k, p in models.items()}
    for run in runs:
        for k, p in models.items():
            write(profile, run, labels[k], p)
    out = judge(profile, runs, list(labels.values()))[0]
    out["tools"] = {k: out["tools"][label] for k, label in labels.items()}
    for m in out["tools"].values():
        m["verdict"] = "not sound" if abs(out["halves"]) > SAME_RUN else m["verdict"] if len(runs) >= FEWEST else "described only"
    show(out)
    if sealed:
        keep(name, out)


def table():
    print("| Model | Runs | Two real runs | New model | Difference (90% interval) | Verdict | Former model | Verdict |\n|---|---:|---:|---:|---|---|---:|---|")
    for name, x in json.loads(RESULTS.read_text()).items():
        new, old = x["tools"]["new"], x["tools"]["former"]
        print(f"| {name} | {len(x['runs'])} | {x['real']:.2f} | {new['across']:.2f} | {new['extra']:+.2f} ({new['low']:+.2f} to {new['high']:+.2f}) | {new['verdict']} | {old['across']:.2f} | {old['verdict']} |")


def main():
    warnings.filterwarnings("ignore")
    if sys.argv[1] in ("rehearse", "final"):
        return test(sys.argv[2], sys.argv[1] == "final")
    if sys.argv[1] == "show":
        return table()
    what, profile, kind, *rest = sys.argv[1:]
    learn, valid = parts(profile, kind)
    if what == "train":
        train(profile, kind)
    if what == "varied":
        varied(profile, kind, *rest)
    if what == "mix":
        mix(profile, kind, rest[0], float(rest[1]), rest[2:] == ["one"])
    if what == "write":
        for r in valid:
            write(profile, r["run"], rest[0], rest[1], ["--vary-run"] if rest[2:] else [])
    if what == "judge":
        show(judge(profile, [r["run"] for r in valid], rest)[0])


if __name__ == "__main__":
    main()
