"""Copied molecules and places that catch many reads, measured on training runs. See reports/TRAPS.md.

python benchmark/traps.py measure NAME    counts both in the training runs of a model, writes reads of the model on some of the same
                                          genomes, and keeps in traps.json what the model lacks
python benchmark/traps.py store NAME      puts what the model "takes" of traps.json into it. Its other tables stay as they are, byte for byte
"""

import json
import re
import subprocess
import sys
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pysam
from scipy.optimize import nnls
from scipy.stats import binom

import gather
import label
import many

KEPT, OUT = many.HERE / "records/traps.json", Path("data/traps")
GENOME, DEPTH, SEED = 2_500_000, 22, 21
STRENGTHS = np.array([0.1, 0.2, 0.3, 0.45, 0.6, 0.8])      # as in src/illumina/traps.rs
BINS = [3, 4, 5, 6, 8, 11, 99]                            # molecules that agree
COMPLEMENT = np.array([3, 2, 1, 0, 4])


def bare(path):
    """Text of a model without the two tables."""
    return re.sub(r',"copies":[^,]*,"traps":\[[^]]*\]', "", label.gzip.open(path).read().decode())


def copies(run):
    """Share of molecules that begin and end where another one does, on the same strand."""
    seen, n = Counter(), 0
    with pysam.AlignmentFile(str(many.home(run) / "map.bam")) as f:
        for r in f:
            if not r.flag & 0xF04 and not r.is_reverse and r.is_proper_pair and r.template_length > 0 and r.mapping_quality >= 20:
                seen[r.reference_id, r.reference_start, r.template_length] += 1
                n += 1
    return sum(k - 1 for k in seen.values()) / n


def errors(run, bam):
    """Every wrong letter at a known place [place, letter, strand, molecule, its start and length, quality], depth by strand, the genome
    and what is known of it."""
    ref, known = many.genome(run)
    rows, depth, seqs, good, base, left = [], [], [], [], 0, GENOME
    with pysam.AlignmentFile(str(bam)) as f:
        for n in sorted(ref, key=lambda n: -len(ref[n])):
            if left <= 0 or len(ref[n]) < 10_000:
                continue
            size = min(len(ref[n]), left)
            left -= len(ref[n])
            s, k, d = gather.CODE[np.frombuffer(ref[n][:size].encode(), np.uint8)], known[n][:size] == 1, np.zeros((2, size + 1), np.int32)
            for r in f:
                if r.flag & 0xF04 or r.mapping_quality < 20 or not r.is_proper_pair or r.reference_name != n or r.reference_end > size:
                    continue
                b = gather.CODE[np.frombuffer(r.query_sequence.encode(), np.uint8)] if r.get_tag("NM") else None
                q = r.query_qualities
                who = zlib.crc32(r.query_name.encode()), min(r.reference_start, r.next_reference_start), abs(r.template_length)
                p, i, strand = r.reference_start, 0, int(r.is_reverse)
                for op, m in r.cigartuples:
                    if op in (0, 7, 8):
                        d[strand, p] += 1
                        d[strand, p + m] -= 1
                        if b is not None:
                            off = np.flatnonzero((b[i:i + m] != s[p:p + m]) & (b[i:i + m] < 4) & (s[p:p + m] < 4) & k[p:p + m])
                            rows += [(base + p + int(o), int(b[i + o]), strand, *who, q[i + o]) for o in off]
                    p += m if op in (0, 2, 3, 7, 8) else 0
                    i += m if op in (0, 1, 4, 7, 8) else 0
            f.reset()
            depth.append(np.cumsum(d, 1)[:, :-1])
            seqs.append(s)
            good.append(k)
            base += size
    return np.array(rows, np.int64).reshape(-1, 7), np.concatenate(depth, 1), np.concatenate(seqs), np.concatenate(good)


def places(rows, depth, seq, good, share):
    """Places for every million letters where so many molecules make the same error on one strand only, how many of them traps of each
    strength would give, and the letters and qualities of those with four molecules or more. `share` of the depth are copies."""
    rows = rows[np.unique(np.stack([rows[:, 0] * 8 + rows[:, 1] * 2 + rows[:, 2], rows[:, 4] * 4000 + rows[:, 5]], 1), axis=0, return_index=True)[1]]
    n = np.bincount(rows[:, 0] * 8 + rows[:, 1] * 2 + rows[:, 2], minlength=len(seq) * 8).reshape(len(seq), 4, 2)
    ok = good & (seq < 4) & (depth.min(0) >= 5)
    n = np.where((n[:, :, ::-1] == 0) & ok[:, None, None], n, 0)      # what the other strand shows too is no error of the machine
    per = 1e6 / ok.sum()
    seen = np.array([((n >= a) & (n < b)).sum() for a, b in zip(BINS, BINS[1:])]) * per
    often, deep = np.bincount(np.minimum(depth[:, ok].ravel(), 60), minlength=61), np.round(np.arange(61) * (1 - share)).astype(int)
    due = np.array([[(often * (binom.cdf(b - 1, deep, p) - binom.cdf(a - 1, deep, p))).sum() for p in STRENGTHS] for a, b in zip(BINS, BINS[1:])]) * per
    at, letter, strand = np.nonzero(n >= 4)
    true, wrong = np.where(strand == 0, seq[at], COMPLEMENT[seq[at]]), np.where(strand == 0, letter, COMPLEMENT[letter])
    bases = np.bincount(np.concatenate([seq[ok], COMPLEMENT[seq[ok]]]), minlength=5)[:4]
    return seen, due, np.bincount(true * 4 + wrong, minlength=16), bases / bases.sum(), rows[n[rows[:, 0], rows[:, 1], rows[:, 2]] >= 4, 6]


def real(run):
    share = copies(run)
    x = errors(run, many.home(run) / "map.bam")
    return share, places(*x, share)


def made(args):
    """The same for reads of the model, thinned to the depth of the real run."""
    run, model = args
    folder = OUT / run
    folder.mkdir(parents=True, exist_ok=True)
    left, text = GENOME, ""
    for n, s in sorted(many.genome(run)[0].items(), key=lambda x: -len(x[1])):
        if left > 0 and len(s) >= 10_000:
            text, left = text + f">{n}\n{s[:left]}\n", left - len(s)
    (folder / "ref.fa").write_text(text)
    cycles = min(next(r["seen"]["cycles"] for x in gather.book().values() for r in x["runs"] if r["run"] == run), max(model["lengths"]))
    subprocess.run([str(many.MIMIK), "dna", "--reference", str(folder / "ref.fa"), "--model", model["path"], "--coverage", str(DEPTH), "--seed", str(SEED), "--threads", "1", "--read-length", str(cycles),
                    "--overwrite", "--output", str(folder / "m")], check=True, capture_output=True)
    many.align(folder, "sr", "ref.fa", ["m_R1.fastq.gz", "m_R2.fastq.gz"], "map.bam")
    rows, depth, seq, good = errors(run, folder / "map.bam")
    share = min(1.0, errors(run, many.home(run) / "map.bam")[1][:, good].mean() / depth[:, good].mean())
    rows = rows[rows[:, 3] * 2654435761 % 2**32 < share * 2**32]
    return places(rows, np.random.default_rng(1).binomial(depth, share), seq, good, 0)


def measure(name, most=12):
    kept = json.loads(KEPT.read_text()) if KEPT.exists() else {}
    before = kept.get(name, {})      # NovaSeq 6000 learned from runs of the search by organism, so they are listed there
    learn = before.get("learned") or [r["run"] for r in many.parts(*many.TESTS.get(name, (name, "older")))[0]]
    some = before.get("compared", learn[:most])
    text, path = bare(f"data/models/{name}.mimik"), OUT / f"{name}.mimik"
    OUT.mkdir(parents=True, exist_ok=True)
    label.store(path, text)
    profile = json.loads(text)["profile"]
    model, alphabet = dict(path=str(path), lengths=profile["lengths"]), np.array(profile["alphabet"])
    with ProcessPoolExecutor(5) as pool:
        there, here = list(pool.map(real, learn)), list(pool.map(made, [(r, model) for r in some]))
    usual = lambda x: np.exp(np.mean([np.log(y[0] + 0.15) for y in x], 0))
    want, have = usual([x for _, x in there]), usual(here)
    due, weight = np.mean([x[1] for _, x in there], 0), 1 / np.sqrt(3 * want + 1)
    traps, _ = nnls(due * weight[:, None], np.maximum(want - have, 0) * weight)
    letters = sum(x[2] / x[2].sum() for _, x in there if x[2].sum() > 20)
    often = (letters / letters.sum()).reshape(4, 4) / np.mean([x[3] for _, x in there], 0)[:, None] * traps.sum()
    share = float(np.median([s for s, _ in there]))
    # Other machine versions write other values, so each counts as the nearest of the model.
    quality = np.mean([np.bincount(np.abs(x[4][:, None] - alphabet).argmin(1), minlength=len(alphabet)) / len(x[4]) for _, x in there if len(x[4]) >= 80], 0)
    table = [float(f"{x:.4g}") for x in [*often.ravel(), *traps / traps.sum(), *quality / quality.sum()]]
    KEPT.write_text(json.dumps({**kept, name: {**before, **dict(copies=round(share, 4), traps=table, takes=before.get("takes", []), compared=some)}}, indent=1) + "\n")
    print(name, f"copies {share:.3f}; places where {BINS[:-1]} molecules agree, per million letters: real {want.round(1)}, model {have.round(1)}, with traps {(have + due @ traps).round(1)}")


def store(name):
    path, x = Path(f"data/models/{name}.mimik"), json.loads(KEPT.read_text())[name]
    text = bare(path)
    assert text.endswith("]}}")
    copies, traps = x["copies"] if "copies" in x["takes"] else 0.0, x["traps"] if "traps" in x["takes"] else []
    label.store(path, text[:-2] + f',"copies":{copies},"traps":{json.dumps(traps, separators=(",", ":"))}' + "}}")


if __name__ == "__main__":
    {"measure": measure, "store": store}[sys.argv[1]](sys.argv[2])
