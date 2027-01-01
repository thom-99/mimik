"""Learns from public RNA-Seq runs of bacteria, for `mimik rna --bacteria`, and tests it on others. The rule is in reports/RNA-BACTERIA.md.

    bacteria.py fetch RUN...             genome, annotation, and a million pairs from the middle of the run
    bacteria.py prepare RUN...           adapters off, pairs onto the genome, expression of the genes by Salmon
    bacteria.py learn RUN...             habits of each library, as rna.py learns them from human and mouse
    bacteria.py neighbours LABEL...      how often neighbouring genes share an RNA, and how far RNA reaches beyond its genes
    bacteria.py simulate RUN BIN LABEL   pairs of Mimik from the expression of a run. Without operons if the label is `genes`
    bacteria.py judge PART LABEL         are they closer to the run than another real run is?

Works in data/rna/bac. records/rna-bacteria.json names the runs. Needs salmon, fastp, minimap2, fastq-dump, numpy and pysam. The label `real` is the run."""
import gzip
import io
import json
import re
import subprocess
import sys
import urllib.request
import zipfile
from collections import defaultdict

import numpy as np

import rna

HOME = rna.HOME / "bac"
RUNS = {x["run"]: x for x in json.loads((rna.ROOT / "benchmark/records/rna-bacteria.json").read_text())}
# Kits take most of this RNA away, each in its own way, so it is never compared.
STABLE = ["rRNA", "tRNA", "tmRNA", "RNase_P_RNA", "SRP_RNA"]
TURN = str.maketrans("ACGTN", "TGCAN")
MOST = 1_000_000
GAPS = [-60, 0, 15, 30, 60, 100, 150, 250, 500]
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download?" + "&".join(f"include_annotation_type=GENOME_{x}" for x in ("FASTA", "GTF"))
MEASURES = ["length", "letters", "place", "evenness", "GC", "halves", "genes"]


def fetch(run):
    d = HOME / "runs" / run
    d.mkdir(parents=True, exist_ok=True)
    ask = urllib.request.Request(NCBI.format(RUNS[run]["genome"]), headers={"User-Agent": "generic-client"})
    with urllib.request.urlopen(ask, timeout=120) as r:
        z = zipfile.ZipFile(io.BytesIO(r.read()))
    for end, name in ((".fna", "genome.fa"), (".gtf", "genome.gtf")):
        (d / name).write_bytes(next(z.read(n) for n in z.namelist() if n.endswith(end)))
    first = max(0, RUNS[run]["reads"] - MOST) // 2 + 1
    rna.call("fastq-dump", "--split-3", "--origfmt", "--gzip", "-N", first, "-X", first + MOST - 1, "-O", d, run)


def genome(run):
    blocks = (HOME / "runs" / run / "genome.fa").read_text().split(">")[1:]
    return {b.split(None, 1)[0]: b.split("\n", 1)[1].replace("\n", "").upper() for b in blocks}


def genes(run):
    """Contig, start, end, strand, name and kind. A gene across the start of a circle has two lines, of which the first counts."""
    out = {}
    for line in (HOME / "runs" / run / "genome.gtf").read_text().splitlines():
        x = line.split("\t")
        if len(x) == 9 and x[2] == "gene":
            tag = lambda k: (re.search(k + ' "([^"]*)"', x[8]) or [0, ""])[1]
            out.setdefault(tag("gene_id"), (x[0], int(x[3]) - 1, int(x[4]), x[6], tag("gene_id"), tag("gene_biotype")))
    return list(out.values())


def spelled(g, seqs):
    s = seqs[g[0]][g[1] : g[2]]
    return s if g[3] == "+" else s.translate(TURN)[::-1]


def align(run, files, out):
    """Pairs on the genome: contig, start, length, whether read one runs along the plus strand."""
    import pysam
    d, rows = HOME / "runs" / run, []
    a = subprocess.Popen(["minimap2", "-ax", "sr", "-t", "3", "--secondary=no", d / "genome.fa", *files], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    with pysam.AlignmentFile(a.stdout) as f:
        names = list(f.references)
        for r in f:
            if r.is_read1 and r.is_proper_pair and not r.is_supplementary and 0 < abs(r.template_length) <= 1500:
                rows.append((r.reference_id, min(r.reference_start, r.next_reference_start), abs(r.template_length), not r.is_reverse))
    if a.wait():
        sys.exit("minimap2 failed")
    np.savez_compressed(out / "fragments.npz", f=np.array(rows, np.int32), names=names)


def trim(files, out):
    cut = [out / f"cut_{i}.fastq.gz" for i in (1, 2)]
    rna.call("fastp", "-i", files[0], "-I", files[1], "-o", cut[0], "-O", cut[1], "-Q", "-G", "-l", 20, "--detect_adapter_for_pe", "-w", 3, "-z", 1, "-j", out / "cut.json", "-h", "/dev/null")
    return cut


def letters(files, out):
    count = np.zeros((2, 15, 4))
    for i, path in enumerate(files):
        with gzip.open(path, "rt") as f:
            for k, line in zip(range(800_000), f):
                if k % 4 == 1 and len(line) > 20:
                    for c in range(15):
                        if line[c] != "N":
                            count[i, c, "ACGT".index(line[c])] += 1
    (out / "letters.json").write_text(json.dumps((100 * count / count.sum(2, keepdims=True)).tolist()))


def prepare(run):
    d, seqs = HOME / "runs" / run, genome(run)
    files = [d / f"{run}_{i}.fastq.gz" for i in (1, 2)]
    (d / "genes.fa").write_text("".join(f">{g[4]}\n{spelled(g, seqs)}\n" for g in genes(run)))
    cut = trim(files, d)
    align(run, cut, d)
    rna.call("salmon", "index", "-t", d / "genes.fa", "-i", d / "index", "-p", 3, "--keepDuplicates")
    rna.call("salmon", "quant", "-i", d / "index", "-l", "A", "-1", cut[0], "-2", cut[1], "-p", 3, "-o", d / "salmon")
    letters(files, d)


def machine(run):
    """Model, read length and strand, from the reads themselves."""
    d = HOME / "runs" / run
    with gzip.open(d / f"{run}_1.fastq.gz", "rt") as f:
        rows = [[next(f).strip() for _ in range(4)] for _ in range(20_000)]
    values, cell = {ord(c) - 33 for r in rows for c in r[3]}, RUNS[run]["machine"]
    cell = {"LH": "novaseq-x", "A0": "novaseq-6000", "VH": "nextseq-2000"}.get(rows[0][0][1:3].upper(), cell)
    model = "nextseq-2000-q40" if cell == "nextseq-2000" and max(values) >= 40 else "novaseq-x-q9" if cell == "novaseq-x" and 9 in values else cell
    return model, min(max(len(r[1]) for r in rows), 150 if model.endswith("q40") else 151), strand(run)


def maps(run):
    """The gene at every base of either strand, or -1."""
    out = {k: np.full((2, len(v) + 1), -1, np.int32) for k, v in genome(run).items()}
    for i, g in enumerate(genes(run)):
        out[g[0]][int(g[3] == "-"), g[1] : g[2]] = i
    return out


def strand(run):
    z, where = np.load(HOME / "runs" / run / "fragments.npz"), maps(run)
    f, along, all_ = z["f"][:200_000], 0, 0
    for c, name in enumerate(z["names"]):
        x = f[f[:, 0] == c]
        plus, minus = (where[str(name)][s][x[:, 1] + x[:, 2] // 2] >= 0 for s in (0, 1))
        only = plus != minus
        along, all_ = along + (plus == (x[:, 3] == 1))[only].sum(), all_ + only.sum()
    share = along / all_
    return "forward" if share > 0.85 else "reverse" if share < 0.15 else "unstranded"


def fragments(run, label):
    """Contig, start, length, strand, kind and gene of each fragment that is not stable RNA. Kinds: within a gene, over the edge of one,
    on two or more, on the other strand of a gene, between genes."""
    d = HOME / "runs" / run
    z, way, where = np.load((d if label == "real" else d / label) / "fragments.npz"), strand(run), maps(run)
    stable, rows = np.array([g[5] in STABLE for g in genes(run)]), []
    for c, name in enumerate(z["names"]):
        f, m = z["f"][z["f"][:, 0] == c], where[str(name)]
        a, b = f[:, 1], np.minimum(f[:, 1] + f[:, 2] - 1, m.shape[1] - 2)
        middle = (a + b) // 2
        plus = m[0][middle] >= 0 if way == "unstranded" else (f[:, 3] == 1) == (way == "forward")
        s = np.where(plus, 0, 1)
        first, last = m[s, a], m[s, b]
        own = np.maximum(np.maximum(first, last), m[s, middle])
        other = np.maximum(np.maximum(m[1 - s, a], m[1 - s, b]), m[1 - s, middle])
        kind = np.select([(first == last) & (first >= 0), (first >= 0) & (last >= 0), own >= 0, other >= 0], [0, 2, 1, 3], 4)
        seen = np.where(own >= 0, own, other)
        rows.append(np.column_stack([f[:, :3], plus, kind, own])[~((seen >= 0) & stable[seen])])
    return np.concatenate(rows)


def within(run, label):
    """Gene, start from its 5' end and length of the fragments within one gene, without doubles, and the kinds of all."""
    f, all_ = fragments(run, label), genes(run)
    start, end, plus = np.array([g[1] for g in all_]), np.array([g[2] for g in all_]), np.array([g[3] == "+" for g in all_])
    x = np.unique(f[f[:, 4] == 0], axis=0)
    g = x[:, 5]
    return np.column_stack([g, np.where(plus[g], x[:, 1] - start[g], end[g] - x[:, 1] - x[:, 2]), x[:, 2]]), np.bincount(f[:, 4], minlength=5)[:3], end - start, all_


def learn(run):
    d, seqs = HOME / "runs" / run, genome(run)
    x, _, size, all_ = within(run, "real")
    (d / "main").mkdir(exist_ok=True)
    x = np.column_stack([x, np.zeros(len(x), int)])[(x[:, 1] >= 0) & (x[:, 1] + x[:, 2] <= size[x[:, 0]])]
    np.savez_compressed(d / "main/places.npz", places=x[np.argsort(x[:, 0], kind="stable")], names=[g[4] for g in all_], lengths=size)
    (d / "main/main.fa").write_text("".join(f">{g[4]}\n{spelled(g, seqs)}\n" for g in all_))
    (d / "habits.json").write_text(json.dumps(rna.habits(d, {g[4]: 1.0 for g in all_})))


def simulate(run, program, label, pairs=300_000):
    d = HOME / "runs" / run
    out, (model, cycles, way) = d / label, machine(run)
    out.mkdir(exist_ok=True)
    stable = {g[4] for g in genes(run) if g[5] in STABLE}
    rows = [x.split("\t") for x in (d / "salmon/quant.sf").read_text().splitlines()[1:]]
    (out / "tpm.tsv").write_text("transcript_id\ttpm\n" + "".join(f"{x[0]}\t{0 if x[0] in stable else x[3]}\n" for x in rows))
    source = ["--transcriptome", d / "genes.fa"] if label == "genes" else ["--reference", d / "genome.fa", "--annotation", d / "genome.gtf", "--bacteria"]
    rna.call(program, "rna", *source, "--expression", out / "tpm.tsv", "--model", rna.ROOT / f"data/models/{model}.mimik", "--reads", pairs, "--read-length", cycles,
             "--strand", way, "--seed", 1, "--threads", 3, "--output", out / "r", "--overwrite")
    files = [out / f"r_R{i}.fastq.gz" for i in (1, 2)]
    align(run, trim(files, out), out)
    letters(files, out)


def measures(run, label):
    """What the rule compares."""
    d, rng, hundredths = HOME / "runs" / run, np.random.default_rng(1), np.arange(5, 100, 5)
    x, kinds, size, all_ = within(run, label)
    seqs = genome(run)

    def capped(rows, most):
        rows = rows[rng.permutation(len(rows))]
        rows = rows[np.argsort(rows[:, 0], kind="stable")]
        return rows[np.arange(len(rows)) - np.searchsorted(rows[:, 0], rows[:, 0]) < most]

    c = capped(x[size[x[:, 0]] >= 1000], 300)
    part = np.clip((c[:, 1] + 0.5) / (size[c[:, 0]] - c[:, 2] + 1) * rna.PARTS, 0, rna.PARTS - 1).astype(int)
    n, uneven, half = np.bincount(x[:, 0], minlength=len(size)), {}, {}
    for i in np.flatnonzero((n >= 100) & (size >= 1000) & (size <= 5000)):
        f = x[np.searchsorted(x[:, 0], i) : np.searchsorted(x[:, 0], i + 1)] if (np.diff(x[:, 0]) >= 0).all() else x[x[:, 0] == i]
        f = f[rng.permutation(len(f))[:100]]
        step = np.bincount(f[:, 1], minlength=size[i] + 1) - np.bincount(f[:, 1] + f[:, 2], minlength=size[i] + 1)
        depth = np.cumsum(step)[: size[i] // 50 * 50].reshape(-1, 50).mean(1)
        first = (f[:, 1] + f[:, 2] / 2 < size[i] / 2).sum()
        uneven[all_[i][4]], half[all_[i][4]] = depth.std() / depth.mean(), abs(np.log2((first + 0.5) / (100 - first + 0.5))) > 1
    some = capped(x, 50)
    some = some[rng.permutation(len(some))[:40_000]]
    share, whole, gc = lambda s: 100 * (s.count("G") + s.count("C")) / len(s), {}, []
    for g, a, long_ in some:
        if g not in whole:
            s = spelled(all_[g], seqs)
            whole[g] = s, share(s)
        gc.append(share(whole[g][0][a : a + long_]) - whole[g][1])
    return dict(length=np.percentile(capped(x[size[x[:, 0]] >= 1500], 500)[:, 2], hundredths), letters=np.array(json.loads(((d if label == "real" else d / label) / "letters.json").read_text())),
                place=100 * np.bincount(part, minlength=rna.PARTS) / len(c), uneven=uneven, half=half, gc=np.percentile(gc, hundredths), genes=100 * kinds / kinds.sum())


def apart(a, b, same):
    """Seven distances of set b from the real run a. Evenness and halves over the same genes, if both are of one species."""
    both = [k for k in a["uneven"] if k in b["uneven"]] if same else []
    of = lambda x, key: [x[key][k] for k in (both if len(both) > 30 else x[key])]
    far = lambda k: np.abs(a[k] - b[k]).mean()
    return [far("length") / a["length"][9], far("letters"), far("place"), abs(np.log(np.median(of(b, "uneven")) / np.median(of(a, "uneven")))), far("gc"),
            100 * abs(np.mean(of(b, "half")) - np.mean(of(a, "half"))), np.abs(a["genes"] - b["genes"]).sum() / 2]


def judge(part, label):
    runs = [r for r, x in RUNS.items() if x["part"] == part]
    real, closer = {r: measures(r, "real") for r in runs}, np.zeros(len(MEASURES), int)
    print("| Run | " + " | ".join(f"{m}: Mimik | other" for m in MEASURES) + " |\n|---|" + "---:|---:|" * len(MEASURES))
    for r in runs:
        mimik = apart(real[r], measures(r, label), True)
        other = np.median([apart(real[r], real[q], False) for q in runs if q != r], 0)
        closer += mimik < other
        print("|", r, "|", " | ".join(f"{a:.3g} | {b:.3g}" for a, b in zip(mimik, other)), "|")
    for name, n in zip(MEASURES, closer):
        print(f"{name}: closer than another real run in {n} of {len(runs)},", "passed" if 3 * n >= 2 * len(runs) else "failed")


def neighbours(run, label):
    """Of protein genes with 10 fragments or more on the facing 150 bases, by the gap between them: share with at least half the depth of the
    lower one in the middle. And the depth around the first and the last base of genes that stand alone, against the gene."""
    f, seqs, gaps, edges = np.unique(fragments(run, label)[:, :4], axis=0), genome(run), defaultdict(list), ([], [])
    names = [str(n) for n in np.load((HOME / "runs" / run if label == "real" else HOME / "runs" / run / label) / "fragments.npz")["names"]]
    for c, name in enumerate(names):
        for s in (0, 1):
            x, step = f[(f[:, 0] == c) & (f[:, 3] == 1 - s)], np.zeros(len(seqs[name]) + 1601, int)
            np.add.at(step, x[:, 1], 1)
            np.add.at(step, x[:, 1] + x[:, 2], -1)
            depth, row = step.cumsum(), sorted(g for g in genes(run) if g[0] == name and g[3] == "+-"[s])
            for a, b in zip(row, row[1:]):
                low = min(depth[a[2] - 150 : a[2] - 30].mean(), depth[b[1] + 30 : b[1] + 150].mean()) if min(a[2] - a[1], b[2] - b[1]) >= 300 else 0
                if -60 <= b[1] - a[2] < 500 and low >= 10 and a[5] == b[5] == "protein_coding":
                    gaps[np.searchsorted(GAPS, b[1] - a[2], "right") - 1].append(depth[(a[2] + b[1]) // 2] > low / 2)
            ends = [0, *(g[2] for g in row)], [*(g[1] for g in row), len(depth) - 1601]
            for i, g in enumerate(row):
                for side, room, level in ((-1, g[1] - ends[0][i], depth[g[1] + 150 : g[1] + 300]), (1, ends[1][i + 1] - g[2], depth[g[2] - 300 : g[2] - 150])):
                    if g[2] - g[1] >= 600 and g[5] == "protein_coding" and room >= 400 and level.mean() >= 20:
                        edges[(side < 0) != (s == 0)].append([depth[(g[1] if side < 0 else g[2] - 1) + side * k] / level.mean() for k in (-50, 0, 25, 50, 100)])
    return [np.mean(gaps[i]) if gaps[i] else np.nan for i in range(len(GAPS) - 1)], *(np.median(e, 0) if e else np.full(5, np.nan) for e in edges)


def main():
    task, rest = sys.argv[1], sys.argv[2:]
    if task in ("fetch", "prepare", "learn"):
        for run in rest:
            globals()[task](run)
    elif task == "simulate":
        simulate(*rest)
    elif task == "judge":
        judge(*rest)
    elif task == "neighbours":
        for label in rest:
            rows = [neighbours(r, label) for r, x in RUNS.items() if x["part"] == "learn"]
            for name, k in (("share an RNA, gaps from -60 0 15 30 60 100 150 250", 0), ("depth at -50 0 25 50 100 before the first gene", 1), ("and behind the last", 2)):
                print(label, name, np.nanmedian([x[k] for x in rows], 0).round(2).tolist())
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
