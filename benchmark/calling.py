"""Do variant callers make the same mistakes on simulated as on real reads?

Real reads of HG003 on two 5 Mb regions far from all training windows are split into two halves of equal depth. Every
simulator writes two sets of the same depth from the two haplotypes of HG003. All sets go through the same mapping and
the same callers, and calls are compared with the known variants inside the confident regions.

records/calling.json tells where the reads and known variants come from. They belong into data/real.

python benchmark/calling.py PROFILE MODEL [SAMPLE]     PROFILE is novaseq-6000 or sequel2-hifi-20kb
"""

import gzip
import json
import random
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import pysam

from gather import preset
from measure import PANELS, amount, check, genomic, measure
from provenance import HERE, sha

DATA, ROOT = Path("data/real"), PANELS.parent / "calling"
FLANK = 25_000  # reads from outside the regions are missing near the edges
ENV = Path(sys.executable).parents[2]
CLAIR = {"novaseq-6000": ("ilmn", "ilmn"), "sequel2-hifi-20kb": ("hifi", "hifi_sequel2"), "ont-r10-sup": ("ont", "r1041_e82_400bps_sup_v500")}


def spans(item):
    return {c: (int(a) - 1, int(b)) for c, a, b in (r.replace(":", "-").split("-") for r in item["region"].split())}


def shift(vcf, regions, sizes, out):
    """Variants of the sample with places counted from the start of their region."""
    with vcf.open() as f, out.open("w") as o:
        for line in f:
            if line.startswith("##contig"):
                continue
            if line.startswith("#CHROM"):
                o.writelines(f"##contig=<ID={c},length={n}>\n" for c, n in sizes.items())
            if line[0] == "#":
                o.write(line)
                continue
            x = line.split("\t")
            lo, hi = regions[x[0]]
            if lo < int(x[1]) and int(x[1]) + len(x[3]) < hi:
                x[1] = str(int(x[1]) - lo)
                o.write("\t".join(x))


def confident(bed, regions, out):
    """Confident intervals inside the regions, away from the edges. Returns their size."""
    total = 0
    with bed.open() as f, out.open("w") as o:
        for line in f:
            c, a, b = line.split()[:3]
            if c in regions:
                lo, hi = regions[c]
                a, b = max(int(a), lo + FLANK) - lo, min(int(b), hi - FLANK) - lo
                if a < b:
                    total += b - a
                    print(c, a, b, sep="\t", file=o)
    return total


def halves(path, regions, paired, depth, size):
    """Real molecules that map well, split at random into two sets of this depth or of half of all reads."""
    found, mates = [], {}
    with pysam.AlignmentFile(str(path)) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate or r.mapping_quality < 5 or r.query_qualities is None:
                continue
            lo, hi = regions[r.reference_name]
            if r.reference_start < lo or r.reference_end > hi:
                continue
            text = f"@{r.query_name}\n{r.get_forward_sequence()}\n+\n{pysam.array_to_qualitystring(r.get_forward_qualities())}\n"
            if not paired:
                found.append((text,))
            elif (mate := mates.pop(r.query_name, None)) is None:
                mates[r.query_name] = r.is_read2, text
            elif mate[0] != r.is_read2:
                found.append((mate[1], text) if r.is_read2 else (text, mate[1]))
    random.Random(7).shuffle(found)
    bases = sum(len(t) // 2 for m in found for t in m)
    depth = min(depth, bases / 2 / size)
    out, i = [], 0
    for _ in range(2):
        kept, n = [], 0
        while i < len(found) and n < depth * size:
            kept.append(found[i])
            n += sum(len(t.split("\n", 2)[1]) for t in found[i])
            i += 1
        out.append(kept)
    return out, depth


def simulate(folder, tool, seed, profile, model, depth, sizes, cycles, panel):
    """Reads of both haplotypes at half the depth each."""
    if tool == "mimik":
        measure(folder, [str(Path("target/release/mimik").resolve()), "dna", "--reference", "../h1.fa", "../h2.fa", "--model", model, "--coverage", f"{depth * (genomic(model, cycles) if cycles else 1):.4f}", "--seed", str(seed),
                         "--threads", "2", "--output", "m", *(["--read-length", str(cycles)] if cycles else [])], "sim.txt", "generate")
        return ["m_R1.fastq.gz", "m_R2.fastq.gz"] if cycles else ["m.fastq.gz"]
    train, files = (PANELS / panel / "training").resolve(), defaultdict(list)
    for h in (1, 2):
        if tool == "cycsim":
            measure(folder, [str(ENV / "competitors/bin/cycsim"), "sim", "-t", "1", "-s", str(10 * seed + h), "-D", str(round(depth / 2 * sum(sizes.values()))), "-o", f"h{h}.bam", str(train / "model"),
                             f"../h{h}.fa"], "sim.txt", f"generate{h}")
            measure(folder, ["samtools", "fastq", "-n", f"h{h}.bam"], f"h{h}.fq", f"convert{h}")
            files[0].append(f"h{h}.fq")
        else:
            mean, sd = json.loads((PANELS / panel / "panel.json").read_text())["insert"]
            one, two = sorted(p.name for p in train.glob("art*R[12].txt"))
            measure(folder, ["art_illumina", "-1", str(train / one), "-2", str(train / two), "-i", f"../h{h}.fa", "-p", "-l", str(cycles), "-f", f"{depth / 2:.4f}", "-m", str(mean), "-s", str(sd),
                             "-rs", str(10 * seed + h), "-na", "-o", f"h{h}_"], "sim.txt", f"generate{h}")
            files[0].append(f"h{h}_1.fq")
            files[1].append(f"h{h}_2.fq")
    out = []
    for k, parts in files.items():
        # Read names repeat between haplotypes.
        with (folder / f"r{k + 1}.fq").open("w") as o:
            for h, name in enumerate(parts):
                with (folder / name).open() as f:
                    for i, line in enumerate(f):
                        o.write(f"@h{h}_{line[1:]}" if i % 4 == 0 else line)
                (folder / name).unlink()
        out.append(f"r{k + 1}.fq")
    return out


def call(folder, files, profile):
    """Maps reads, calls variants twice and compares the calls with the truth."""
    kind = preset(profile)
    if not (folder / "map.bam.bai").exists():
        measure(folder, ["minimap2", "-t", "2", "-ax", kind, "-R", "@RG\\tID:1\\tSM:HG003", "../ref.fa", *files], "map.sam", "map")
        measure(folder, ["samtools", "sort", "-m", "512M", "-o", "map.bam", "map.sam"], "sort.txt", "sort")
        measure(folder, ["samtools", "index", "map.bam"], "index.txt", "index")
        (folder / "map.sam").unlink()
    bin = ENV / "calling/bin"
    if not (folder / "bcftools.vcf.gz.tbi").exists():
        config = {"sr": "illumina", "map-ont": "ont-sup"}.get(kind, "pacbio-ccs")
        measure(folder, [str(bin / "bcftools"), "mpileup", "-X", config, "-f", "../ref.fa", "-Ou", "-o", "pile.bcf", "map.bam"], "pile.txt", "pile")
        measure(folder, [str(bin / "bcftools"), "call", "-mv", "-Ou", "-o", "raw.bcf", "pile.bcf"], "call.txt", "bcftools")
        measure(folder, [str(bin / "bcftools"), "view", "-i", "QUAL>=20", "-Oz", "-o", "bcftools.vcf.gz", "raw.bcf"], "view.txt", "filter")
        measure(folder, [str(bin / "bcftools"), "index", "-t", "bcftools.vcf.gz"], "tbi.txt", "tbi")
        (folder / "pile.bcf").unlink()
    if not (folder / "clair3.vcf.gz.tbi").exists():
        platform, model = CLAIR[profile]
        measure(folder, ["env", f"PATH={bin}:/usr/bin:/bin", str(bin / "run_clair3.sh"), "--bam_fn=map.bam", "--ref_fn=../ref.fa", "--threads=2", f"--platform={platform}",
                         f"--model_path={bin}/models/{model}", "--output=clair", "--include_all_ctgs"], "clair.txt", "clair3")
        measure(folder, [str(bin / "bcftools"), "view", "-f", "PASS", "-Oz", "-o", "clair3.vcf.gz", "clair/merge_output.vcf.gz"], "view.txt", "pass")
        measure(folder, [str(bin / "bcftools"), "index", "-t", "clair3.vcf.gz"], "tbi.txt", "tbi2")
        shutil.rmtree(folder / "clair")
    out = {}
    for caller in ("bcftools", "clair3"):
        shutil.rmtree(folder / f"eval-{caller}", ignore_errors=True)
        measure(folder, ["env", f"PATH={bin}:/usr/bin:/bin", "RTG_MEM=3g", str(bin / "rtg"), "vcfeval", "-T", "2", "-b", "../truth.vcf.gz", "-c", f"{caller}.vcf.gz", "-t", "../ref.sdf", "-e", "../confident.bed", "--all-records",
                         "-o", f"eval-{caller}"], f"eval-{caller}.txt", f"eval-{caller}")
        out[caller] = {kind: sites(folder / f"eval-{caller}/{name}.vcf.gz") for kind, name in (("found", "tp-baseline"), ("missed", "fn"), ("false", "fp"))}
    return out


def sites(path):
    """Places of single-base changes and of short insertions and deletions."""
    out = {"snv": [], "indel": []}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] != "#":
                x = line.split("\t")
                snv = len(x[3]) == 1 and all(len(a) == 1 for a in x[4].split(","))
                out["snv" if snv else "indel"].append(f"{x[0]}:{x[1]}")
    return out


def overlap(a, b):
    """Share of all places in two lists that are in both."""
    a, b = set(a), set(b)
    return len(a & b) / max(1, len(a | b))


def table(sets, size):
    """Missed and false calls of each set. Real ones are followed by how many of their places the other real half shares."""
    lines = []
    reals = [n for n in sets if n.startswith("real")]
    for caller in ("bcftools", "clair3"):
        lines += [f"\n**{caller}**\n", "| Reads | Missed SNV % | Missed indel % | False SNV /Mb | False indel /Mb | Same missed places as real % | Same false places as real % |", "|---|---:|---:|---:|---:|---:|---:|"]
        for name, x in sets.items():
            x = x[caller]
            miss = [100 * len(x["missed"][k]) / max(1, len(x["missed"][k]) + len(x["found"][k])) for k in ("snv", "indel")]
            false = [1e6 * len(x["false"][k]) / size for k in ("snv", "indel")]
            others = [sets[r][caller] for r in reals if r != name]
            both = lambda x, kind: x[kind]["snv"] + x[kind]["indel"]
            same = [100 * sum(overlap(both(x, k), both(o, k)) for o in others) / len(others) for k in ("missed", "false")]
            lines.append(f"| {name} | {miss[0]:.2f} | {miss[1]:.2f} | {false[0]:.1f} | {false[1]:.1f} | {same[0]:.0f} | {same[1]:.0f} |")
    return "\n".join(lines)


def main(profile, model, sample="HG003", depth=15):
    item = next(i for i in json.loads((HERE / "records/calling.json").read_text()) if i["sample"] == sample and i.get("reads") == profile)
    if sha(DATA / item["file"]) != item["sha256"]:
        raise ValueError(f"corrupt {item['file']}")
    regions, paired = spans(item), preset(profile) == "sr"
    root = ROOT / f"{profile}-{sample}"
    root.mkdir(parents=True, exist_ok=True)
    bin = ENV / "calling/bin"
    sizes = {c: b - a for c, (a, b) in regions.items()}
    if not (root / "h2.fa").exists():
        with pysam.FastaFile("data/genome/hg38.fa") as f:
            (root / "ref.fa").write_text("".join(f">{c}\n{f.fetch(c, a, b).upper()}\n" for c, (a, b) in regions.items()))
        shift(DATA / f"{sample}-calling.vcf", regions, sizes, root / "truth.vcf")
        for cmd, out in ((["samtools", "faidx", "ref.fa"], "faidx.txt"), ([str(bin / "bcftools"), "view", "-Oz", "-o", "truth.vcf.gz", "truth.vcf"], "view.txt"),
                         ([str(bin / "bcftools"), "index", "-t", "truth.vcf.gz"], "tbi.txt"), (["env", f"PATH={bin}:/usr/bin:/bin", str(bin / "rtg"), "format", "-o", "ref.sdf", "ref.fa"], "sdf.txt")):
            measure(root, cmd, out, "prepare")
        for h in ("1", "2"):
            measure(root, [str(bin / "bcftools"), "consensus", "-H", h, "-f", "ref.fa", "truth.vcf.gz"], f"h{h}.fa", "consensus")
    size = confident(DATA / f"{sample}-benchmark.bed", regions, root / "confident.bed")
    (sets, depth), result = halves(DATA / item["file"], regions, paired, depth, sum(sizes.values())), {}
    cycles = len(sets[0][0][0].split("\n", 2)[1]) if paired else 0
    print(profile, sample, f"depth {depth:.1f}", "confident bases", size, "read length", cycles or "varies", flush=True)
    for name, molecules in zip(("real-a", "real-b"), sets):
        folder = root / name
        folder.mkdir(exist_ok=True)
        files = [f"r{i + 1}.fq" for i in range(len(molecules[0]))]
        if not (folder / files[-1]).exists():
            for file, records in zip(files, zip(*molecules)):
                (folder / file).write_text("".join(records))
        result[name] = call(folder, files, profile)
        print(name, flush=True)
    for tool in ("mimik", "art" if paired else "cycsim"):
        for seed in (11, 23):
            folder = root / f"{tool}-{seed}"
            if tool == "mimik":
                shutil.rmtree(folder, ignore_errors=True)  # the model may have changed
            fresh = not folder.exists()
            folder.mkdir(exist_ok=True)
            files = simulate(folder, tool, seed, profile, str(Path(model).resolve()), depth, sizes, cycles, f"{profile}-38") if fresh else []
            if fresh:
                bases = depth * sum(sizes.values())
                check(folder.name, amount(folder / f for f in files), dict(cycles=cycles, pairs=bases / 2 / cycles) if paired else dict(bases=bases))
            result[folder.name] = call(folder, files, profile)
            print(folder.name, flush=True)
    (root / "calls.json").write_text(json.dumps(result))
    text = table(result, size)
    (root / "calls.md").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main(*sys.argv[1:])
