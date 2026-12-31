"""Time, processor, memory and disk of Mimik and its competitors on the same work, in random order, repeated.

Every job starts on a cool processor, because a hot one slows down. Mimik's files are also compared between repeats and
numbers of threads: the same seed must give the same bytes.

python benchmark/speed.py PROFILE [quick]     writes data/speed/PROFILE-TIME/speed.md, nothing is overwritten
"""

import gzip
import hashlib
import json
import platform
import random
import sys
import time
from pathlib import Path
from statistics import median

import pysam

from gather import preset
from measure import PANELS, measure
from provenance import HERE, git, sha

HOME, TRAINED = PANELS.parent / "speed", PANELS.parent / "train"
COOL, PATIENCE = 65, 90


def warmth():
    """Temperature of the processor, or None where the system does not tell."""
    for zone in Path("/sys/class/thermal").glob("thermal_zone*"):
        if (zone / "type").read_text().strip() == "x86_pkg_temp":
            return int((zone / "temp").read_text()) // 1000
    return None


def cool():
    start = time.monotonic()
    while (now := warmth()) is not None and now > COOL and time.monotonic() - start < PATIENCE:
        time.sleep(1)
    return now


def host():
    info = {line.split(":")[0].strip(): line.split(":")[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines() if ":" in line}
    governor = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return dict(system=platform.platform(), processor=info.get("model name"), memory=Path("/proc/meminfo").read_text().split("\n")[0].split(":")[1].strip(),
                governor=governor.read_text().strip() if governor.exists() else None, commit=git("describe", "--always", "--dirty"))


def content(paths):
    """One checksum over the files themselves and the number of bases in them."""
    code, bases = hashlib.sha256(), 0
    for p in paths:
        code.update(p.read_bytes())
        with pysam.FastxFile(str(p)) as f:
            bases += sum(len(r.sequence) for r in f)
    return code.hexdigest()[:16], bases


def jobs(profile, quick):
    """What is measured: simulation by amount and threads, training by threads, and competitors on one thread."""
    amounts = (2e6, 2e7) if quick else (2e7, 2e8, 1e9)
    threads, repeats = ((1, 4), 2) if quick else ((1, 2, 4, 8), 5)
    work = [dict(tool="mimik", work="simulate", bases=b, threads=t) for b in amounts for t in threads]
    rivals = ("art",) if preset(profile) == "sr" else ("cycsim",)
    work += [dict(tool=r, work="simulate", bases=b, threads=1) for b in amounts[:2] for r in rivals]
    if not quick:
        work += [dict(tool="mimik", work="train", bases=None, threads=t) for t in (4, 8)]
    out = [dict(w, repeat=i) for w in work for i in range(repeats if w["work"] == "simulate" else 3)]
    random.Random(1).shuffle(out)
    return out


def command(job, profile, model, size, cycles, training):
    paired = preset(profile) == "sr"
    exe = str(Path("target/release/mimik").resolve())
    if job["work"] == "train":
        source, kind = (TRAINED / profile).resolve(), {"sr": "illumina", "map-ont": "nanopore"}.get(preset(profile), "pacbio")
        return [exe, "train", "--platform", kind, "--reference", f"{source}/masked.fa", "--bam", f"{source}/train.bam", "--output", "x.mimik", "--threads", str(job["threads"]), "--quiet"], []
    depth = f"{job['bases'] / size:.5f}"
    if job["tool"] == "mimik":
        return [exe, "dna", "--reference", "../ref.fa", "--model", model, "--coverage", depth, "--seed", "11", "--threads", str(job["threads"]), "--output", "m", "--quiet"], \
            ["m_R1.fastq.gz", "m_R2.fastq.gz"] if paired else ["m.fastq.gz"]
    if job["tool"] == "art":
        one, two = sorted(training.glob("art*R[12].txt"))
        return ["art_illumina", "-1", str(one), "-2", str(two), "-i", "../ref.fa", "-p", "-l", str(cycles), "-f", depth, "-m", "400", "-s", "90", "-rs", "11", "-na", "-q", "-o", "r"], ["r1.fq", "r2.fq"]
    exe = Path(sys.executable).parents[2] / "competitors/bin/cycsim"
    return [str(exe), "sim", "-t", "1", "-s", "11", "-D", str(int(job["bases"])), "-o", "r.bam", str(training / "model"), "../ref.fa"], []


def main(profile, quick=False):
    model = Path(f"data/models/{profile}.mimik").resolve()
    root = HOME / f"{profile}-{time.strftime('%Y%m%d-%H%M%S')}"
    root.mkdir(parents=True)
    reference = PANELS / f"{profile}-38/ref.fa"
    if not reference.exists():
        reference = PANELS / f"{profile}-lab/ref.fa"
    (root / "ref.fa").write_bytes(reference.read_bytes())
    with pysam.FastxFile(str(root / "ref.fa")) as f:
        size = sum(len(r.sequence) for r in f)
    with gzip.open(model) as f:
        cycles = json.load(f)["profile"].get("lengths", [0])[0]
    training, rows = (TRAINED / profile / "competitors").resolve(), []
    (root / "host.json").write_text(json.dumps(dict(host(), model=sha(model), code=sha(HERE / "speed.py")), indent=1))
    for i, job in enumerate(jobs(profile, quick)):
        folder = root / f"job-{i}"
        folder.mkdir()
        cmd, files = command(job, profile, str(model), size, cycles, training)
        before = cool()
        cost = measure(folder, cmd, "out.txt", "job")
        code, bases = content([folder / f for f in files]) if files else (None, job["bases"])
        if job["work"] == "train":
            code = hashlib.sha256(gzip.decompress((folder / "x.mimik").read_bytes())).hexdigest()[:16]
        rows.append(dict(job, before=before, after=warmth(), files=code, written=bases, disk=cost["retained_delta"], **{k: cost[k] for k in ("wall_s", "cpu_s", "peak_kib", "peak_growth_bytes")}))
        with (root / "rows.jsonl").open("a") as f:
            print(json.dumps(rows[-1]), file=f)
        for p in folder.iterdir():  # only the numbers are kept
            p.unlink()
        folder.rmdir()
    text = show(profile, rows)
    (root / "speed.md").write_text(text + "\n")
    print(text)


def show(profile, rows):
    lines = [f"# {profile}", "", "| Tool | Work | Mb | Threads | Repeats | Seconds, median (range) | Mb/s | Processor s | Speed-up | Memory MiB | Disk MB |", "|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|"]
    key = lambda r: (r["tool"], r["work"], r["bases"] or 0, r["threads"])
    groups = {k: [r for r in rows if key(r) == k] for k in sorted({key(r) for r in rows})}
    for (tool, work, bases, threads), x in groups.items():
        wall = median(r["wall_s"] for r in x)
        fewest = min(t for a, b, c, t in groups if (a, b, c) == (tool, work, bases))
        base = median(r["wall_s"] for r in groups[tool, work, bases, fewest])
        lines.append(f"| {tool} | {work} | {f'{bases / 1e6:g}' if bases else '-'} | {threads} | {len(x)} | {wall:.2f} ({min(r['wall_s'] for r in x):.2f} to {max(r['wall_s'] for r in x):.2f}) | {f'{bases / 1e6 / wall:.1f}' if bases else '-'} "
                     f"| {median(r['cpu_s'] for r in x):.2f} | {base / wall:.2f} | {max(r['peak_kib'] for r in x) / 1024:.0f} | {max(r['peak_growth_bytes'] for r in x) / 1e6:.1f} |")
    return "\n".join([*lines, "", *repeatable(rows)])


def repeatable(rows):
    """Whether equal work gave equal files, whatever the number of threads."""
    out = []
    for tool, work, bases in sorted({(r["tool"], r["work"], r["bases"] or 0) for r in rows if r["files"]}):
        codes = {r["files"] for r in rows if (r["tool"], r["work"], r["bases"] or 0) == (tool, work, bases)}
        out.append(f"- {tool} {work} {bases / 1e6:g} Mb: {'the same bytes every time' if len(codes) == 1 else f'{len(codes)} different results'}")
    return out


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:] == ["quick"])
