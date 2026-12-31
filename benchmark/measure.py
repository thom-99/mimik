"""Runs a program and notes its time, memory and disk, and checks that every simulator wrote the amount that was asked for. Needs GNU time."""

import gzip
import json
import os
import subprocess
import threading
import time
from collections import Counter
from pathlib import Path

import pysam

PANELS = Path("data/panel").resolve()   # references, and ART and CycSim profiles learned from the same reads as the models then
SLACK = 0.03  # of the reads or bases asked for


def footprint(folder):
    """Apparent bytes in a job directory, including visible TMPDIR outputs."""
    size = 0
    for root, _, files in os.walk(folder):
        for name in files:
            try:
                size += os.lstat(os.path.join(root, name)).st_size
            except FileNotFoundError:  # removed during a sample
                continue
    return size


def measure(folder, command, output, label):
    stats = folder / (label + ".tsv")
    logs = folder / (label + ".log")
    if folder / output in (logs, stats):
        raise ValueError("timing log collision")
    before = peak = footprint(folder)
    samples = 0
    with (folder / output).open("wb") as out, logs.open("wb") as log:
        log.write((json.dumps(command) + "\n").encode())
        log.flush()
        env = dict(os.environ, TMPDIR=str(folder.resolve()))
        done = threading.Event()

        def sample():
            nonlocal peak, samples
            while not done.wait(0.1):
                peak = max(peak, footprint(folder))
                samples += 1

        monitor = threading.Thread(target=sample)
        monitor.start()
        start = time.perf_counter()
        try:
            subprocess.run(
                ["/usr/bin/time", "-f", "%e %U %S %M", "-o", stats.name, *command],
                cwd=folder, stdout=out, stderr=log, env=env, check=True,
            )
            elapsed = time.perf_counter() - start
        finally:
            done.set()
            monitor.join()
    after = footprint(folder)
    _, user, system, rss = map(float, stats.read_text().split())
    cost = dict(command=command, wall_s=elapsed, cpu_s=user + system, peak_kib=rss,
                samples=samples, peak_growth_bytes=max(peak,after)-before,
                retained_delta=after-before, transient_above_end_bytes=max(0,peak-max(before,after)))
    with (folder / "resources.jsonl").open("a") as out:
        print(json.dumps(dict(stage=label, **cost)),file=out)
    return cost


def amount(paths):
    """Reads, bases and read lengths of FASTQ files."""
    lengths = Counter()
    for path in paths:
        with pysam.FastxFile(str(path)) as f:
            lengths.update(len(r.sequence) for r in f)
    return dict(reads=sum(lengths.values()), bases=sum(n * x for n, x in lengths.items()), length_counts=lengths)


def check(name, summary, wanted):
    """Refuses reads that are not what was asked for. A tool can write fewer or shorter reads and still exit zero."""
    lengths = {int(n): x for n, x in summary["length_counts"].items()}
    if "cycles" in wanted and set(lengths) != {wanted["cycles"]}:
        found = f"{min(lengths)} to {max(lengths)}" if len(lengths) > 1 else str(*lengths)
        raise ValueError(f"unmatched workload: {name} has reads of {found} bases instead of {wanted['cycles']}")
    found = dict(reads=summary["reads"], pairs=summary["reads"] / 2, bases=summary["bases"])
    for unit in found.keys() & wanted.keys():
        # Long-read tools stop after the read that reaches the total.
        slack = max(SLACK * wanted[unit], max(lengths) if unit == "bases" else 0)
        if abs(found[unit] - wanted[unit]) > slack:
            raise ValueError(f"unmatched workload: {name} has {found[unit]:.0f} {unit} instead of {wanted[unit]:.0f}")


def genomic(model, cycles):
    """Share of the read bases that Mimik's depth counts. Adapters behind short fragments are not genome."""
    with gzip.open(model) as f:
        insert = json.load(f)["profile"]["insert"]
    pairs = list(enumerate(insert))[1:]
    return sum(min(size, cycles) * x for size, x in pairs) / cycles / sum(x for _, x in pairs)
