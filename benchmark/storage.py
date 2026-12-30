"""How much room the results of the benchmark take, and what could be made again. Only reads, never deletes.

python benchmark/storage.py [FOLDER ...]     data without an argument
"""

import os
import sys
from collections import Counter
from pathlib import Path

KINDS = {".sam": "alignments as text", ".bam": "alignments, packed", ".fq": "reads, not packed", ".fastq": "reads, not packed", ".gz": "packed files, mostly reads", ".npz": "features", ".npy": "features"}


def tally(top):
    """Bytes by kind of file, and by what could be spared. A file may be in several lines of the second."""
    kinds, spare = Counter(), Counter()
    for folder, below, files in os.walk(top):
        old = "@" in Path(folder).relative_to(top).as_posix()
        have = set(files)
        for name in files:
            path = Path(folder, name)
            if path.is_symlink():
                continue
            size = path.stat().st_size
            kinds[KINDS.get(path.suffix, "anything else")] += size
            if old:
                spare["set aside, as something newer took its name"] += size
            if path.suffix == ".sam":
                spare["alignments as text. Packed they take a fifth (short reads) to two fifths (long reads)"] += size
            if path.suffix == ".fq" and have & {"map.sam", "map.bam"}:
                spare["reads that also stand in the alignment beside them, but for unmapped ones"] += size
        if Path(folder).name.endswith(".new"):
            spare["left by a run that was cut off"] += sum(Path(folder, n).stat().st_size for n in files)
    return kinds, spare


def main():
    for top in map(Path, sys.argv[1:] or ["data"]):
        kinds, spare = tally(top)
        print(f"{top}: {sum(kinds.values()) / 1e9:.1f} GB")
        for title, found in (("by kind", kinds), ("could be spared, nothing was deleted", spare)):
            print(f"  {title}")
            for name, size in found.most_common():
                print(f"    {size / 1e9:7.1f} GB  {name}")


if __name__ == "__main__":
    main()
