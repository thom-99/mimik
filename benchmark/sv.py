"""Diploid and triploid development challenge. Run from repository root."""

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import mkdtemp

import pysam
from scipy.optimize import linear_sum_assignment
from run import fixtures, measure


def haplotypes(root, ploidy):
    ref = fixtures(root)[0]["chr"]
    ref = ref[:4900] + "AC"*100 + ref[5100:]
    (root/"ref.fa").write_text(">chr\n"+ref+"\n")
    header = """##fileformat=VCFv4.2
##contig=<ID=chr,length=50000>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE
"""
    events = [
        (5000, -80, "1|1|1"),
        (10000, -200, "1|0|0"),
        (21000, 300, "0|1|1"),
        (33000, -600, "1|1|0"),
        (42000, 150, "0|0|1"),
    ]
    if ploidy == 2:
        events = [(p,n,gt[:3] if gt[:3]!="0|0" else "0|1") for p,n,gt in events]
    expected = [ref] * ploidy
    lines = []
    for pos, length, gt in reversed(events):
        kind = "DEL" if length < 0 else "INS"
        end = pos + max(0, -length)
        insert = ref[100 : 100 + max(0, length)]
        info = f"SVTYPE={kind};SVLEN={length};END={end}"
        lines.append(
            f"chr {pos} . {ref[pos - 1 : end]} {ref[pos - 1] + insert} . PASS {info} GT {gt}"
        )
        for i, allele in enumerate(gt.split("|")):
            if allele == "1":
                expected[i] = expected[i][:pos] + insert + expected[i][end:]
    (root / "input.vcf").write_text(
        header.replace(
            "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
        )
        + "".join(line.replace(" ", "\t") + "\n" for line in reversed(lines))
    )
    source = Path(os.getenv("INSVERT", "../insvert")).resolve()
    revision = subprocess.check_output(
        ["git", "-C", source, "rev-parse", "HEAD"], text=True
    ).strip()
    if revision != "5008c4cf064e287fde7c205e62e1998f367a1eff":
        raise ValueError("Check out the documented inSVert revision")
    os.environ["PYTHONPATH"] = str(source)
    measure(
        root,
        [
            sys.executable,
            "-m",
            "inSVert.cli",
            "insert",
            "ref.fa",
            "input.vcf",
            "--ploidy",
            str(ploidy),
            "-o",
            "altered.fa",
            "--truth-vcf",
            "truth.vcf",
        ],
        "insert.txt",
        "insert",
    )
    with pysam.FastxFile(str(root / "altered.fa")) as handle:
        observed = [r.sequence for r in handle]
    if observed != expected:
        raise ValueError(f"inSVert sequence mismatch {[len(s) for s in observed]}")
    return events


def variants(path, offset=0, span=500000):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filt, info, *_ = line.split()
            pos = int(pos) - offset
            if filt != "PASS" or (offset and (chrom != "20" or not 1 <= pos <= span)):
                continue
            fields = dict(v.split("=", 1) for v in info.split(";") if "=" in v)
            kind = fields.get("SVTYPE")
            if kind not in ("INS", "DEL"):
                continue
            length = abs(int(fields.get("SVLEN", len(alt) - len(ref))))
            if length >= 50:
                yield pos, length if kind == "INS" else -length


def compare(truth, calls, tolerance=100):
    # A dummy column per truth guarantees a feasible matching. One extra
    # match outweighs the entire distance cost of all admissible pairs.
    import numpy as np
    penalty = (len(truth)+1)*(tolerance+1)
    cost = np.full((len(truth), len(calls)+len(truth)), penalty, dtype=float)
    cost[:, :len(calls)] = np.inf
    for i, (pos, length, _) in enumerate(truth):
        for j, (p, n) in enumerate(calls):
            if abs(p-pos) <= tolerance and 0.7 <= n / length <= 1 / 0.7:
                cost[i,j] = abs(p-pos)
    _, indices = linear_sum_assignment(cost)
    used = set(indices)
    remaining = [v for j,v in enumerate(calls) if j not in used]
    hits = [(*event, calls[j] if j < len(calls) else None)
            for event,j in zip(truth, indices, strict=True)]
    tp = len(calls) - len(remaining)
    return dict(
        events=hits,
        false_positives=remaining,
        tp=tp,
        fn=len(truth) - tp,
        fp=len(remaining),
        precision=tp / len(calls) if calls else None,
        recall=tp / len(truth) if truth else None,
    )


def call(folder, reference, sam, truth, regions=None):
    def eligible(event):
        p, n = event[:2]
        return regions is None or any(a <= p - 1 and p + max(0, -n) <= b for a, b in regions)

    measure(folder, ["samtools", "sort", "-o", "sorted.bam", sam], "sort.txt", "sort")
    measure(folder, ["samtools", "index", "sorted.bam"], "index.txt", "index")
    result = {}
    for caller, cmd in [
        (
            "sniffles",
            [
                "sniffles",
                "--input",
                "sorted.bam",
                "--vcf",
                "sniffles.vcf",
                "--all-contigs",
                "--threads",
                "1",
                "--minsupport",
                "3",
            ],
        ),
        (
            "cuteSV",
            ["cuteSV", "sorted.bam", str(reference), "cuteSV.vcf", ".", "-t", "1", "-s", "3"],
        ),
    ]:
        cost = measure(folder, cmd, caller + ".txt", caller)
        calls = list(variants(folder / (caller + ".vcf")))
        selected = list(filter(eligible, truth))
        observed = list(filter(eligible, calls))
        result[caller] = dict(
            sensitivity={tol:compare(selected, observed, tol) for tol in (25,50,100,200)},
            cost=cost,
            total=len(calls),
            **compare(selected, observed),
        )
    (folder / "calls.json").write_text(json.dumps(result, indent=2))
    print(folder.name, [(c, r["tp"], r["fp"], r["fn"]) for c, r in result.items()], flush=True)


def main():
    Path("data").mkdir(exist_ok=True)
    root = Path(mkdtemp(prefix="sv-", dir="data"))
    print(root, flush=True)
    for ploidy in (2,3):
        folder=root/str(ploidy)
        folder.mkdir()
        challenge(folder,ploidy)

def challenge(root, ploidy):
    truth = haplotypes(root, ploidy)
    for model, preset in [("ONT", "map-ont"), ("RSII", "map-pb")]:
        for depth in (12, 30):
            for seed in (11, 23):
                for altered in (False, True):
                    folder = root / f"{model}-{depth}-{seed}-{int(altered)}"
                    folder.mkdir()
                    model_path = Path(os.environ["CONDA_PREFIX"]) / "data" / f"QSHMM-{model}.model"
                    cmd = [
                        "pbsim",
                        "--strategy",
                        "wgs",
                        "--method",
                        "qshmm",
                        "--qshmm",
                        str(model_path),
                        "--genome",
                        "../altered.fa" if altered else "../ref.fa",
                        "--depth",
                        str(depth // ploidy if altered else depth),
                        "--seed",
                        str(seed),
                    ]
                    measure(folder, cmd, "stdout.log", "generate")
                    files = sorted(p.name for p in folder.glob("*.fq.gz"))
                    if len(files) != (ploidy if altered else 1):
                        raise ValueError("missing haplotype")
                    measure(
                        folder,
                        ["minimap2", "-t", "1", "-ax", preset, "../ref.fa", *files],
                        "map.sam",
                        "map",
                    )
                    call(folder, "../ref.fa", "map.sam", truth if altered else [])


def regional():
    from acquire import DATA, acquire
    acquire()
    root = Path(mkdtemp(prefix="regional-", dir="data"))
    print(root, flush=True)
    ref = "".join(json.loads((DATA/f"{i}.json").read_text())["dna"].upper() for i in range(30,35))
    if len(ref) != 5000000:
        raise ValueError("unexpected reference length")
    (root/"ref.fa").write_text(">chr\n"+ref+"\n")
    truth = [(p,n,"unknown") for p,n in variants(DATA/"truth.vcf.gz",30000000,len(ref))]
    mask = [(int(a)-30000000,int(b)-30000000)
            for c,a,b,*_ in map(str.split,(DATA/"truth.bed").read_text().splitlines())
            if c=="20" and int(b)>30000000 and int(a)<35000000]
    for name,preset in [("Revio","map-hifi"),("ONT","map-ont")]:
        folder = root/name
        folder.mkdir()
        measure(folder,["samtools","fastq","-F","2308",str((DATA/(name+".bam")).resolve())],
                "reads.fq","extract")
        measure(folder,["minimap2","-t","2","-ax",preset,"../ref.fa","reads.fq"],"full.sam","map")
        call(folder,"../ref.fa","full.sam",truth,mask)


if __name__ == "__main__":
    regional() if sys.argv[1:]==["regional"] else main()
