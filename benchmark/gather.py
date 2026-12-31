"""Second draw of runs, 28 December 2026. The first one knew 33 strains by name, so most runs of the archive did not fit and
several platforms were left with one to five. Many public genomes were finished from the very sample that was sequenced. Such a
genome is an exact reference for its run, whatever the strain. gathered.json holds the order of the draw and every reason.

python benchmark/gather.py scan                read which basecaller wrote the nanopore runs of the archive, before they are drawn
python benchmark/gather.py draw PROFILE        settle the random order and the sealed part, once, before a read is seen
python benchmark/gather.py open PROFILE N      fetch open runs in this order until N are of use, and check them all
python benchmark/gather.py told PROFILE        a third draw of nanopore runs, by what laboratories write about their basecaller
python benchmark/gather.py list                nanopore-runs.json: every study whose basecaller is known, and what became of it. See reports/FINDING-DATA.md
python benchmark/gather.py show                what became of every run
"""

import csv
import fcntl
import hashlib
import http.client
import io
import json
import os
import random
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import zipfile
import zlib
import xml.etree.ElementTree as ElementTree
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pysam

import alleles
import catalogue

FILE = Path(__file__).parent / "records/gathered.json"
HOME = Path("data/gather")
SEED = "mimik-2"
SEALED, OPEN = 60, 120
# Name in the archive, what a full read holds at least on average, and whether reads come in pairs.
KINDS = {
    "miseq": (("Illumina MiSeq",), 290, True),
    "hiseq-2500": (("Illumina HiSeq 2500",), 242, True),
    "nextseq-2000": (("NextSeq 2000",), 146, True),
    "novaseq-x": (("Illumina NovaSeq X", "Illumina NovaSeq X Plus"), 146, True),
    "novaseq-6000": (("Illumina NovaSeq 6000",), 146, True),
    "revio-hifi": (("Revio",), 3000, False),
    "sequel2-hifi": (("Sequel II", "Sequel IIe"), 3000, False),
    "ont-r10-sup": ("dna_r10.4.1_e8.2_400bps_sup@v5.0.0", 1000, False),
    "ont-r10-hac": ("dna_r10.4.1_e8.2_400bps_hac@v5.0.0", 1000, False),
}
PORES = {p for p in KINDS if p.startswith("ont")}   # their name in the archive tells nothing, the basecaller does
FIELDS = "run_accession,study_accession,sample_accession,tax_id,scientific_name,strain,instrument_model,library_strategy,library_source,library_selection,library_layout,center_name,read_count,base_count,first_public"
# Kinds of organisms by the taxa below which they are searched, for models that learn from all of life. Then the largest genome that is of use.
GROUPS = {
    "bacteria": ((2,), 12_000_000),
    "archaea": ((2157,), 12_000_000),
    "fungi": ((4751,), 45_000_000),
    "protists": ((33630, 2611352, 33634, 554915, 3041, 2763), 45_000_000),   # with the algae
    "plants": ((3193,), 150_000_000),
    "animals": ((1206794,), 150_000_000),   # insects, worms and their kin. Others have larger genomes
}
# Strains whose genome stands for the species. A sample that says it is one of them needs no genome of its own, and is refused if it differs.
KNOWN = {
    "Arabidopsis thaliana": (r"\bcol[- ]?0\b|columbia", "GCA_000001735.2", 119_000_000),
    "Caenorhabditis elegans": (r"\bN2\b|bristol", "GCA_000002985.3", 100_000_000),
    "Drosophila melanogaster": (r"\biso-?1\b", "GCA_000001215.4", 144_000_000),
    "Saccharomyces cerevisiae": (r"S288C|\bBY474\d", "GCA_000146045.2", 12_000_000),
    "Neurospora crassa": (r"OR74A|FGSC ?#?2489", "GCA_000182925.2", 41_000_000),
    "Plasmodium falciparum": (r"\b3D7\b|\bNF54\b", "GCA_000002765.3", 23_000_000),
    "Dictyostelium discoideum": (r"\bAX4\b", "GCA_000004695.1", 34_000_000),
}
WIDE = {"bacteria": 16}     # runs drawn from each kind of organism, two fifths of them sealed
DIFFER, MIXED = 300, 1000   # places in a million where a sample may differ from its genome, or show a second letter
COPIES = "fungi", "protists", "plants", "animals"  # kinds of organisms that may hold several copies of their genome
COPIED = 25                 # depth that is fetched of long reads if so
WINDOWS = 4, 3_000_000      # stretches of a large genome that are kept, as judging all of it takes too much memory
SELECTED = ("RANDOM", "PCR", "RANDOM PCR", "size fractionation", "unspecified")
GENOMES = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome"


def ask(url, data=None, tries=5):
    """One request after another and never many at once. A server that refuses is left alone for a while."""
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers={"User-Agent": "generic-client"}), timeout=600) as reply:
                return reply.read()
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
        except (OSError, http.client.HTTPException):  # the latter where a long answer breaks off
            pass
        time.sleep(15 * (i + 1))
    raise OSError(f"no answer from {url[:80]}")


def preset(profile):
    """How minimap2 maps a platform. Everything that is neither Illumina nor nanopore is PacBio."""
    if profile.startswith(("hiseq", "novaseq", "nextseq", "miseq")):
        return "sr"
    return "map-ont" if profile.startswith("ont") else "map-hifi"


HEAD = 65_536         # bytes that show the names of the first reads
SINCE = "2024-06-01"  # the basecaller of the models came out in May 2024
CELL = re.compile(r"(?:RG:?Z:?|runid=)([0-9a-f]{8})")  # begins the name of a run, which all samples on a flow cell share
MODEL = re.compile(r"dna_r[\d.]+_e[\d.]+_\d+bps_(?:fast|hac|sup)@v\d+\.\d+\.\d+")


def part_of(url, size):
    """The first bytes of a file."""
    with urllib.request.urlopen(urllib.request.Request("https://" + urllib.parse.quote(url), headers={"User-Agent": "generic-client", "Range": f"bytes=0-{size - 1}"}), timeout=300) as reply:
        return reply.read(size)


def unpacked(data):
    """What a cut gzip file still holds. Many are chains of small ones."""
    out = []
    while data[:2] == b"\x1f\x8b":
        one = zlib.decompressobj(31)
        try:
            out.append(one.decompress(data))
        except zlib.error:
            break
        if not one.eof:
            break
        data = one.unused_data
    return b"".join(out) if out else data


def scan():
    """One run of every set-up in every nanopore study whose files are as the laboratory sent them. Copies made by the archive lost the
    names of reads, which tell the basecaller. Asks slowly, and goes on where it stopped."""
    listed, kept, more = HOME / "ont.tsv", HOME / "ont.jsonl", HOME / "ont-more.jsonl"
    if not listed.exists():
        query = f"instrument_platform=\"OXFORD_NANOPORE\" AND library_strategy=\"WGS\" AND library_source=\"GENOMIC\" AND first_public>={SINCE}"
        listed.write_bytes(ask(catalogue.ARCHIVE, urllib.parse.urlencode(dict(result="read_run", format="tsv", limit=0, fields=FIELDS + ",submitted_ftp", query=query)).encode()))
    studies = defaultdict(list)
    for row in csv.DictReader(io.StringIO(listed.read_text()), delimiter="\t", quoting=csv.QUOTE_NONE):
        files = [f for f in row["submitted_ftp"].split(";") if re.search(r"\.(fastq|fq)(\.gz)?$|\.bam$", f)]
        if files and int(row["base_count"] or 0) > 60e6:
            studies[row["study_accession"]].append({**row, "url": files[0]})
    known = {json.loads(line)["study_accession"] for line in kept.open()} if kept.exists() else set()

    def look(row):
        for wait in (1, 20, 120):
            time.sleep(wait)
            try:
                text = unpacked(part_of(row["url"], HEAD)).decode("latin1")
                return row | dict(models=sorted(set(MODEL.findall(text))), cell=min(CELL.findall(text), default=None))
            except urllib.error.HTTPError as error:
                return row | dict(models=[], error=error.code)
            except OSError:
                pass
        return None

    def keep(rows, path):
        with ThreadPoolExecutor(2) as pool, path.open("a") as f:
            for row in filter(None, pool.map(look, rows)):
                f.write(json.dumps(row) + "\n")
                f.flush()
    keep([random.Random(s).choice(sorted(studies[s], key=lambda r: r["run_accession"])) for s in sorted(set(studies) - known, key=lambda s: (min(int(r["base_count"]) for r in studies[s]) > 6e9, s))], kept)
    looked = {r["study_accession"]: r["run_accession"] for r in map(json.loads, kept.open()) if r.get("error") != 403}
    done = {json.loads(line)["run_accession"] for line in more.open()} if more.exists() else set()
    keep([r for r in further([r for rows in studies.values() for r in rows], looked, shut()) if r["run_accession"] not in done], more)


def headers():
    """What the first bytes of files told, of one run of every study and of its further set-ups."""
    return [json.loads(line) for name in ("ont.jsonl", "ont-more.jsonl") if (HOME / name).exists() for line in (HOME / name).read_text().splitlines()]


def shut():
    """Studies of nanopore runs that are sealed. No other file of theirs is looked at either."""
    return {r["study"] for p in PORES for r in book().get(p, {}).get("runs", []) if r["part"] == "sealed" and "why" not in r}


def setup(name):
    """What a file name tells of how the reads were made: words of the basecaller, and the rest without the numbers of samples."""
    name = re.sub(r"\.(fastq|fq|bam|gz)", "", name.rsplit("/", 1)[-1])
    words = re.findall(r"(?<![a-z])(?:hac|sup|fast|duplex|simplex|sim|dup|dorado|guppy|r9|r10)(?![a-z])", name, re.I)
    return tuple(sorted(w.lower() for w in words)), re.sub(r"[A-Za-z]*\d\w*|\d+", "#", name)


def further(rows, looked, shut=()):
    """One run of every other set-up of a study, those that name a mode first. A study with a sealed run is left alone."""
    sets, out = defaultdict(lambda: defaultdict(list)), []
    for r in rows:
        if r["study_accession"] in looked and r["study_accession"] not in shut:
            sets[r["study_accession"]][r["instrument_model"], setup(r["url"])].append(r)
    for study, kinds in sorted(sets.items()):
        rng, first = random.Random(study), looked[study]
        fresh = sorted(k for k, v in kinds.items() if first not in {r["run_accession"] for r in v})
        rng.shuffle(fresh)
        out += [rng.choice(kinds[k]) for k in [k for k in fresh if k[1][0]] + [k for k in fresh if not k[1][0]][:6]]
    return sorted(out, key=lambda r: not setup(r["url"])[0])


def archive(profile, group=None):
    """Every bacterial run of a platform, or every one of a kind of organism. The answer is kept, as the archive grows every day."""
    if profile in PORES:
        return [r for r in headers() if r["models"] == [KINDS[profile][0]]]
    kept = HOME / f"{profile}{f'-{group}' if group else ''}.tsv"
    if not kept.exists():
        names, _, paired = KINDS[profile]
        query = f"({' OR '.join(f'instrument_model="{n}"' for n in names)}) AND library_strategy=\"WGS\" AND ({' OR '.join(f'tax_tree({t})' for t in (GROUPS[group][0] if group else (2,)))})" + " AND base_count>=100000000" * bool(group) + ' AND library_layout="PAIRED"' * paired
        kept.write_bytes(ask(catalogue.ARCHIVE, urllib.parse.urlencode(dict(result="read_run", format="tsv", limit=0, fields=FIELDS + ",sample_title,experiment_title" * bool(group), query=query)).encode()))
    return list(csv.DictReader(io.StringIO(kept.read_text()), delimiter="\t", quoting=csv.QUOTE_NONE))


def unfit(row, profile):
    """Why the archive record alone rules out a run. How accurate it is does not matter."""
    _, least, paired = KINDS[profile]
    reads, bases = int(row["read_count"] or 0), int(row["base_count"] or 0)
    if row["library_source"] != "GENOMIC" or row["library_selection"] not in SELECTED + ("other",) * (profile in PORES):
        return "not a plain library of whole genomes"
    if reads < (300_000 if paired else 5000) or bases < 100_000_000:
        return "too few reads"
    if bases / reads / (1 + paired) < least:
        return "short or trimmed reads"
    return None


def genome(sample, most=12e6):
    """The best genome made from a sample: complete ones first, then those in few pieces. Names of contaminated ones are kept out."""
    return best(json.loads(ask(f"{GENOMES}/biosample/{sample}/dataset_report?page_size=50") or b"{}").get("reports", []), most)


def best(reports, most):
    good = []
    for r in reports:
        info, stats = r["assembly_info"], r["assembly_stats"]
        size, pieces = int(stats["total_sequence_length"]), int(stats.get("number_of_contigs", 1))
        if r["accession"].startswith("GCA") and not info.get("atypical") and 1e6 <= size <= most and pieces <= 300 and info.get("assembly_status", "current") == "current":
            good.append((info["assembly_level"] != "Complete Genome", pieces, r["accession"], size, info.get("sequencing_tech", "")[:80]))
    return min(good, default=None)


def genomes(group):
    """All genomes of a kind of organism by sample. Where thousands of samples have none, one long list is much faster than a question each."""
    kept = HOME / f"genomes-{group}.json"
    if not kept.exists():
        out, token = defaultdict(list), ""
        for taxon in GROUPS[group][0]:
            while True:
                page = json.loads(ask(f"{GENOMES}/taxon/{taxon}/dataset_report?page_size=1000{token}") or b"{}")
                for r in page.get("reports", []):
                    info, stats = r["assembly_info"], r["assembly_stats"]
                    out[info.get("biosample", {}).get("accession")].append(dict(accession=r["accession"], assembly_info={k: info[k] for k in ("atypical", "assembly_status", "assembly_level", "sequencing_tech") if k in info},
                                                                                assembly_stats={k: stats[k] for k in ("total_sequence_length", "number_of_contigs") if k in stats}))
                token = f"&page_token={page['next_page_token']}" if page.get("next_page_token") else ""
                if not token:
                    break
                time.sleep(0.4)
        kept.write_text(json.dumps(out))
    return json.loads(kept.read_text())


def rank(x):
    return hashlib.sha256(f"{SEED}:{x}".encode()).hexdigest()


def draw(profile, used, seen):
    """Runs in random order with a genome of their own sample. No two share study, laboratory, day of release or flow cell. Studies in `seen` had
    been looked at before this order was settled, so none of them can be sealed."""
    why, studies = Counter(), defaultdict(list)
    for row in archive(profile):
        reason = "study already used" if row["study_accession"] in used else unfit(row, profile)
        why.update([reason] if reason else [])
        if not reason:
            studies[row["study_accession"]].append(row)
    taken, out, looked = set(), [], 0
    for study in sorted(studies, key=rank):
        if len(out) >= SEALED + OPEN:
            break
        for row in sorted(studies[study], key=lambda r: rank(r["run_accession"]))[:3]:
            keys = {("lab", catalogue.lab({**row, "library_name": ""})), ("day", row["first_public"]), ("cell", row.get("cell"))} - {("lab", None), ("day", ""), ("cell", None)}
            if keys & taken:
                why["laboratory, day or flow cell already drawn"] += 1
                continue
            looked += 1
            found = genome(row["sample_accession"])
            time.sleep(0.25)
            if found:
                taken |= keys
                more = {"url": row["url"]} if profile in PORES else {}
                out.append(dict(**more, run=row["run_accession"], study=study, species=row["scientific_name"], date=row["first_public"], reads=int(row["read_count"]), length=round(int(row["base_count"]) / int(row["read_count"]) / (1 + KINDS[profile][2])),
                                genome=found[2], pieces=found[1], size=found[3], by=found[4]))
                break
            why["no genome of the sample"] += 1
    seal(out, seen)
    return dict(seed=SEED, date=time.strftime("%Y-%m-%d"), studies=len(studies), refused=dict(why.most_common()), runs=out)


RELATIVES = 12          # complete genomes of a species that are compared with a sample
SMALL = 15_000_000      # largest genome that a small part of a run covers
LARGE = 45_000_000      # the same for the third draw, which takes more of such a run. Moulds, many algae and malaria parasites are smaller
LEAF = 80_000_000       # bases of a plant that are read to find those of its chloroplasts, which are many in every cell


def related(species, most=SMALL):
    """Complete genomes of a species in random order, and their usual size. Of larger organisms few are complete, so those in few pieces count too."""
    for level in ("&filters.assembly_level=complete_genome",) + ("",) * (most > SMALL):
        reply = ask(f"{GENOMES}/taxon/{urllib.parse.quote(species)}/dataset_report?filters.assembly_version=current&filters.exclude_atypical=true&page_size=1000{level}")
        found = [(r["accession"], int(r["assembly_stats"]["total_sequence_length"])) for r in json.loads(reply or b"{}").get("reports", []) if r["accession"].startswith("GCA") and (level or int(r["assembly_stats"].get("number_of_contigs", 1)) <= 100)]
        found = [x for x in found if 1e6 <= x[1] <= most]
        if found:
            break
    size = sorted(n for _, n in found)[len(found) // 2] if found else 0
    return sorted((a for a, _ in found), key=rank)[:RELATIVES if size <= SMALL else 3], size


def draw_more(profile, entry):
    """Nanopore runs of microbes without a genome of their own sample, one of each study left, in random order. Their genome is that of a
    relative, corrected by the reads. Two fifths of them are sealed before any is opened, so that a test has enough runs."""
    out, taken = [], {("day", r["date"]) for r in entry["runs"]}
    drawn = {r["study"] for r in entry["runs"]}
    old = {r["run_accession"]: r for r in archive(profile)}
    for r in entry["runs"]:
        taken |= {("lab", catalogue.lab({**old[r["run"]], "library_name": ""})), ("cell", old[r["run"]].get("cell"))}
    for row in sorted(old.values(), key=lambda r: rank(r["study_accession"])):
        keys = {("lab", catalogue.lab({**row, "library_name": ""})), ("day", row["first_public"]), ("cell", row.get("cell"))} - {("lab", None), ("day", ""), ("cell", None)}
        if row["study_accession"] in drawn | used() or unfit(row, profile) or not row["scientific_name"] or keys & taken:
            continue
        near, size = related(row["scientific_name"])
        time.sleep(0.25)
        if near:
            taken |= keys
            out.append(dict(url=row["url"], run=row["run_accession"], study=row["study_accession"], species=row["scientific_name"], date=row["first_public"], reads=int(row["read_count"]),
                            length=round(int(row["base_count"]) / int(row["read_count"])), genomes=near, size=size))
    seal(out)
    return dict(entry, more=time.strftime("%Y-%m-%d"), runs=entry["runs"] + out)


TEXTS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
MODE = {"sup": re.compile(r"\bsup\b|super[- ]?(?:high[- ])?accura|_sup[_.@\]\d]", re.I), "hac": re.compile(r"\bhac\b|high[- ]accura|_hac[_.@\d]", re.I)}
NAMED = re.compile(r"r10\.?4\.?1?[\w.]*?_(sup|hac)[@_ -]*v?(\d\.\d)", re.I)
NUMBER = re.compile(r"\b(?:sup|super[- ]?accura\w+|hac)\b[^|.;]{0,40}?v?\.?\s?(5\.[02]|4\.[123])(?:\.0)?\b|(?:sup|hac)[@_-]?v?(5\.[02]|4\.[123])", re.I)
FILED = re.compile(r"bm(?:dna_r10\.4\.1_e8\.2_400bps_)?v?(\d\.\d)\.\d[._](sup|hac)(?![a-z])", re.I)   # as in x.dorado0.8.2.bm5.0.0.hac.sim.fastq.gz
# The basecaller inside the machine counts its versions from 7 and MinKNOW by year and month. What they write is known from laboratories that
# name both, see reports/FINDING-DATA.md. Other parts of that software have such numbers as well, so the name has to stand right before.
INSIDE = re.compile(r"dorado(?:[ _-]?(?:basecall(?:er|ing)?|server|version|model|for[ _-]promethion))*[ _:(,-]*v?\.?\s?7\.(\d+)\.\d+", re.I)
MONTH = re.compile(r"mini?know[^|\d]{0,60}v?\.?\s?25\.05\b", re.I)
TOOL = re.compile(r"dorado[^|;\d]{0,40}?v?\.?\s?(\d+)\.(\d+)", re.I)
OTHER = re.compile(r"r9\.?4|LSK1(?:09|10)|MIN106|PRO002|guppy|R10\.3", re.I)          # chemistry or program from before
OLD = re.compile(r"\b(?:RBK|LSK|NBD|RPB|RAD)[- ]?(?:00\d|1[01]\d)\b(?!\.)", re.I)   # kits before version 14, which no R10.4.1 model at 400 bases a second can read
MADE = re.compile(r"duplex|herro|error[- ]?correct|polished reads|metagenom|adaptive sampling|cas9|amplicon", re.I)  # not the plain reads of one organism


def written(text):
    """Mode and version of the basecaller as a laboratory describes it, None if that stays open. Dorado 0.7 to 0.9 takes version 5.0 of
    the models for this chemistry unless told otherwise, and Dorado 1 takes 5.2. Inside the machine 7.2 stands for 4.2, 7.3 to 7.8 for 4.3,
    7.9 for 5.0 and anything from 7.11 on for 5.2."""
    if OLD.search(text) and not re.search(r"(?:RBK|LSK|NBD|ULK)[- ]?114", text, re.I):
        return None
    if m := NAMED.search(text):
        return m[1].lower(), m[2]
    if m := FILED.search(text):
        return m[2].lower(), m[1]
    mode = next((m for m, words in MODE.items() if words.search(text)), None)
    if not mode or OTHER.search(text):
        return None
    if m := NUMBER.search(text):
        return mode, m[1] or m[2]
    if m := INSIDE.search(text):
        n = int(m[1])
        return (mode, "5.2") if n >= 11 else (mode, {2: "4.2", 9: "5.0", **dict.fromkeys(range(3, 9), "4.3")}[n]) if n in range(2, 10) else None
    if MONTH.search(text):
        return mode, "5.0"
    if m := TOOL.search(text):
        return (mode, "5.0") if m[1] == "0" and m[2] in "789" else (mode, "5.2") if m[1] == "1" else None
    return None


def describe():
    """What laboratories wrote about every nanopore run of a whole genome, and how they named its files. All runs and not one of each study,
    as a study may hold several basecallers. Goes on where it stopped."""
    folder, wait = HOME / "names", 0.4   # the archive allows three questions a second
    if not (folder / "all").exists():
        folder.mkdir(parents=True, exist_ok=True)
        if not (folder / "ids").exists():
            found, year = set(), int(SINCE[:4])
            while year <= time.gmtime().tm_year:          # it returns 100,000 at most
                for half in (("01/01", "06/30"), ("07/01", "12/31")):
                    days = " : ".join(f'"{max(f"{year}/{d}", SINCE.replace("-", "/"))}"[Publication Date]' for d in half)
                    term = f'"oxford nanopore"[Platform] AND "wgs"[Strategy] AND "genomic"[Source] AND ({days})'
                    found |= set(json.loads(ask(f"{TEXTS}/esearch.fcgi", urllib.parse.urlencode(dict(db="sra", retmax=100000, retmode="json", term=term)).encode()))["esearchresult"]["idlist"])
                    time.sleep(wait)
                year += 1
            (folder / "ids").write_text(" ".join(sorted(found, key=int)))
        found = (folder / "ids").read_text().split()
        for i in range(0, len(found), 200):
            if (kept := folder / f"{i}.jsonl").exists():
                continue
            time.sleep(wait)
            packages = ElementTree.fromstring(ask(f"{TEXTS}/efetch.fcgi", urllib.parse.urlencode(dict(db="sra", retmode="xml", id=",".join(found[i:i + 200]))).encode())).iter("EXPERIMENT_PACKAGE")
            lines = "".join(json.dumps(r) + "\n" for p in packages for r in told(p))
            kept.with_suffix(".part").write_text(lines)
            kept.with_suffix(".part").replace(kept)
        (folder / "all").touch()
    return [json.loads(line) for kept in sorted(folder.glob("*.jsonl")) for line in kept.read_text().splitlines()]


def told(package):
    """The runs of one experiment and all that is written about it."""
    e, s = package.find("EXPERIMENT"), package.find("STUDY")
    if e is None or s is None:
        return
    parts = [e.findtext("TITLE"), *(e.findtext(f".//{t}") for t in ("DESIGN_DESCRIPTION", "LIBRARY_CONSTRUCTION_PROTOCOL", "LIBRARY_NAME")), *(f"{a.findtext('TAG')}: {a.findtext('VALUE')}" for a in e.iter("EXPERIMENT_ATTRIBUTE")),
             *(f"{x.tag}: {x.text}" for x in e.iter() if x.tag in ("PROGRAM", "VERSION", "NOTES")), package.findtext("SAMPLE/TITLE")]
    project = next((x.text for x in s.iter("EXTERNAL_ID") if x.get("namespace") == "BioProject"), s.get("accession"))
    for r in package.iter("RUN"):
        yield dict(run=r.get("accession"), reads=r.get("total_spots"), bases=r.get("total_bases"), date=(r.get("published") or "")[:10], study=s.get("alias") if (s.get("alias") or "").startswith("PRJ") else project,
                   sample=next((x.text for x in package.iter("EXTERNAL_ID") if x.get("namespace") == "BioSample"), None), species=package.findtext("SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME"), lab=package.findtext("Organization/Name"),
                   selection=e.findtext(".//LIBRARY_SELECTION"), text=" | ".join(p for p in (*parts, *(f"{a.findtext('TAG')}: {a.findtext('VALUE')}" for a in r.iter("RUN_ATTRIBUTE"))) if p), files=[f.get("filename") for f in r.iter("SRAFile") if f.get("supertype") == "Original"])


def plastids(species):
    """Complete chloroplast genomes of a plant."""
    term = f'"{species}"[Organism] AND (chloroplast[Title] OR plastid[Title]) AND "complete genome"[Title] AND 90000:250000[SLEN]'
    found = json.loads(ask(f"{TEXTS}/esearch.fcgi", urllib.parse.urlencode(dict(db="nuccore", retmax=200, retmode="json", idtype="acc", term=term)).encode()) or b"{}")
    time.sleep(0.4)
    return sorted(found.get("esearchresult", {}).get("idlist", []), key=rank)[:3]


def listed():
    """One run of every nanopore study and basecaller model that is known, whether of use here or not, for whoever looks for runs next.
    `proof` says how the model is known: named in the file itself, told by the laboratory, or inferred from its version of Dorado."""
    out, drawn = {}, {r["study"]: r for p in PORES for r in book().get(p, {}).get("runs", [])}
    for r in headers():
        if len(r["models"]) == 1:
            out[r["study_accession"], r["models"][0]] = dict(run=r["run_accession"], species=r["scientific_name"], lab=r["center_name"], date=r["first_public"], reads=int(r["read_count"] or 0), bases=int(r["base_count"] or 0), proof="named", url=r["url"])
    for r in sorted(describe(), key=lambda r: rank(r["run"])):
        text = f"{r['text']} | {' '.join(f or '' for f in r['files'])}"
        if not (model := written(text)):
            continue
        key = r["study"], f"dna_r10.4.1_e8.2_400bps_{model[0]}@v{model[1]}.0"
        word = NAMED.search(text) or FILED.search(text) or NUMBER.search(text)
        if key not in out or out[key]["proof"] != "named" and drawn.get(r["study"], {}).get("run") == r["run"]:
            at = max(0, (word or INSIDE.search(text) or MONTH.search(text) or TOOL.search(text)).start() - 80)
            out[key] = dict(run=r["run"], species=r["species"], lab=r["lab"], date=r["date"], reads=int(r["reads"] or 0), bases=int(r["bases"] or 0), proof="told" if word else "inferred", said=" ".join(text[at:at + 200].split()))
            if MADE.search(f"{text} {r['species']}"):
                out[key]["plain"] = False   # duplex, corrected, enriched or of many organisms
    for (study, model), x in out.items():
        if (d := drawn.get(study)) and d["run"] == x["run"]:
            x["state"] = "sealed, never open" if d["part"] == "sealed" and "why" not in d else "of use" if d.get("why") == [] else "refused: " + "; ".join(d.get("why") or ["not opened"])
    return [dict(study=s, model=m, **x) for (s, m), x in sorted(out.items(), key=lambda k: (k[0][1], k[0][0]))]


SAME = {"the university of adelaide": "adelaide university", "university of melbourne": "microbiological diagnostic unit public health laboratory", "national institute of research and innovation": "riga stradins university",
        "university of california santa cruz": "ucsc", "ucsc genomics institute": "ucsc"}   # one laboratory or institute under two names, or two that describe their work word by word alike
SEEN = {"PRJEB85558"}   # looked at before the draw, so it cannot be sealed


def draw_told(profile, entry):
    """Runs whose laboratory names the basecaller of this model in words or in its files, one of each laboratory in random order, of any
    organism with a genome of up to `LARGE` letters, or of a plant with known chloroplasts. The genome is that of the sample, or of a
    relative that the reads correct. Two fifths are sealed before any is opened."""
    out, why, studies = [], Counter(), defaultdict(list)
    want = profile.rsplit("-", 1)[1], re.search(r"@v(\d\.\d)", KINDS[profile][0])[1]
    drawn = {r["study"] for p in PORES for r in book().get(p, {}).get("runs", [])}
    def lab(name, day):
        name = catalogue.lab(dict(center_name=(name or "").split(";")[0])) or day      # the day of release stands for a laboratory without a name
        return SAME.get(name, name)
    filed = [dict(run=r["run_accession"], reads=r["read_count"], bases=r["base_count"], date=r["first_public"], study=r["study_accession"], sample=r["sample_accession"], species=r["scientific_name"], lab=r["center_name"],
                  selection=r["library_selection"], text="", files=[r["url"].rsplit("/", 1)[-1]], url=r["url"]) for r in archive(profile)]
    past = [r for p in PORES for r in book().get(p, {}).get("runs", [])] + entry["runs"]       # of both models, so that none learns from a laboratory that tests the other
    taken = {lab(r["lab"], r["date"]) for r in past if r.get("lab")} | {lab(r["center_name"], r["first_public"]) for r in headers() if r["run_accession"] in {r["run"] for r in past}}
    for r in filed + describe():
        words = f"{r['text']} | {' '.join(f or '' for f in r['files'])}"
        if ("url" in r or written(words) == want) and r["date"] >= SINCE and r["study"] not in used() | drawn and r["species"] and not MADE.search(f"{words} {r['species']}"):
            studies[r["study"]].append(r)
    for study in sorted(studies, key=rank):
        fit = []
        for r in {r["run"]: r for r in studies[study]}.values():
            reason = unfit(dict(library_source="GENOMIC", library_selection=r["selection"], read_count=r["reads"], base_count=r["bases"]), profile)
            if reason or lab(r["lab"], r["date"]) in taken:
                why[reason or "laboratory already drawn"] += 1
            else:
                fit.append(r)
        for r in sorted(fit, key=lambda r: rank(r["run"]))[:3]:
            own, near, leaf = genome(r["sample"], LARGE), [], []
            size = own[3] if own else 0
            if not own:
                near, size = related(r["species"], LARGE)
            if not own and not near:
                leaf, size = plastids(r["species"]), 155_000
            time.sleep(0.25)
            if not own and not near and not leaf:
                why["no genome of up to 45 million letters and no chloroplast"] += 1
                continue
            taken.add(lab(r["lab"], r["date"]))
            out.append(dict(**({"url": r["url"]} if "url" in r else {}), run=r["run"], study=study, species=r["species"], date=r["date"], reads=int(r["reads"]), length=round(int(r["bases"]) / int(r["reads"])), size=size, lab=r["lab"],
                            **(dict(genome=own[2], pieces=own[1], by=own[4]) if own else dict(genomes=near or leaf)), **(dict(plastid=True) if leaf else {})))
            break
    seal(out, SEEN)
    before = [{k: entry[k] for k in ("told", "told_studies", "told_refused")}] if "told" in entry else []
    return dict(entry, told_before=entry.get("told_before", []) + before, told=time.strftime("%Y-%m-%d"), told_studies=len(studies), told_refused=dict(why.most_common()), runs=entry["runs"] + out)


def draw_wide(profile, entry, groups=GROUPS):
    """Runs of every kind of organism in random order, one of each study and laboratory and two of a species at most. The genome is that of
    the sample, or that of the species where the sample is of the strain it was made from. The first two fifths of each kind are sealed."""
    out, why, drawn = [], Counter(), {r["study"] for r in entry["runs"]} | used()
    taken = {("day", r["date"]) for r in entry["runs"]}
    if (HOME / f"{profile}.tsv").exists():
        mine = {r["run"] for r in entry["runs"]}
        taken |= {("lab", catalogue.lab({**r, "library_name": ""})) for r in archive(profile) if r["run_accession"] in mine} - {("lab", None)}
    for group in groups:
        studies, runs, species = defaultdict(list), [], Counter()
        listed = genomes(group) if group in ("plants", "animals") else None
        for row in archive(profile, group):
            reason = "study already used" if row["study_accession"] in drawn else unfit(row, profile)
            if reason:
                why[reason] += 1
            else:
                studies[row["study_accession"]].append(row)
        for study in sorted(studies, key=rank):
            if len(runs) >= WIDE.get(group, 10):
                break
            for row in sorted(studies[study], key=lambda r: rank(r["run_accession"]))[:2]:
                keys = {("lab", catalogue.lab({**row, "library_name": ""})), ("day", row["first_public"])} - {("lab", None), ("day", "")}
                name = " ".join(row["scientific_name"].split()[:2])
                if keys & taken or species[name] >= 2 or MADE.search(f"{row['scientific_name']} {row['experiment_title']}"):
                    why["laboratory, day or species already drawn, or no plain sample"] += 1
                    continue
                own = best(listed.get(row["sample_accession"], []), GROUPS[group][1]) if listed is not None else genome(row["sample_accession"], GROUPS[group][1])
                time.sleep(0.25 * (listed is None))
                strain = KNOWN.get(name)
                if own:
                    more = dict(genome=own[2], pieces=own[1], size=own[3], by=own[4])
                elif strain and re.search(strain[0], f"{row['strain']} {row['sample_title']} {row['experiment_title']}", re.I):
                    more = dict(genome=strain[1], pieces=1, size=strain[2], by="genome of the species")
                else:
                    why["no genome of the sample"] += 1
                    continue
                if int(row["base_count"]) < 12 * more["size"]:
                    why["covers its genome less than 12 times"] += 1
                    continue
                taken |= keys
                species[name] += 1
                drawn.add(study)
                runs.append(dict(group=group, run=row["run_accession"], study=study, species=row["scientific_name"], date=row["first_public"], reads=int(row["read_count"]),
                                 length=round(int(row["base_count"]) / int(row["read_count"]) / (1 + KINDS[profile][2])), **more))
                break
        seal(runs)
        out += runs
        print(profile, group, len(studies), "studies fit,", len(runs), "drawn", flush=True)
    return dict(entry, wide=time.strftime("%Y-%m-%d"), wide_refused=dict(why.most_common()), runs=entry["runs"] + out)


def seal(runs, seen=()):
    """The first runs of the order are sealed, two fifths of all at most."""
    left = min(SEALED, 2 * len(runs) // 5)
    for row in runs:
        row["part"] = "open" if row["study"] in seen or not left else "sealed"
        left -= row["part"] == "sealed"


def book():
    return json.loads(FILE.read_text()) if FILE.exists() else {}


def save(profile, entry):
    """Several programs may write at once."""
    HOME.mkdir(parents=True, exist_ok=True)
    with (HOME / "lock").open("w") as gate:
        fcntl.flock(gate, fcntl.LOCK_EX)
        all_ = {**book(), profile: entry}
        lines = [f' {json.dumps(p)}: {{{", ".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in e.items() if k != "runs")}, "runs": [\n' + ",\n".join(f"  {json.dumps(r, ensure_ascii=False)}" for r in e["runs"]) + "\n ]}" for p, e in sorted(all_.items())]
        fresh = FILE.with_suffix(".part")
        fresh.write_text("{\n" + ",\n".join(lines) + "\n}\n")
        fresh.replace(FILE)


def used():
    """Studies of the first draw and of all runs that ever served for anything."""
    first = json.loads(catalogue.FILE.read_text())
    return {r.get("study") for r in first["runs"]} | {r[1] for d in first["draws"].values() for r in d["runs"]}


DEPTH = 20                  # wanted depth of the genome, enough to tell the sample's own variants from errors
PAIRS = (60_000, 400_000)
BASES = 15, 100_000_000     # of long reads: depth, and most of them
MORE = 25, 200_000_000      # the same where the reads also have to correct a genome
FACTS = 3                   # definition of the facts below
LEAST = {True: (3, 10), False: (2, 6)}  # reads on each strand and in all that tell what a sample holds, for short and for HiFi reads
CODE = np.full(256, 4)
CODE[list(b"ACGT")] = range(4)


def plain(text):
    """FASTA with one line for each sequence and N for all that is unknown."""
    parts = [(head.split()[0], "".join(seq).upper()) for head, *seq in (x.split("\n") for x in text.split(">")[1:])]
    return "".join(f">{n}\n{re.sub('[^ACGT]', 'N', s)}\n" for n, s in parts)


def sequence(accession):
    if not accession.startswith("GC"):  # a chloroplast is no assembly of its own
        time.sleep(0.4)
        return plain(ask(f"{TEXTS}/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id={accession}").decode("ascii"))
    with zipfile.ZipFile(io.BytesIO(ask(f"{GENOMES}/accession/{accession}/download?include_annotation_type=GENOME_FASTA"))) as box:
        return plain(box.read(next(n for n in box.namelist() if n.endswith("_genomic.fna"))).decode("ascii"))


def belonging(reads, text, folder):
    """Leaves only the reads that belong to a small part of the genome from end to end, and says how many of all did. Those across the
    ends of its circle go too, as do long ones of the other form of a chloroplast, whose small half is turned around."""
    (folder / "part.fa").write_text(text)
    hits = subprocess.run(["minimap2", "-t", "4", "-cx", "map-ont", "--secondary=no", "part.fa", reads.name], cwd=folder, capture_output=True, text=True, check=True).stdout
    spans = defaultdict(float)
    for x in (line.split("\t") for line in hits.splitlines()):
        spans[x[0]] = max(spans[x[0]], (int(x[3]) - int(x[2])) / int(x[1]))
    lines = reads.read_text().split("\n")
    records = ["\n".join(lines[i:i + 4]) + "\n" for i in range(0, len(lines) - 3, 4)]
    mine = [r for r in records if spans.get(r[1:].split(None, 1)[0], 0) >= 0.9]
    reads.write_text("".join(mine))
    deep = sum(len(r.split("\n", 2)[1]) for r in mine) / sum(len(x) for x in text.split("\n") if not x.startswith(">"))
    if deep < 10:  # no genome is read less deeply
        raise LookupError(f"{len(mine)} of {len(records)} reads come from chloroplasts and cover their genome {deep:.0f} times")
    return round(len(mine) / len(records), 4)


def reference(row, folder, reads=None):
    """The genome of the sample, or that of its closest relative, corrected by the reads."""
    path = folder / "ref.fa"
    if not path.exists():
        path.write_text(sequence(row["genome"]) if "genome" in row else corrected(row["genomes"], folder, reads, sure=0 if row.get("plastid") else 20))
    with pysam.FastxFile(str(path)) as f:
        return {r.name: r.sequence for r in f}


def corrected(near, folder, reads, rounds=3, sure=20):
    """The relative that most bases of some reads agree with, with the letters that the reads of this sample show. What they do not
    cover becomes unknown. Errors that most reads share would be hidden, but strains differ in far more places than that. Chloroplasts
    hold a sixth of their genome twice, letter by letter, so there it does not matter which of both a read belongs to."""
    known, best = folder / "near.fa", (-1, "")
    some = folder / "some.fastq"
    with reads.open() as f, some.open("w") as out:
        out.writelines(line for line, _ in zip(f, range(4 * 1500)))
    for accession in near:
        text = sequence(accession)
        known.write_text(text)
        hits = subprocess.run(["minimap2", "-t", "4", "-cx", "map-ont", "--secondary=no", known.name, some.name], cwd=folder, capture_output=True, text=True, check=True).stdout
        best = max(best, (sum(int(x.split("\t")[9]) for x in hits.splitlines()), text))
    for _ in range(rounds):
        known.write_text(best[1])
        maps = subprocess.run(["minimap2", "-t", "4", "-ax", "map-ont", "--secondary=no", known.name, reads.name], cwd=folder, capture_output=True, check=True).stdout
        subprocess.run(["samtools", "sort", "-m", "256M", "-o", "near.bam", "-"], cwd=folder, input=maps, capture_output=True, check=True)
        pysam.index(str(folder / "near.bam"))
        done = subprocess.run(["samtools", "consensus", "-a", "--config", "r10.4_sup", "--min-MQ", str(sure), "--show-del", "no", "--show-ins", "yes", "near.bam"], cwd=folder, capture_output=True, text=True, check=True)
        best = 0, plain(done.stdout)
        if not re.search("[ACGT]", re.sub(">.*", "", best[1])):
            raise LookupError("hardly any read belongs to the genome of the sample")
    return best[1]


GLANCE = {True: 3000, False: 60}   # spots that tell the machine


def fetch(row, folder, paired, glance=False, depth=0):
    """Spots from the middle of a run, away from the edge of the flow cell where files begin."""
    if glance and "url" in row:
        # A few reads tell whether the archive has the run. Its basecaller is known from the file of the laboratory.
        most = 40
    elif glance:
        most = GLANCE[paired]
    elif paired:
        most = int(min(max(DEPTH * row["size"] / 2 / row["length"], PAIRS[0]), PAIRS[1] if "group" not in row else 10**8))
    else:
        deep, bases = BASES if "genome" in row else MORE
        most = int((LEAF if row.get("plastid") else max(min(deep * row["size"], bases), 10 * row["size"])) / row["length"])
    most = max(most, int(depth * row["size"] / row["length"])) if depth else most
    first = max(0, row["reads"] - most) // 2 + 1
    dump = Path(os.environ["CONDA_PREFIX"]).parent / "additional/bin/fastq-dump"
    files = [folder / f"{row['run']}{x}.fastq" for x in (("_1", "_2") if paired else ("",))]
    for i in range(4):
        done = subprocess.run([str(dump), "--split-3", "--origfmt", "-N", str(first), "-X", str(first + most - 1), "-O", str(folder), row["run"]], capture_output=True, text=True)
        if done.returncode == 0:
            break
        if "url" in row and "failed to resolve accession" in done.stderr:
            # A quality of a nanopore read takes about five bits and a base two.
            return [pores(row, folder, 300_000 if glance else int(0.9 * most * row["length"]))]
        time.sleep(20 * (i + 1))
    else:
        raise OSError(f"{row['run']} could not be downloaded: {done.stderr[-200:]}")
    if not all(f.exists() for f in files):
        raise LookupError("holds no pairs" if paired else "holds no reads")
    return files


def pores(row, folder, size):
    """Reads from the beginning of a file as the laboratory sent it, with the basecaller in their names."""
    for wait in (15, 15, 30, 60, 120, 300, 900, 1800, None):  # a busy archive turns every second request away, and at times all
        try:
            data = unpacked(part_of(row["url"], size))
            break
        except urllib.error.HTTPError:
            raise
        except OSError:
            if wait is None:
                raise
            time.sleep(wait)
    out = folder / f"{row['run']}.fastq"
    if data[:4] == b"BAM\1":
        lines, at = [], 12 + int.from_bytes(data[4:8], "little")
        for _ in range(int.from_bytes(data[at - 4:at], "little")):
            at += 8 + int.from_bytes(data[at:at + 4], "little")
        while at + 4 <= len(data) and at + 4 + (n := int.from_bytes(data[at:at + 4], "little")) <= len(data):
            r, at = data[at + 4:at + 4 + n], at + 4 + n
            name, ops, length = r[8], int.from_bytes(r[12:14], "little"), int.from_bytes(r[16:20], "little")
            base = 32 + name + 4 * ops
            seq = "".join("=ACMGRSVTWYHKDBN"[b >> 4] + "=ACMGRSVTWYHKDBN"[b & 15] for b in r[base:base + (length + 1) // 2])[:length]
            tail = base + (length + 1) // 2
            told = MODEL.search(r[tail + length:].decode("latin1"))
            lines.append(f"@{r[32:32 + name - 1].decode()} {told[0] if told else ''}\n{seq}\n+\n{''.join(chr(q + 33) for q in r[tail:tail + length])}\n")
        text = "".join(lines)
    else:
        lines = data.decode("latin1").split("\n")
        text = "\n".join(lines[:(len(lines) - 1) // 4 * 4]) + "\n"
    out.write_text(text)
    return out


def names(path, most=20_000):
    """What reads tell by themselves: instrument, quality values, lengths and adapters."""
    who, told, values, lengths, adapter, poor = Counter(), Counter(), Counter(), Counter(), 0, 0
    with pysam.FastxFile(str(path)) as f:
        for r, _ in zip(f, range(most)):
            words = f"{r.name} {r.comment or ''}".split()
            who[next((w.split(":")[0].lstrip("@") for w in words if w.count(":") >= 4), next((w.split("/")[0].split("_")[0].lstrip("@") for w in words if re.match(r"@?m\d+", w)), ""))] += 1
            told.update(MODEL.findall(f"{r.name} {r.comment or ''}")[:1])
            values.update(r.quality)
            lengths[len(r.sequence)] += 1
            adapter += "AGATCGGAAGAGC" in r.sequence or "CTGTCTCTTATA" in r.sequence
            poor += (10 ** (-np.asarray(r.get_quality_array(), float) / 10)).mean() > 0.011
    n, total = sum(lengths.values()), sum(values.values())
    return dict(names=(told or who).most_common(1)[0][0] or None, values={ord(c) - 33: round(k / total, 5) for c, k in sorted(values.items())},
                cycles=max(lengths), full=round(lengths[max(lengths)] / n, 3), adapter=round(adapter / n, 3), poor=round(poor / n, 3))


def steps(read):
    """Aligned pieces of a read as (first base of the read, first of the genome, length)."""
    p, i = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            yield i, p, n
        p += n if op in (0, 2, 3, 7, 8) else 0
        i += n if op in (0, 1, 4, 7, 8) else 0


def confident(reads, size, least=30):
    """Counts of A, C, G and T per strand and position from confident bases only. Errors are rare among these however bad a run is."""
    seen = np.zeros((2, size, 5), np.int32)
    for r in reads:
        if r.flag & 0xF04 or r.mapping_quality < 20 or r.query_qualities is None:
            continue
        letters = np.where(np.asarray(r.query_qualities) >= least, CODE[np.frombuffer(r.query_sequence.encode(), np.uint8)], 4)
        for i, p, n in steps(r):
            seen[int(r.is_reverse)][np.arange(p, p + n), letters[i:i + n]] += 1
    return seen[:, :, :4]


def broken(quality, wrong, least=0.02):
    """Cycles where the machine failed: a bubble or a shift of the image spoils one cycle and spares its neighbours."""
    around = lambda x, i: np.median(np.concatenate([x[max(0, i - 6):i - 1], x[i + 2:i + 7]]))
    return [i for i in range(6, len(quality) - 6) if quality[i] < around(quality, i) - 8 or wrong[i] > least + 4 * around(wrong, i)]


def trimmed(length, fragment, cycles):
    """Whether somebody cut the poor end of a read. The machine's own software cuts too, but where the fragment ends, and a few bases
    more where the read by chance ends like the start of the adapter."""
    return length < cycles - 5 and abs(length - fragment) > 5


def stretches(want):
    """Length of the run of one letter that every place belongs to."""
    edge = np.flatnonzero(np.diff(want, prepend=-1, append=-1))
    return np.repeat(np.diff(edge), np.diff(edge))


def look(bam, ref, paired, most=60_000, copies=False):
    """The same facts for every run. None of them is the error rate, which is only noted: `errors` and `sure`, per million bases.
    With `copies` the organism may hold several copies of its genome. Where these differ, nothing is learned."""
    placed = other = total = 0
    seen = {}
    with pysam.AlignmentFile(str(bam)) as f:
        for r in f:
            if not r.flag & 0x900:
                placed, other, total = placed + (not r.is_unmapped), other + r.is_unmapped, total + (r.query_alignment_length or 0)
        # Chance repeats an error more often in deeper data, so all runs are thinned to the same depth.
        share = min(1.0, DEPTH * sum(map(len, ref.values())) / max(1, total))
        for n, seq in ref.items():
            some = [r for r in f.fetch(n) if zlib.crc32(r.query_name.encode()) < share * 2**32]
            seen[n] = catalogue.tally(some, len(seq)), confident(some, len(seq))
    good, thin, differ, mixed, sites, shares, doubt = {}, 0, 0, 0, 0, [], {}
    for n, seq in ref.items():
        all_, alone = seen.pop(n)
        good[n] = np.frombuffer(catalogue.agrees(all_, seq, 0.25, *LEAST[paired]), np.uint8) == 1
        want = CODE[np.frombuffer(seq.encode(), np.uint8)]
        depth = all_[:, :, :5].sum(2)
        if copies:
            shares.append(alleles.places(alone, want))
            some = alleles.strict(alone, (depth.sum(0), (all_[:, :, 4] + all_[:, :, 5]).sum(0)), want, stretches(want))
            doubt[n] = np.convolve(some, np.ones(2 * catalogue.FLANK + 1), "same") > 0.5
        alone[:, np.flatnonzero(want < 4), want[want < 4]] = 0
        ok = (depth.min(0) >= LEAST[paired][0]) & (depth.sum(0) >= LEAST[paired][1]) & (want < 4)
        thin, sites = thin + int((~ok).sum()), sites + len(seq)
        share = alone.sum(0) / np.maximum(depth.sum(0), 1)[:, None]
        both = alone.min(0) >= 1
        differ += int((ok[:, None] & both & (share >= 0.5)).any(1).sum())
        # The same other letter, read with confidence in several molecules of either strand, and yet in few: a second strain in the tube.
        mixed += int((ok[:, None] & both & (alone.sum(0) >= 3) & (share < 0.5)).any(1).sum())
    sample = alleles.judge(*(np.concatenate(x) for x in zip(*shares))) if copies else {}
    if sample.get("sort", "").endswith("copies"):
        good = {n: g & ~doubt[n] for n, g in good.items()}
    size = 1 + max((r.query_length for r, _ in zip(pysam.AlignmentFile(str(bam)), range(5000))), default=0) if paired else 0
    whole, short, last, middle = 0, 0, np.zeros(5), np.zeros(5)
    count, bad, total = np.zeros((2, size)), np.zeros((2, size)), np.zeros((2, size))
    errors, sure, bases, high = 0, 0, 0, 0
    with pysam.AlignmentFile(str(bam)) as f:
        jump = max(1, (placed + other) // most)
        for k, r in enumerate(f):
            if k % jump or r.flag & 0xF04 or r.mapping_quality < 20 or r.query_qualities is None:
                continue
            q, s = np.asarray(r.query_qualities), CODE[np.frombuffer(r.query_sequence.encode(), np.uint8)]
            if paired and r.is_proper_pair:
                whole, short = whole + 1, short + trimmed(r.query_length, abs(r.template_length), size - 1)
                if r.query_length == size - 1:
                    ends = s[::-1] if r.is_reverse else s
                    last[ends[-1] if not r.is_reverse or ends[-1] > 3 else 3 - ends[-1]] += 1
                    middle[ends[size // 2] if not r.is_reverse or ends[size // 2] > 3 else 3 - ends[size // 2]] += 1
            for i, p, n in steps(r):
                keep = good[r.reference_name][p:p + n]
                want = CODE[np.frombuffer(ref[r.reference_name][p:p + n].encode(), np.uint8)]
                off = (s[i:i + n] != want) & keep
                errors, bases, sure, high = errors + int(off.sum()), bases + int(keep.sum()), sure + int((off & (q[i:i + n] >= 30)).sum()), high + int((keep & (q[i:i + n] >= 30)).sum())
                if paired:
                    at = np.arange(i, i + n)
                    at = len(q) - 1 - at if r.is_reverse else at
                    mate = int(r.is_read2)
                    np.add.at(count[mate], at, keep)
                    np.add.at(bad[mate], at, off)
                    np.add.at(total[mate], at, q[i:i + n] * keep)
    out = dict(mapped=round(placed / max(1, placed + other), 4), thin=round(thin / sites, 4), differ=round(1e6 * differ / sites, 1), mixed=round(1e6 * mixed / sites, 1),
               errors=round(1e6 * errors / max(1, bases)), sure=round(1e6 * sure / max(1, high), 1), **({"sample": sample} if copies else {}))
    if paired:
        with pysam.AlignmentFile(str(bam)) as f:
            hidden = {n: "".join(b if k else "N" for b, k in zip(s, good[n])) for n, s in ref.items()}
            out["damage"] = round(catalogue.damage((r for k, r in enumerate(f) if k % jump == 0), hidden), 3)
        n = np.maximum(count, 1)
        out["cut"] = round(short / max(1, whole), 3)
        # Where adapters were cut off, no whole read ends in the first base of the adapter.
        out["tail"] = round(float(np.min((last[:4] / max(1, last[:4].sum())) / np.maximum(middle[:4] / max(1, middle[:4].sum()), 0.01))), 3)
        out["broken"] = [[mate + 1, c + 1] for mate in (0, 1) for c in broken((total / n)[mate][:size - 1], (bad / n)[mate][:size - 1])]
    return out, good


def windows(folder, ref, run, paired):
    """Leaves only a few stretches of a large genome, drawn at random, and the molecules that lie in them from end to end."""
    count, span = WINDOWS
    rng, places = np.random.default_rng(zlib.crc32(run.encode())), []
    free = [(n, a) for n, s in ref.items() for a in range(0, len(s) - span + 1, span)] or [(n, 0) for n in ref]
    for i in rng.permutation(len(free))[:count]:
        places.append((free[i][0], free[i][1], min(len(ref[free[i][0]]), free[i][1] + span)))
    texts = {}
    with pysam.AlignmentFile(str(folder / "map.bam")) as f:
        for n, a, b in places:
            for r in f.fetch(n, a, b):
                if r.flag & 0x904 or r.reference_start < a or r.reference_end > b or r.query_qualities is None or paired and not r.is_proper_pair:
                    continue
                texts.setdefault(r.query_name, {})[r.is_read2] = f"@{r.query_name}\n{r.get_forward_sequence()}\n+\n{pysam.array_to_qualitystring(r.get_forward_qualities())}\n"
    whole = [t for t in texts.values() if len(t) == 1 + paired]
    files = [folder / f"small_{mate}.fastq" for mate in range(1 + paired)]
    for mate, f in enumerate(files):
        f.write_text("".join(t[bool(mate)] for t in whole))
    (folder / "ref.fa").write_text("".join(f">{n}_{a}\n{ref[n][a:b]}\n" for n, a, b in places))
    return files


def aligned(folder, profile, files, run):
    with (folder / "map.log").open("w") as log:
        maps = subprocess.Popen(["minimap2", "-t", "2", "-ax", preset(profile), "ref.fa", *(f.name for f in files)], cwd=folder, stdout=subprocess.PIPE, stderr=log)
        subprocess.run(["samtools", "sort", "-m", "256M", "-o", "map.bam", "-"], cwd=folder, stdin=maps.stdout, stderr=log, check=True)
        if maps.wait():
            raise OSError(f"{run} could not be mapped")
    pysam.index(str(folder / "map.bam"))


def second(row, folder, ref, paired, seen, profile):
    """Judges a run again that looks like a mixture, if its organism may hold several copies of its genome. See reports/ALLELES.md."""
    if row.get("group") not in COPIES or "kept" in seen or "refused" in seen or seen.get("differ", 0) <= DIFFER and seen.get("mixed", 0) <= MIXED:
        return False
    more, good = look(folder / "map.bam", ref, paired, copies=True)
    if not paired and more["sample"]["sort"].endswith("copies"):
        # One read alone does not tell a copy from an error, so more of them are fetched.
        deep = folder / "deep"
        deep.mkdir(exist_ok=True)
        files = fetch(row, deep, paired, depth=COPIED)
        ref = reference(row, deep, files[0])
        aligned(deep, profile, files, row["run"])
        if sum(map(len, ref.values())) > LARGE:
            files += windows(deep, ref, row["run"], paired)
            aligned(deep, profile, files[-1:], row["run"])
            ref = reference(row, deep)
        more, good = look(deep / "map.bam", ref, paired, copies=True)
        for f in files:
            f.unlink()
        for f in deep.iterdir():
            f.replace(folder / f.name)
        deep.rmdir()
    seen.update(more, kept=round(float(sum(g.sum() for g in good.values()) / sum(map(len, good.values()))), 3))
    np.savez_compressed(folder / "known.npz", **good)
    return True


def get(row, profile):
    """Everything about one run, kept in a folder of its own. The reads stay as an alignment to the genome of their sample."""
    folder, paired = HOME / "runs" / row["run"], KINDS[profile][2]
    folder.mkdir(parents=True, exist_ok=True)
    if (folder / "seen.json").exists():
        out = json.loads((folder / "seen.json").read_text())
        if out.get("facts") != FACTS and "refused" not in out and not (folder / "map.bam").exists():
            (folder / "seen.json").unlink()  # was ruled out by older rules before it was mapped
            return get(row, profile)
        if out.get("facts") != FACTS and (folder / "map.bam").exists():  # the facts are defined anew, the reads are still there
            more, good = look(folder / "map.bam", reference(row, folder), paired)
            out.update(more, facts=FACTS)
            np.savez_compressed(folder / "known.npz", **good)
            (folder / "seen.json").write_text(json.dumps(out))
        if (folder / "map.bam").exists() and second(row, folder, reference(row, folder), paired, out, profile):
            (folder / "seen.json").write_text(json.dumps(out))
        return out
    def named(path):
        """The archive's copy lost the basecaller, which the file of the laboratory names."""
        out = names(path)
        return out | dict(names=out["names"] or KINDS[profile][0]) if "url" in row else out
    try:
        out = named(fetch(row, folder, paired, glance=True)[0])
        if refuse(profile, out):  # some reads are enough to rule it out, so the others are left where they are
            (folder / "seen.json").write_text(json.dumps(out | dict(facts=FACTS)))
            return out
        files = fetch(row, folder, paired)
        part = {"leaf": belonging(files[0], sequence(row["genomes"][0]), folder)} if row.get("plastid") else {}
        ref = reference(row, folder, files[0])
    except LookupError as error:
        out = dict(refused=str(error))
    else:
        out = named(files[0]) | part
        aligned(folder, profile, files, row["run"])
        if sum(map(len, ref.values())) > LARGE:
            with pysam.AlignmentFile(str(folder / "map.bam")) as f:
                part["mapped"] = round(f.mapped / max(1, f.mapped + f.unmapped), 4)   # of the whole genome
            files += windows(folder, ref, row["run"], paired)
            aligned(folder, profile, files[-1 - paired:], row["run"])
            ref = reference(row, folder)
        more, good = look(folder / "map.bam", ref, paired)
        out.update(more, facts=FACTS, **part)
        np.savez_compressed(folder / "known.npz", **good)
        second(row, folder, ref, paired, out, profile)
        for f in files:
            f.unlink()
    (folder / "seen.json").write_text(json.dumps(out))
    return out


# Read names by machine. One run of an instrument LL, filed as NovaSeq X Plus, holds quality values that only a NovaSeq X writes.
NAMES = {p: re.escape(KINDS[p][0]) if p in PORES else catalogue.PLATFORMS[p]["names"] for p in KINDS} | {
    "novaseq-x": r"L[HL]\d+",
    # A Sequel IIe computes the same reads by itself. A name with 54 and U is a Sequel made into a Sequel II: its reads come from places
    # up to 180 million on the chip, and that of a Sequel ends at about 75 million.
    "sequel2-hifi": r"m64\d{3}e?|m54\d{3}U",
    # Laboratories gave these machines names of their own. No other one that reads 250 bases twice is filed here, but for those named so.
    "hiseq-2500": r"(?!M\d|MISEQ|MN|A\d{5}|L[HL]\d|VH\d|N[BSD]\d|E\d{5}|ST-|[JK]\d{5}|FS\d).+"}
# Quality values that a machine can write, by kind. One model writes one kind. Rare values may be missing, and some files hold 0.
VALUES = {
    "novaseq-x": {"older": {2, 12, 24, 40}, "newer": {2, 9, 24, 40, 41}},
    "nextseq-2000": {"older": {2, 12, 26, 34}, "newer": {2, 12, 24, 40}},
    "novaseq-6000": {"older": {2, 11, 25, 37}},
    "revio-hifi": {"older": {3, 10, 17, 22, 27, 35, 40}},
}


def kind(profile, values):
    """The kind of quality values that a run holds, None for one that this machine cannot write."""
    seen, known = {int(v) for v, share in values.items() if share > 0} - {0}, VALUES.get(profile)
    if known is None:
        # A HiSeq gives 40 and more to every third base, a MiSeq to none. Some laboratories file one as the other.
        other = profile == "hiseq-2500" and sum(share for v, share in values.items() if int(v) >= 40) < 0.05
        return "whole scale" if len(seen) > 12 and not other else None
    return next((name for name, all_ in known.items() if seen <= all_), None)


# Least share of bases with a quality of 40 or more. All SUP laboratories have 38% or more. The same reads of three bacteria, by the simple
# and by the HAC basecaller of version 5.0, have 1 to 2% and 14 to 22%, other HAC laboratories 27 to 37%.
SIMPLE = {"ont-r10-sup": 0.2, "ont-r10-hac": 0.08}


def refuse(profile, seen, sealed=False):
    """Every reason against a run. How many errors it holds is none. A run is faulty where the sample is not what the archive says, where
    somebody cut the reads, or where the DNA and not the machine made the errors. The last does not keep it from a test."""
    if "refused" in seen:
        return [seen["refused"]]
    out, paired = [], KINDS[profile][2]
    if seen["names"] and not re.fullmatch(NAMES[profile], seen["names"], re.IGNORECASE):
        out.append(f"reads named {seen['names']} come from another machine")
    if kind(profile, seen["values"]) is None:
        out.append(f"quality values {sorted(map(int, seen['values']))[:12]} are not those of this machine")
    good = sum(v for q, v in seen["values"].items() if int(q) >= 40)
    if profile in PORES and not seen["names"] and good < SIMPLE[profile]:
        # A name in the reads is proof, but a description may be wrong. Two of the first 28 laboratories had 0% and 5% of such bases.
        out.append(f"only {good:.0%} of the bases have high quality, so a simpler basecaller wrote them than the laboratory says")
    if paired and seen["full"] < 0.3:
        out.append(f"only {seen['full']:.0%} of the reads have full length")
    if seen.get("cut", 0) >= 0.1:
        out.append(f"{seen['cut']:.0%} of the reads were cut, and not where the fragment ends")
    if not paired and profile not in PORES and seen.get("poor", 0) > 0.5:  # rounded qualities promise a little less, so some reads of every run do
        out.append(f"{seen['poor']:.0%} of the reads promise less than 99%, which HiFi reads by definition do not")
    if seen["adapter"] >= 0.5:
        out.append(f"{seen['adapter']:.0%} of the reads run into the adapter")
    if seen.get("mapped", 1) < 0.8:
        out.append(f"only {seen['mapped']:.0%} of the reads belong to the genome of the sample")
    sample = seen.get("sample", {})
    if sample.get("sort", "").endswith("copies") and sample["wrong"] <= DIFFER:
        if sample["left"] > 0.05 * seen["errors"]:
            out.append(f"{sample['left']:.0f} of {seen['errors']} errors in a million bases may be differences between {sample['sort']} of the genome")
        if seen.get("kept", 1) < 0.4:
            out.append(f"only {seen['kept']:.0%} of the genome is read often enough to tell copies from errors")
        seen = seen | dict(differ=0, mixed=0)
    if seen.get("differ", 0) > DIFFER:
        out.append(f"the sample differs from its genome {seen['differ']:.0f} times in a million bases")
    if seen.get("mixed", 0) > MIXED:
        out.append(f"a second strain shows at {seen['mixed']:.0f} places in a million")
    if seen.get("thin", 0) > 0.6:
        out.append(f"{seen['thin']:.0%} of the genome is hardly covered")
    if not sealed and seen.get("damage", 0) >= 0.5:
        out.append(f"{seen['damage']:.0%} of the confident errors are damage of the DNA")
    if not sealed and seen.get("broken"):
        out.append(f"the machine failed in cycles {seen['broken'][:4]}")
    return out


def one(row, profile):
    try:
        return get(row, profile)
    except (OSError, subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        return dict(failed=str(error)[-200:])


def gather(profile, wanted, part="open", which=None, jobs=4, group=None):
    """Runs of one part in the order of the draw until enough are of use, or enough of one kind."""
    rows, use = [r for r in book()[profile]["runs"] if r["part"] == part and r.get("group") == group], 0
    jobs = 1 if profile in PORES or GROUPS.get(group, (0, 0))[1] > LARGE else jobs   # large genomes need much memory
    with ProcessPoolExecutor(jobs) as pool:
        for i in range(0, len(rows), jobs):
            if use >= wanted:
                break
            some = rows[i:i + jobs]
            for row, seen in zip(some, pool.map(one, some, [profile] * len(some))):
                if "failed" in seen:
                    print(row["run"], "FAILED", seen["failed"], flush=True)
                    continue
                why = refuse(profile, seen, part == "sealed")
                row["seen"], row["why"], row["kind"] = seen, why, kind(profile, seen.get("values", {}))
                use += not why and which in (None, row["kind"])
                print(row["run"], row["species"], row["kind"], "; ".join(why) or "of use", {k: v for k, v in seen.items() if k in ("mapped", "thin", "differ", "mixed", "errors", "sure", "damage", "broken", "adapter", "full", "cut", "tail", "sample", "kept")}, flush=True)
            fresh = book()[profile]
            found = {r["run"]: r for r in rows}
            fresh["runs"] = [found.get(r["run"], r) for r in fresh["runs"]]
            save(profile, fresh)
    print(profile, part, "of use", use)


def main():
    HOME.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "scan":
        scan()
    if sys.argv[1] == "draw":
        profile = sys.argv[2]
        if profile in book():
            raise SystemExit("Already drawn. Drawing again until the runs look good would not be random")
        seen = set((HOME / "seen.txt").read_text().split()) if (HOME / "seen.txt").exists() else set()
        entry = draw(profile, used(), seen)
        save(profile, entry)
        print(profile, entry["studies"], "studies fit,", Counter(r["part"] for r in entry["runs"]), entry["refused"])
    if sys.argv[1] == "more":
        entry = book()[sys.argv[2]]
        if "more" in entry:
            raise SystemExit("Already drawn")
        entry = draw_more(sys.argv[2], entry)
        save(sys.argv[2], entry)
        for r in entry["runs"]:
            print(r["run"], r["species"], r["part"], len(r["genomes"]) if "genomes" in r else r["genome"], r["size"])
    if sys.argv[1] == "told":
        entry = book()[sys.argv[2]]
        if "told" in entry and sys.argv[3:] != ["again"]:
            raise SystemExit("Already drawn")
        entry = draw_told(sys.argv[2], entry)
        save(sys.argv[2], entry)
        print(entry["told_studies"], "studies,", entry["told_refused"])
        for r in entry["runs"]:
            if "lab" in r:
                print(r["run"], r["species"], r["part"], len(r["genomes"]) if "genomes" in r else r["genome"], r["size"], r["lab"], sep=" | ")
    if sys.argv[1] == "wide":
        entry = book().get(sys.argv[2], dict(seed=SEED, runs=[]))
        if "wide" in entry:
            raise SystemExit("Already drawn")
        entry = draw_wide(sys.argv[2], entry, [g for g in GROUPS if g != "bacteria" or not entry["runs"]])
        save(sys.argv[2], entry)
        for r in entry["runs"]:
            if "group" in r:
                print(r["group"], r["run"], r["species"], r["part"], r["genome"], r["size"], sep=" | ")
    if sys.argv[1] == "list":
        rows = listed()
        FILE.with_name("nanopore-runs.json").write_text("[\n" + ",\n".join(json.dumps(r, ensure_ascii=False) for r in rows) + "\n]\n")
        print(len(rows), "studies,", dict(Counter(r["proof"] for r in rows)))
    if sys.argv[1] == "open":
        gather(sys.argv[2], int(sys.argv[3]), which=sys.argv[4] if sys.argv[4:] else None)
    if sys.argv[1] == "openwide":   # PROFILE NUMBER GROUP ...
        for group in sys.argv[4:]:
            gather(sys.argv[2], int(sys.argv[3]), group=group)
    if sys.argv[1] == "look":  # single runs of the open part, by hand
        profile, wanted = sys.argv[2], sys.argv[3:]
        rows = [r for r in book()[profile]["runs"] if r["run"] in wanted and r["part"] == "open"]
        with ThreadPoolExecutor(4) as pool:
            for row, seen in zip(rows, pool.map(lambda r: get(r, profile), rows)):
                print(row["run"], row["species"], json.dumps(seen), flush=True)


if __name__ == "__main__":
    main()
