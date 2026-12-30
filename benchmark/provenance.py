"""Where a result comes from. A saved result is used again only while everything it was made from is the same. Nothing old is
overwritten: it is set aside under a name with the time."""

import fcntl
import functools
import hashlib
import json
import os
import shutil
import subprocess
import time
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).parent
# The code that turns reads into numbers. Any change here makes saved numbers outdated.
NOTE = "done.json"      # in every folder that `make` finished
MEASURES = ("metrics.py", "context.py", "development.py", "downstream.py", "workload.py")


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def code(names=MEASURES):
    return hashlib.sha256("".join(sha(HERE / n) for n in names).encode()).hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True).stdout.strip()


def state(names):
    """What a result depends on besides its inputs: our own code, and the versions of all other tools."""
    return dict(measures=code(names), tools=sha(HERE.parent / "pixi.lock"))


def stamp(folder, inputs, names=MEASURES):
    """Writes down what the result in a folder was made from."""
    more = dict(commit=git("describe", "--always", "--dirty"), time=time.strftime("%Y-%m-%d %H:%M"))
    (Path(folder) / "made.json").write_text(json.dumps(dict(inputs=inputs, **state(names), **more), indent=1))


def current(folder, inputs, done="metrics.json", names=MEASURES):
    """Whether a folder holds a finished result of exactly these inputs. Any other finished result is set aside."""
    folder = Path(folder)
    if not (folder / done).exists():
        return False
    made = folder / "made.json"
    then = json.loads(made.read_text()) if made.exists() else {}
    now = dict(inputs=json.loads(json.dumps(inputs)), **state(names))
    changed = [k for k in now if then.get(k) != now[k]] if then else ["origin, which nobody recorded"]
    if changed:
        aside(folder, "changed " + ", ".join(changed))
    return not changed


def numbers(folder):
    """Makes room for a new result of the same name. The old numbers and their origin move to `earlier`, its reads can be
    written again and go."""
    folder = Path(folder)
    if not folder.exists():
        return
    small = [p for p in folder.iterdir() if p.name in ("metrics.json", "made.json", "cost.json", "bwa.json", "resources.jsonl")]
    if small:
        when = time.strftime("%Y%m%d-%H%M%S", time.localtime(max(p.stat().st_mtime for p in small)))
        old = folder.parent / "earlier" / f"{folder.name}@{when}"
        old.mkdir(parents=True, exist_ok=True)
        for p in small:
            shutil.copy2(p, old / p.name)
    shutil.rmtree(folder)


@contextmanager
def alone(path):
    """One process at a time works on a path, others wait. The lock goes with the process, however that ends."""
    locks = Path(path).parent / ".locks"
    locks.mkdir(parents=True, exist_ok=True)
    with (locks / Path(path).name).open("w") as gate:
        fcntl.flock(gate, fcntl.LOCK_EX)
        yield


@functools.cache
def version(tool):
    return subprocess.run([tool, "--version"], capture_output=True, text=True, check=True).stdout.split("\n")[0]


def doubt(folder, inputs):
    """What speaks against using a folder again, or None."""
    note = Path(folder) / NOTE
    if not note.exists():
        return "origin, which nobody recorded"
    then = json.loads(note.read_text())
    if changed := sorted(k for k in {*inputs, *then["inputs"]} if inputs.get(k) != then["inputs"].get(k)):
        return "changed " + ", ".join(changed)
    output = Path(folder) / then["output"]
    return None if output.exists() and sha(output) == then["sha256"] else f"{then['output']} is damaged"


def make(folder, inputs, build):
    """Has `build` fill a folder, unless it already holds an undamaged result of the same inputs. `build` gets a new folder beside it
    and names its main file in what it returns. Only a finished folder takes the name, with a note of its origin. Whatever had the
    name is set aside then and not before."""
    folder, inputs = Path(folder), json.loads(json.dumps(inputs))
    with alone(folder):
        why = doubt(folder, inputs) if folder.exists() else "missing"
        if not why:
            return False
        new = folder.with_name(f".{folder.name}.new")
        if new.exists():        # of a process that was cut off
            shutil.rmtree(new)
        new.mkdir(parents=True)
        more = build(new)
        note = dict(schema=1, inputs=inputs, sha256=sha(new / more["output"]), commit=git("describe", "--always", "--dirty"), time=time.strftime("%Y-%m-%d %H:%M"))
        (new / NOTE).write_text(json.dumps({**note, **more}, indent=1))
        aside(folder, why)
        new.rename(folder)
        return True


def replace(path, write):
    """Writes a file under another name first, so that nobody ever finds half of it."""
    path = Path(path)
    part = path.with_name(f".{os.getpid()}-{path.name}")
    write(part)
    part.replace(path)


def aside(path, why):
    """Renames a file or folder, so that a new one can take its place and the old one stays readable."""
    path = Path(path)
    if not path.exists():
        return None
    name = f"{path.name}@{time.strftime('%Y%m%d-%H%M%S')}"
    target = next(p for i in range(1000) if not (p := path.with_name(name + (f"-{i}" if i else ""))).exists())
    path.rename(target)
    print(f"{path} is now {target.name} ({why})", flush=True)
    return target
