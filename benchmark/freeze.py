"""The final test may be opened once, after everything that shapes its result is fixed.

python benchmark/freeze.py         tell whether the methods are frozen and what changed since
python benchmark/freeze.py write   freeze them: protocol, draws, code, tools and models, all committed
"""

import hashlib
import json
import sys

from provenance import HERE, code, git, sha

FILE = HERE / "records/freeze.json"
MODELS = HERE.parent / "data/models"
DOCUMENTS = "reports/PROTOCOL.md", "records/manifest.json", "records/models.json"


def now():
    """Everything that shapes a result. What sealed runs hold is written into the draw when they are opened, so only the draw itself counts."""
    book = json.loads((HERE / "records/gathered.json").read_text())
    drawn = {p: [r if r["part"] == "open" else {k: v for k, v in r.items() if k not in ("seen", "why", "kind")} for r in x["runs"]] for p, x in book.items()}
    return dict(documents={n: sha(HERE / n) for n in DOCUMENTS}, drawn=hashlib.sha256(json.dumps(drawn, sort_keys=True).encode()).hexdigest(),
                code=code(sorted(p.name for p in HERE.glob("*.py"))), tools=sha(HERE.parent / "pixi.lock"), simulator=sha(HERE.parent / "target/release/mimik"),
                models={p.name: sha(p) for p in sorted(MODELS.glob("*.mimik"))})


def changes():
    """What differs from the frozen state, or None if nothing was ever frozen."""
    if not FILE.exists():
        return None
    then, today = json.loads(FILE.read_text())["state"], now()
    return [k for k in today if then.get(k) != today[k]]


def frozen():
    """Refuses any step of the final test before the methods are frozen, or once they changed."""
    found = changes()
    if found is None:
        raise SystemExit("The final test is sealed. Its methods are not frozen yet, see benchmark/reports/PROTOCOL.md")
    if found:
        raise SystemExit(f"The final test is sealed. Changed since the methods were frozen: {', '.join(found)}")


def write():
    if FILE.exists():
        raise SystemExit("Already frozen. A second freeze would allow a second look")
    if git("status", "--porcelain"):
        raise SystemExit("Commit everything first, so that the frozen state can be found again")
    FILE.write_text(json.dumps(dict(commit=git("rev-parse", "HEAD"), state=now()), indent=1) + "\n")
    print("Frozen. Commit benchmark/records/freeze.json")


if __name__ == "__main__":
    if sys.argv[1:] == ["write"]:
        write()
    else:
        found = changes()
        print("Not frozen" if found is None else f"Frozen, but changed: {', '.join(found)}" if found else "Frozen and unchanged")
