"""Write what records/models.json says into the released models. Their tables stay as they are, byte for byte.

python benchmark/label.py [FOLDER]
"""

import gzip
import json
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def label(text, about):
    """Put the description before the tables and replace an older one. What training recorded about itself stays."""
    head, tables = re.match(r'(\{"format":\d+,"mimik":"[^"]*",)(?:"about":\{[^{}]*\},)?((?:"made":\{[^{}]*\},)?(?:"runs":\[[^"]*\],)?"profile":\{.*)', text, re.S).groups()
    return head + '"about":' + json.dumps(about, ensure_ascii=False) + "," + tables


def know(text, runs):
    """Put the characters of the training runs (character.py) before the tables, for --vary-run. Empty takes them away."""
    head, tables = re.match(r'(\{"format":.*?)(?:"runs":\[[^"]*\],)?("profile":\{.*)', text, re.S).groups()
    return head + (f'"runs":{json.dumps(runs, separators=(",", ":"))},' if runs else "") + tables


def store(path, new):
    temp = path.with_suffix(".partial")
    temp.write_bytes(gzip.compress(new.encode(), 6, mtime=0))
    os.replace(temp, path)


def main():
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data/models"
    for name, about in json.loads((HERE / "records/models.json").read_text()).items():
        path = folder / f"{name}.mimik"
        if not path.exists():
            print(f"{name}: missing")
            continue
        old = gzip.decompress(path.read_bytes()).decode()
        new = label(old, about)
        assert json.loads(new)["profile"] == json.loads(old)["profile"]
        store(path, new)
        print(f"{name}: labelled")


if __name__ == "__main__":
    main()
