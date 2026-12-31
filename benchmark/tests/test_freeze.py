import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import mock

import freeze


class Freeze(unittest.TestCase):
    def test_changes_after_the_freeze_are_found(self):
        with TemporaryDirectory() as tmp, mock.patch.object(freeze, "FILE", Path(tmp) / "freeze.json"):
            self.assertIsNone(freeze.changes())
            self.assertRaisesRegex(SystemExit, "not frozen", freeze.frozen)
            state = dict(protocol="a", models=dict(x="1"))
            with mock.patch.object(freeze, "now", lambda: state):
                freeze.FILE.write_text(json.dumps(dict(commit="c", state=state)))
                freeze.frozen()
            with mock.patch.object(freeze, "now", lambda: dict(state, models=dict(x="2"))):
                self.assertRaisesRegex(SystemExit, "models", freeze.frozen)


if __name__ == "__main__":
    unittest.main()
