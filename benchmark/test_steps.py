"""Descriptions of the finished models."""
import json
import unittest


class Label(unittest.TestCase):
    def test_description_is_added_or_replaced_and_tables_stay(self):
        import label
        tables = '"profile":{"platform":"illumina","reads":3,"lift":[1.10,2e-3]}}'
        plain = '{"format":20,"mimik":"0.1.0",' + tables
        once = label.label(plain, {"instrument": "A"})
        self.assertEqual(once, '{"format":20,"mimik":"0.1.0","about":{"instrument": "A"},' + tables)
        self.assertEqual(label.label(once, {"licence": "B"}), label.label(plain, {"licence": "B"}))
        # Newer models also hold what their training recorded.
        made = plain.replace('"profile"', '"made":{"seed":1,"lengths":[1,2,3]},"profile"', 1)
        self.assertEqual(label.label(label.label(made, {"instrument": "A"}), {"licence": "B"}), label.label(made, {"licence": "B"}))
        self.assertEqual(json.loads(label.label(made, {"licence": "B"}))["made"]["seed"], 1)


if __name__ == "__main__":
    unittest.main()
