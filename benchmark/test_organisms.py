"""Rules of the test on kinds of organisms. python -m unittest test_organisms"""

import unittest
from unittest import mock

import numpy as np

import organisms


class Organisms(unittest.TestCase):
    def test_no_model_is_judged_on_a_kind_that_it_learned_from(self):
        run = lambda i, kind, **more: dict(run=f"R{i}", part="open", kind=kind, why=[], seen=dict(cycles=151), **more)
        book = {"sequel2-hifi": dict(runs=[run(i, "whole scale") for i in range(4)] + [run(9, "whole scale", group="fungi")]), "novaseq-6000": dict(runs=[run(1, "older", group="fungi"), run(2, "older", group="bacteria")])}
        with mock.patch.object(organisms.gather, "book", return_value=book):
            self.assertEqual(organisms.groups("sequel2-hifi"), {"fungi": ["R9"], "bacteria": ["R0", "R1"]})
            learn = {r["run"] for r in organisms.many.parts("sequel2-hifi", "whole scale")[0]}
            self.assertFalse(learn & {"R0", "R1", "R9"})
        for profile, group, want in (("sequel2-hifi", "fungi", "varied-fungi-"), ("sequel2-hifi", "bacteria", "varied-none-"), ("novaseq-6000", "bacteria", "varied-bacteria-")):
            found = organisms.models(profile, group)
            self.assertTrue(any(x.startswith(want) for x in found) and sum(x.startswith("varied") for x in found) == organisms.TESTS[profile][-1])
            self.assertFalse(any(x.startswith("bacteria-") for x in found))
        self.assertEqual(sum(x.startswith("bacteria-") for x in organisms.models("novaseq-6000", "fungi")), 2)

    def test_the_interval_of_the_mean_grows_with_the_spread(self):
        # The leave-one-out interval of a plain mean is that of Student.
        x = np.array([0.1, -0.2, 0.3, 0.0, 0.4])
        middle, low, high = organisms.interval(x)
        self.assertAlmostEqual(middle, x.mean())
        self.assertAlmostEqual(high - middle, organisms.many.student.ppf(0.95, 4) * x.std(ddof=1) / 5 ** 0.5)
        self.assertAlmostEqual(high - middle, middle - low)


if __name__ == "__main__":
    unittest.main()
