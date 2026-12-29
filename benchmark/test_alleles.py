import unittest

import numpy as np

import alleles
import gather


def sample(shares, often, rate=0.005, depth=20, size=300_000, seed=1, errors=2e-4):
    rng = np.random.default_rng(seed)
    n = rng.poisson(depth, size)
    k = rng.binomial(n, errors)
    at = rng.random(size) < rate
    f = rng.choice(shares, size, p=often) * 49
    k[at] = rng.binomial(n[at], rng.beta(f[at], (49 - f)[at]))
    return n[n >= alleles.DEPTH], k[n >= alleles.DEPTH]


class Alleles(unittest.TestCase):
    def test_copies_and_strains_are_told_apart(self):
        for shares, often, sort in (([1 / 2], [1], "two copies"), ([1 / 3, 2 / 3], [2 / 3, 1 / 3], "three copies"), ([1 / 4, 3 / 4, 1 / 2], [.45, .15, .4], "four copies"),
                                    ([0.2], [1], "second strain of 20%"), ([0.3], [1], "second strain of 30%")):
            n, k = sample(shares, often)
            out = alleles.judge(n, k)
            self.assertEqual(out["sort"], sort)
            self.assertAlmostEqual(out["differ"], 1e6 * (k >= alleles.LEAST).mean(), delta=100)   # those that two reads show
            self.assertLess(out["wrong"], 300)

    def test_a_wrong_genome_is_no_second_copy(self):
        self.assertGreater(alleles.judge(*sample([0.99], [1]))["wrong"], 4000)

    def test_errors_alone_are_one_copy(self):
        self.assertEqual(alleles.judge(*sample([0.5], [1], rate=0))["sort"], "one copy")

    def test_differences_of_single_reads_are_estimated(self):
        # Without errors of the machine, as their chance alone is as large as what is measured here.
        for seed in (1, 2, 3):
            n, k = sample([1 / 3, 2 / 3], [2 / 3, 1 / 3], depth=14, size=2_000_000, seed=seed, errors=0)
            deep = n >= alleles.DEEP
            self.assertAlmostEqual(alleles.judge(n, k)["left"] / (1e6 * ((k[deep] == 1) / n[deep]).mean()), 1, delta=0.15)

    def test_places_in_doubt(self):
        seen, want = np.zeros((2, 7, 4), int), np.zeros(7, int)
        seen[:, :, 0] = 10
        seen[0, 1, 2] = 1                                   # one read: an error
        seen[0, 2, 2] = 2                                   # two reads: perhaps a copy
        seen[:, 3, 0] = 5                                   # too few reads
        gaps = np.array([0, 0, 0, 0, 5, 5, 2])              # of 20 reads
        runs = np.array([1, 1, 1, 1, 1, 6, 1])              # machines miscount long runs
        self.assertEqual(alleles.strict(seen, (np.full(7, 20), gaps), want, runs).tolist(), [False, False, True, True, True, False, False])

    def test_runs_of_one_letter(self):
        self.assertEqual(gather.stretches(np.array([0, 0, 0, 1, 2, 2])).tolist(), [3, 3, 3, 1, 2, 2])

    def test_only_a_clean_sample_of_several_copies_is_accepted(self):
        seen = dict(names="m64001", values={"40": .9, **{str(q): .005 for q in range(10, 30)}}, full=0.0, adapter=0.0, mapped=0.99, thin=0.1, differ=1071, mixed=5000, errors=125)
        copies = dict(sort="four copies", differ=2657.0, wrong=0.0, left=1.6)
        why = lambda **change: gather.refuse("sequel2-hifi", seen | dict(sample=copies | change))
        self.assertEqual(len(gather.refuse("sequel2-hifi", seen)), 2)
        self.assertEqual(why(), [])
        self.assertEqual(len(why(left=17.0)), 1)
        self.assertEqual(len(gather.refuse("sequel2-hifi", seen | dict(sample=copies, kept=0.07))), 1)
        self.assertEqual(len(why(wrong=4000.0)), 2)
        self.assertEqual(len(why(sort="second strain of 20%")), 2)


if __name__ == "__main__":
    unittest.main()
