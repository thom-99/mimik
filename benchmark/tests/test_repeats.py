"""Checks of repeats.py on made-up places."""
import unittest

import numpy as np

import repeats
from repeats import FAR


class Repeats(unittest.TestCase):
    def test_places_habit_and_table(self):
        find = lambda s: repeats.places(s).tolist()
        assert find("GGCACACACACATT") == [[2, 12]]
        assert find("CACACACAGGTGTGTGTGT") == [[9, 19]]
        assert find("CACACACACTCTCTCTCTC") == [[0, 9], [8, 19]]
        assert find("A" * 40) == find("N" * 40) == find("") == [] and repeats.places("").shape == (0, 2)
        # Half the places differ from the reference, some in one copy only. The habit of the machine is found all the same.
        rng, found = np.random.default_rng(1), {}
        for i in range(600):
            size = (10, 24)[i % 2]
            slip = rng.choice([0, -2, 2], 20, p=[(0.98, 0.01, 0.01), (0.8, 0.15, 0.05)][i % 2])
            true = [np.zeros(20, int), np.full(20, 4 * (i % 2)), np.where(rng.random(20) < 0.5, 0, 4 * (i % 2))][i % 3]
            found[0, "a", i] = size, true + slip
        h, reads = repeats.habit(found)
        assert abs(1 - h[0, FAR] - 0.02) < 0.01 and reads.sum() == 12000
        near = h[[3, 4]] * reads[[3, 4], None]
        near = near.sum(0) / near.sum()
        assert abs(near[FAR - 2] - 0.15) < 0.03 and abs(near[FAR + 2] - 0.05) < 0.02
        # A model that does part of it by itself gets the rest, and never less than nothing.
        real, made = np.zeros((6, 2 * FAR + 2)), np.zeros((6, 2 * FAR + 2))
        real[:, [FAR - 2, FAR, FAR + 2]], made[:, [FAR - 2, FAR, FAR + 2]] = (0.2, 0.75, 0.05), (0.05, 0.85, 0.1)
        rows = np.reshape(repeats.table(real, made), (6, 17))
        assert np.allclose(rows.sum(1), 1) and np.allclose(rows[:, 7:10], (0.15, 0.85, 0))


if __name__ == "__main__":
    unittest.main()
