import unittest

from copies import stored


class Copies(unittest.TestCase):
    def test_share_is_replaced_and_nothing_else(self):
        plain = '{"format":21,"profile":{"net":[1,2]}}'
        some = stored(plain, 0.15)
        self.assertEqual(some, '{"format":21,"profile":{"net":[1,2],"copies":0.15}}')
        self.assertEqual((stored(some, 0.2), stored(some, 0)), (some.replace("0.15", "0.2"), plain))


if __name__ == "__main__":
    unittest.main()
