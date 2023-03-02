from rod import evolve
import unittest


class Heat(unittest.TestCase):
    def test_equilibrium(self):
        self.assertEqual(list(evolve(range(7), 0.4, 20))[-1], tuple(range(7)))

    def test_diffusion(self):
        self.assertEqual(
            list(evolve([0, 0, 1, 0, 0], 0.25, 1))[-1], (0, 0.25, 0.5, 0.25, 0)
        )

    def test_unstable(self):
        with self.assertRaises(ValueError):
            list(evolve([1, 0, 1], 0.51, 3))
