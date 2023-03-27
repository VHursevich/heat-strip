import itertools
import math
import unittest
from xml.etree import ElementTree

from conduction import Layer, Strip
from wall import experiment, graphic


class Conduction(unittest.TestCase):
    def test_exact_thermal_resistances(self):
        wall = experiment(20, 300, "cn", 0.08)
        steady = wall.equilibrium()
        for a, b in zip(steady, wall.advance(steady)):
            self.assertAlmostEqual(a, b, places=10)
        self.assertAlmostEqual(
            (steady[-2] - steady[-1]) / (steady[0] - steady[1]), 12.5
        )

    def test_conservation_with_unequal_capacities(self):
        for theta in (0, 0.5, 1):
            strip = Strip(
                [Layer(1, 1, 1), Layer(0.4, 2, 20), Layer(1, 30, -12)],
                1,
                0.2,
                theta=theta,
            )
            for t in strip.simulate(100):
                self.assertAlmostEqual(strip.heat(t), -319)

    def test_power_integral(self):
        strip = Strip([Layer(2, 5, 0, 9), Layer(0.2, 1, 5, 3)], 0.4, 1)
        for step, t in enumerate(strip.simulate(12)):
            self.assertAlmostEqual(strip.heat(t), 0.4 * (5 + step * 12))

    def test_sine_mode_order(self):
        # Insist on second-order spatial convergence against a continuous
        # solution. Scale dt with dx² so temporal errors are smaller.
        errors = []
        for n in (10, 20, 40):
            values = [math.sin(math.pi * (i + 0.5) / n) for i in range(n)]
            strip = Strip(
                [Layer(1, 1, v) for v in values], 1 / n, 0.25 / n**2, left=0, right=0
            )
            end = list(strip.simulate(4 * n * n // 10))[-1]
            errors.append(
                max(
                    abs(v * math.exp(-(math.pi**2) * 0.1) - z)
                    for v, z in zip(values, end)
                )
            )
        for a, b in itertools.pairwise(errors):
            self.assertGreater(a / b, 3.8)

    def test_end_cells_and_stability(self):
        with self.assertRaises(ValueError):
            Strip([Layer(1, 1, 0)] * 3, 1, 0.4, left=1, theta=0)
        single = Strip([Layer(2, 1, 3)], 1, 1, left=1, right=5)
        self.assertEqual(single.advance([3]), (3,))
        with self.assertRaises(ValueError):
            Strip([Layer(0, 1, 2)], 1, 1)
        with self.assertRaises(ValueError):
            Strip([Layer(1, 1, 2)], 1, 1).equilibrium()

    def test_profile(self):
        strip = experiment(16, 3, "backward", 0.1)
        svg = "".join(graphic(strip, enumerate(strip.simulate(3))))
        tree = ElementTree.fromstring(svg)
        self.assertEqual(len(tree.findall("{*}polyline")), 5)
