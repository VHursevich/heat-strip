"""Finite-volume conduction in layers of equal width and unit cross-section."""

import itertools
from dataclasses import dataclass
from math import fsum, isfinite


@dataclass(frozen=True)
class Layer:
    conductivity: float
    capacity: float
    temperature: float
    power: float = 0


class Tridiagonal:
    """Save elimination factors once for a fixed time step and mesh."""

    def __init__(self, a, b, c):
        self.lower = [0.0]
        self.diagonal = [b[0]]
        self.upper = c
        for i in range(1, len(a)):
            factor = a[i] / self.diagonal[-1]
            self.lower.append(factor)
            self.diagonal.append(b[i] - factor * c[i - 1])

    def solve(self, rhs):
        x = list(rhs)
        for i in range(1, len(x)):
            x[i] -= self.lower[i] * x[i - 1]
        x[-1] /= self.diagonal[-1]
        for i in range(len(x) - 2, -1, -1):
            x[i] = (x[i] - self.upper[i] * x[i + 1]) / self.diagonal[i]
        return tuple(x)


class Strip:
    def __init__(self, layers, dx, dt, *, left=None, right=None, theta=0.5):
        self.layers = tuple(layers)
        if not self.layers or min(dx, dt) <= 0 or not all(map(isfinite, (dx, dt))):
            raise ValueError("use positive cell size and time step")
        if theta not in (0, 0.5, 1):
            raise ValueError("theta must be 0, 0.5 or 1")
        for p in self.layers:
            if min(p.conductivity, p.capacity) <= 0 or not all(
                map(isfinite, (p.conductivity, p.capacity, p.temperature, p.power))
            ):
                raise ValueError("invalid layer")
        self.dx, self.dt, self.theta = dx, dt, theta
        self.left, self.right = left, right
        for boundary in (left, right):
            if boundary is not None and not isfinite(boundary):
                raise ValueError("invalid boundary")
        # A face between two centers sees half of each cell in series.
        k = [p.conductivity for p in self.layers]
        faces = [0 if left is None else 2 * k[0]]
        faces.extend(2 / (1 / a + 1 / b) for a, b in itertools.pairwise(k))
        faces.append(0 if right is None else 2 * k[-1])
        self.weights = []
        for i, p in enumerate(self.layers):
            scale = dt / (dx * dx * p.capacity)
            low, high = scale * faces[i], scale * faces[i + 1]
            if theta == 0 and low + high > 1:
                raise ValueError(f"explicit step unstable at cell {i}")
            source = dt * p.power / p.capacity
            if i == 0 and left is not None:
                source += left * low
            if i == len(k) - 1 and right is not None:
                source += right * high
            self.weights.append((low, high, source))
        self.factor = Tridiagonal(
            [-theta * a for a, b, _ in self.weights],
            [1 + theta * (a + b) for a, b, _ in self.weights],
            [-theta * b for a, b, _ in self.weights],
        )

    def heat(self, temperature):
        return self.dx * fsum(
            p.capacity * t for p, t in zip(self.layers, temperature, strict=True)
        )

    def advance(self, temperature):
        if len(temperature) != len(self.layers):
            raise ValueError("temperature must have one value per cell")
        rhs = []
        for i, (a, b, source) in enumerate(self.weights):
            change = -(a + b) * temperature[i]
            if i:
                change += a * temperature[i - 1]
            if i + 1 < len(temperature):
                change += b * temperature[i + 1]
            rhs.append(temperature[i] + (1 - self.theta) * change + source)
        return self.factor.solve(rhs)

    def simulate(self, steps):
        if not isinstance(steps, int) or steps < 0:
            raise ValueError("steps must be nonnegative")
        t = tuple(p.temperature for p in self.layers)
        yield t
        for _ in range(steps):
            t = self.advance(t)
            yield t

    def equilibrium(self):
        """Temperature at cell centers under steady conduction without sources."""
        if self.left is None or self.right is None or any(p.power for p in self.layers):
            raise ValueError("need two fixed boundaries and no internal sources")
        resistance = [self.dx / p.conductivity for p in self.layers]
        flux = (self.left - self.right) / fsum(resistance)
        edge = self.left
        result = []
        for r in resistance:
            result.append(edge - flux * r / 2)
            edge -= flux * r
        return tuple(result)
