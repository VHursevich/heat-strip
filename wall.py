"""Run a two-layer heating experiment. Times are seconds, distances are metres."""

import argparse
import csv
import sys
from math import isfinite
from pathlib import Path

from conduction import Layer, Strip


def experiment(n, dt, method, conductivity):
    if not 4 <= n <= 1000 or n % 2:
        raise ValueError("choose an even mesh size between 4 and 1000")
    # A 10 cm wall, initially at 15 degrees throughout. Raise the left
    # surface to 75 degrees while holding the far surface at 15.
    first = Layer(1.0, 1.8e6, 15)
    second = Layer(conductivity, 1.2e6, 15)
    theta = {"explicit": 0, "backward": 1, "cn": 0.5}[method]
    return Strip(
        [first] * (n // 2) + [second] * (n // 2),
        0.1 / n,
        dt,
        left=75,
        right=15,
        theta=theta,
    )


def graphic(strip, rows):
    """Temperature profiles at selected times with the exact steady solution."""

    def path(t, attributes):
        values = [strip.left, *t, strip.right]
        n = len(t)
        x = [0, *[(i + 0.5) / n for i in range(n)], 1]
        coords = " ".join(
            f"{56 + 640 * u:.2f},{320 - 4.5 * (v - 15):.2f}" for u, v in zip(x, values)
        )
        return (
            f'<polyline points="{coords}" fill="none" stroke-width="2.4" {attributes}/>'
        )

    yield '<svg xmlns="http://www.w3.org/2000/svg" width="800" height="384" viewBox="0 0 800 384" font-family="sans-serif" font-size="13" fill="#242a2c">'
    yield '<rect width="800" height="384" fill="white"/><rect x="376" y="50" width="320" height="270" fill="#f3f1e9"/>'
    yield '<text x="54" y="26">°C</text><text x="182" y="26">Layer 1</text><text x="495" y="26">Layer 2</text>'
    for degree in range(15, 76, 15):
        y = 320 - 4.5 * (degree - 15)
        yield f'<path d="M56 {y}h640" stroke="#dededc"/><text x="22" y="{y + 4}">{degree}</text>'
    for i in range(0, 11, 2):
        yield f'<text x="{56 + i * 64}" y="342" text-anchor="middle">{i}</text>'
    yield '<text x="376" y="370" text-anchor="middle">Depth (cm)</text>'
    for i, ((step, t), color) in enumerate(
        zip(rows, ["#225879", "#3f8586", "#ae6721", "#bd3419"])
    ):
        yield path(t, f'stroke="{color}"')
        yield f'<text x="705" y="{65 + 25 * i}" fill="{color}">{step * strip.dt / 60:.4g} min</text>'
    yield path(strip.equilibrium(), 'stroke="#191919" stroke-dasharray="4 4"')
    yield '<text x="705" y="166">Steady</text></svg>'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=80)
    p.add_argument("--dt", type=float, default=15)
    p.add_argument("--steps", type=int, default=960)
    p.add_argument("--conductivity", type=float, default=0.12)
    p.add_argument(
        "--method", choices=["explicit", "backward", "cn"], default="backward"
    )
    p.add_argument("--svg", type=Path, help="write selected profiles instead of CSV")
    a = p.parse_args()
    try:
        if not 4 <= a.steps <= 100000 or not isfinite(a.dt):
            raise ValueError("invalid steps or dt")
        strip = experiment(a.cells, a.dt, a.method, a.conductivity)
        if a.svg:
            chosen = {1, max(2, a.steps // 24), max(3, a.steps // 2), a.steps}
            rows = [
                (i, t) for i, t in enumerate(strip.simulate(a.steps)) if i in chosen
            ]
            a.svg.write_text("\n".join(graphic(strip, rows)) + "\n", encoding="utf-8")
        else:
            writer = csv.writer(sys.stdout)
            writer.writerow(
                ["time_s", *[f"{(i + 0.5) * strip.dx:.7g}m" for i in range(a.cells)]]
            )
            for i, t in enumerate(strip.simulate(a.steps)):
                writer.writerow([i * strip.dt, *t])
    except ValueError as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
