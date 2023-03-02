from math import isfinite


def evolve(values, ratio, steps):
    a = tuple(values)
    if len(a) < 3 or not all(map(isfinite, a)):
        raise ValueError("invalid initial strip")
    if not 0 <= ratio <= 0.5 or type(steps) is not int or steps < 0:
        raise ValueError("invalid step parameters")
    yield a
    for _ in range(steps):
        interior = [v + ratio * (u - 2 * v + w) for u, v, w in zip(a, a[1:], a[2:])]
        a = (a[0], *interior, a[-1])
        yield a
