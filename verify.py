"""Arb enclosures for the two continuum comparisons and finite hopping examples."""

from flint import arb, ctx
from pathlib import Path
import json, re
from math import factorial

ctx.prec = 512
P = arb.pi()
C = arb(63) / 20
CASES = ("endpoint", "trial", "8", "16", "32", "64", "128", "256")


def moments(p, n):
    x = P * p
    s = 1 if p == 1 else -1
    a = arb(2) * s / x
    yield a
    for k in range(2, 2 * n + 1, 2):
        a = 2 * s / (x * 2**k) - k * (k - 1) * a / (x * x)
        yield a


def continuum(endpoint):
    N = 18
    c = P if endpoint else C
    b = 0 if endpoint else arb(1) / 40
    if not endpoint and not ((1 + 9 * b * b) * P**2 < c * c * (1 + b * b)):
        raise ValueError("energy constraint")
    a = [
        (-1) ** j * (u + b * v) / factorial(2 * j)
        for j, (u, v) in enumerate(zip(moments(1, N), moments(3, N)))
    ]
    value = sum(co * c ** (2 * j) for j, co in enumerate(a))
    integral = sum(
        x * y * 2 * c ** (2 * (i + j) + 3) / ((2 * (i + j) + 1) * (2 * (i + j) + 3))
        for i, x in enumerate(a)
        for j, y in enumerate(a)
    )
    tail = 2 * (c / 2) ** (2 * N + 2) / factorial(2 * N + 2)
    value += arb(0, tail.upper())
    integral += arb(0, (5 * tail * c**3).upper())
    return 2 * c * value * value / integral


def finite(r):
    a = C / r
    d = [
        (P * j / r).cos() + (3 * P * j / r).cos() / 40
        for j in range(1 - r // 2, r // 2)
    ]
    coeff = [2 * r * sum(x * y for x, y in zip(d, d[m:])) for m in range(r + 2)]
    adjustment = coeff[1] / a.cos() - coeff[0]
    if not adjustment > 0:
        raise ValueError("positive correction")
    coeff[0] += adjustment
    v = [
        (coeff[j - 1] + coeff[j + 1] - 2 * a.cos() * coeff[j]) / j
        for j in range(1, r + 1)
    ]
    height = sum(x * (j * a).sin() for j, x in enumerate(v, 1))
    if not height > 0:
        raise ValueError("orientation")
    curv = sum(j * j * x * (j * a).sin() for j, x in enumerate(v, 1))
    return curv / height / r**2, (sum(x * x for x in v) / 2).sqrt() / height


def rows():
    return {
        key: [continuum(key == "endpoint")]
        if key in CASES[:2]
        else list(finite(int(key)))
        for key in CASES
    }


def verify(data):
    if type(data) is not dict or set(data) != set(CASES):
        raise ValueError("keys")
    exact = rows()
    count = 0
    for k, values in exact.items():
        vals = data[k]
        if type(vals) is not list or len(vals) != len(values):
            raise ValueError("row")
        for value, pair in zip(values, vals):
            if (
                type(pair) is not list
                or len(pair) != 2
                or any(
                    type(q) is not str or not re.fullmatch("0[.][0-9]{12}", q)
                    for q in pair
                )
            ):
                raise ValueError("endpoints")
            a, b = map(arb, pair)
            if not (0 < a < value < b < 1 and b - a < arb("1e-10")):
                raise ValueError("enclosure or width")
            count += 1
    if not (
        arb("0.2051")
        < exact["endpoint"][0]
        < arb("0.2052")
        < arb("0.206")
        < exact["trial"][0]
        < arb("0.207")
    ):
        raise ValueError("gap")
    return count


if __name__ == "__main__":
    data = json.loads(Path("values.json").read_text())
    print("Certified scalar intervals", verify(data))
    for k in CASES:
        print(k, *data[k])
