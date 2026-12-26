"""Sufficient certificate for six or more fundamental Love-wave crossings.
Exact rational endpoints, no third-party packages. See proof.md for completeness.
"""

from fractions import Fraction as Q
from math import isqrt
import json
import sys


def interval(x):
    return (x, x)


def plus(X, Y):
    return X[0] + Y[0], X[1] + Y[1]


def times(X, Y):
    w = [x * y for x in X for y in Y]
    return min(w), max(w)


def scale(X, t):
    return times(X, interval(t))


def trig(z, offset, n):
    # Series in z for cos(sqrt(z)) or sinc(sqrt(z)).
    s = t = Q(1)
    for j in range(1, n + 1):
        t *= -z / ((2 * j + offset) * (2 * j + offset - 1))
        s += t
    if 2 * abs(z) > (2 * n + 1 + offset) * (2 * n + 2 + offset):
        raise ValueError("increase series order")
    return s - abs(t), s + abs(t)


def test(model, u, k, n):
    a, b, h, depth2 = model
    if not (a < u < 1 and k > 0):
        raise ValueError("probe out of range")
    w, q = interval(Q(1)), interval(Q(0))
    for s, H in [(a, h), (b, depth2)]:
        z = (k * H) ** 2 * (u - s) / s
        if z >= 4:
            raise ValueError("unsupported phase length")
        C = trig(z, 0, n)
        D = scale(trig(z, 1, n), k * H)
        w, q = (
            plus(times(w, C), scale(times(q, D), -1 / s)),
            plus(times(q, C), scale(times(w, D), u - s)),
        )
        if w[0] <= 0:
            raise ValueError("positive solution not established")
    unit = 10**n
    root = isqrt((1 - u).numerator * unit**2 // (1 - u).denominator)
    F = plus(q, times(w, (Q(-root - 1, unit), Q(-root, unit))))
    if F[0] > 0:
        return 1, F
    if F[1] < 0:
        return -1, F
    raise ValueError("sign unresolved")


def parse(row, n):
    if type(row) is not list or len(row) != n or not all(type(s) is str for s in row):
        raise ValueError("expected a row of rational strings")
    return tuple(map(Q, row))


def verify(data, verbose=False):
    if type(data) is not dict or not {"models", "probes"} <= set(data) <= {
        "models",
        "probes",
        "order",
    }:
        raise ValueError("expected models, probes and optional order")
    n = data.get("order", 20)
    if type(n) is not int or n < 2:
        raise ValueError("invalid series order")
    A, B = map(lambda row: parse(row, 4), data["models"])
    for a, b, h, depth2 in (A, B):
        if not (0 < a < b < 1 and h > 0 and depth2 > 0):
            raise ValueError("invalid layer")
    if type(data["probes"]) is not list or len(data["probes"]) < 2:
        raise ValueError("need at least two probes")
    last = 0
    prev = Q(1)
    for row in data["probes"]:
        u, k = parse(row, 2)
        s, F = test(A, u, k, n)
        t, G = test(B, u, k, n)
        if u >= prev or s == t or s == last:
            raise ValueError("need decreasing u and alternating separation")
        if verbose:
            print("probe", u, k, "signs", s, t)
        last = s
        prev = u
    return len(data["probes"]) - 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("python check.py witness.json")
    with open(sys.argv[1]) as inp:
        count = verify(json.load(inp), True)
    print("at least", count, "distinct common frequencies")
    if count >= 6:
        print("CERTIFIED SIX")
    else:
        print("BELOW SIX")
        sys.exit(1)
