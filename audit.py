"""Adversarial probes and residual checks against a different propagator."""

import json
from pathlib import Path
from random import Random
from copy import deepcopy
from check import Q, verify, test, parse
from regular import ctx, R, response


def ar(q):
    return R(q.numerator) / q.denominator


def main():
    data = json.loads(Path(__file__).with_name("five.json").read_text())
    assert verify(data) == 5
    flipped = deepcopy(data)
    flipped["models"].reverse()
    assert verify(flipped) == 5
    bad = []
    for i in range(7):
        c = deepcopy(data)
        c["probes"].insert(i, c["probes"][min(i, 5)])
        bad.append(c)
    for row in [
        ["1", "1"],
        ["0.1", "1"],
        ["0.23", "-1"],
        ["0.94", "2"],
        ["0.998", "0.01"],
        [0.998, "0.04"],
        ["1/0", "2"],
    ]:
        c = deepcopy(data)
        c["probes"][0] = row
        bad.append(c)
    for col, t in enumerate(["0", "1", "0", "-1"]):
        c = deepcopy(data)
        c["models"][0][col] = t
        bad.append(c)
    for extra in [
        {"models": [data["models"][0]] * 2},
        {"probes": []},
        {"order": True},
        {"order": 2},
        {"expected": 6},
    ]:
        bad.append(dict(data, **extra))
    for c in bad:
        try:
            verify(c)
        except (ValueError, ZeroDivisionError):
            continue
        raise RuntimeError(c)
    print("rejected", len(bad), "invalid or insufficient examples")
    ctx.prec = 200
    rng = Random(5565)
    trials = 0
    cases = [
        (parse(p, 4), *parse(r, 2)) for p in data["models"] for r in data["probes"]
    ]
    for i in range(500):
        a, b = sorted(Q(x, 100) for x in rng.sample(range(10, 99), 2))
        h, depth2 = (Q(rng.randrange(5, 101), 100) for _ in range(2))
        k = Q(rng.randrange(1, 41), 100)
        u = b if i % 4 == 0 else a + (1 - a) * Q(rng.randrange(1, 100), 100)
        cases.append(((a, b, h, depth2), u, k))
    for p, u, k in cases:
        s, band = test(p, u, k, 20)
        f = response(ar(u), ar(k), list(map(ar, p)))[0]
        assert s * f > 0 and not (ar(band[0]) > f or ar(band[1]) < f)
        if trials < 12:
            z = 10**6 * (band[0] + band[1]) / 2
            n = round(z * 10)
            assert 10**7 * band[0] > n - 1 and 10**7 * band[1] < n + 1
            print("millionths", u, n / 10)
        trials += 1
    print("checked", trials, "residuals, including 125 deliberate u=b cases")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
