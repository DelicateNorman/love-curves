"""Independent floating-point audit: propagate upward, integrate energy densities."""

from itertools import combinations
from pathlib import Path
import json
import mpmath as m

folder = Path(__file__).resolve().parent


def upwards(U, Q, s, u, k, x):
    t = k * x * m.sqrt((u - s) / s)
    C = m.cos(t)
    D = k * x * m.sinc(t)
    return m.re(U * C + Q * D / s), m.re(Q * C - U * (u - s) * D)


def derivatives(model, u, k):
    a, b, h, depth2 = model
    d = m.sqrt(1 - u)
    U, Q = m.mpf(1), d
    mass = 1 / (2 * k * d)
    bulk = []
    face = []
    for s, H, deep in [(b, depth2, 1), (a, h, b)]:
        # Shape derivative: move this interface downward.
        face.append((s - deep) * U**2 + (1 / deep - 1 / s) * Q**2)
        area = m.quad(lambda x: upwards(U, Q, s, u, k, x)[0] ** 2, [0, H])
        J = m.quad(lambda x: upwards(U, Q, s, u, k, x)[1] ** 2, [0, H])
        bulk.append(area + J / s**2)
        mass += s * area
        U, Q = upwards(U, Q, s, u, k, H)
    assert abs(Q) < m.mpf("1e-30") and U > 0
    return [u * t / mass for t in [bulk[1], bulk[0], sum(face), face[0]]]


def audit():
    from regular import read, crossing, ctx

    ctx.prec = 256
    m.mp.dps = 55
    models = [
        [m.mpf(t) for t in row]
        for row in json.loads((folder / "five.json").read_text())["models"]
    ]
    boxes, centers = read()
    rows = []
    worst = 0
    for c in centers:
        u, k = map(m.mpf, c)
        x = derivatives(models[0], u, k)
        y = derivatives(models[1], u, k)
        vals = x + [-z for z in y]
        checks = crossing(boxes, c)[1]
        for t, b in zip(vals, checks):
            worst = max(worst, abs(float(t) - float(b)) / max(abs(float(t)), 1.0e-20))
        rows.append(vals)
    print(
        "derivatives",
        sum(map(len, rows)),
        "largest relative difference (double)",
        worst,
    )
    assert worst < 5.0e-12

    def det(idx):
        return m.det(m.matrix([[r[i] for i in idx] for r in rows]))

    print("independent selected minor", m.nstr(det((0, 2, 3, 4, 5)), 25))
    print(
        "independent minimum",
        m.nstr(min(abs(det(idx)) for idx in combinations(range(8), 5)), 22),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit()
