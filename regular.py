"""Arb root and submersion proof. Uses matrix exponentials and variations."""

import json
from flint import arb as R, arb_mat as Mat, ctx
from itertools import combinations
from pathlib import Path
from fractions import Fraction

folder = Path(__file__).resolve().parent
dim = 6  # u,k,a,b,h,depth2


def transfer(u, k, m, H, index):
    # Propagate a wave and six first variations together. Independent
    # coordinates are u, k, a, b, h, depth2. index 2 for a, 3 for b.
    A = Mat(2 + 2 * dim, 2 + 2 * dim)
    for j in range(dim + 1):
        A[2 * j, 2 * j + 1] = -k * H / m
        A[2 * j + 1, 2 * j] = k * H * (u - m)
    for i in range(dim):
        dH = int(i == index + 2)
        dm = int(i == index)
        dU = int(i == 0)
        scale = H * int(i == 1) + k * dH
        A[2 + 2 * i, 1] = -scale / m + k * H * dm / (m * m)
        A[3 + 2 * i, 0] = scale * (u - m) + k * H * (dU - dm)
    assert (k * H) ** 2 * (u - m) < 4
    return A.exp()


def response(u, k, p):
    a, b, h, depth2 = p
    assert 0 < a < b < 1 and a < u < 1 and k > 0 and depth2 > 0 and h > 0
    x = Mat([[int(i == 0)] for i in range(2 + 2 * dim)])
    for m, H, j in [(a, h, 2), (b, depth2, 3)]:
        x = transfer(u, k, m, H, j) * x
        assert x[0, 0] > 0
    d = (1 - u).sqrt()
    F = x[1, 0] - d * x[0, 0]
    grad = [x[3 + 2 * i, 0] - d * x[2 + 2 * i, 0] for i in range(dim)]
    grad[0] += x[0, 0] / (2 * d)
    return F, grad


def infinity(A):
    return max(
        sum(abs(A[i, j]) for j in range(A.ncols())).abs_upper()
        for i in range(A.nrows())
    )


def read():
    def exact(t):
        r = Fraction(t)
        return R(r.numerator) / r.denominator

    models = [
        [exact(t) for t in row]
        for row in json.loads((folder / "five.json").read_text())["models"]
    ]
    pts = [line.split() for line in (folder / "centers.txt").read_text().splitlines()]
    assert len(pts) == 5 and len(models) == 2
    return models, pts


def crossing(models, center):
    u, k = [R(t, "1e-24") for t in center]
    point = [R(t) for t in center]
    both = [response(u, k, p)[1] for p in models]
    jac = Mat([v[:2] for v in both])
    mid = [response(*point, p) for p in models]
    inverse = Mat([v[:2] for _, v in mid]).inv()
    shift = infinity(inverse * Mat([[f] for f, _ in mid]))
    contraction = infinity(Mat([[1, 0], [0, 1]]) - inverse * jac)
    assert shift < R("1e-28") and contraction < R("1e-10")
    # Variation in u at fixed angular frequency.
    row = []
    for j, grad in enumerate(both):
        slope = grad[0] - grad[1] * k / (2 * u)
        assert slope > 0
        row.extend([(-1 if j == 0 else 1) * e / slope for e in grad[2:]])
    return k * u.sqrt(), row, jac.det(), shift, contraction


def main():
    ctx.prec = 256
    models, pts = read()
    rows = []
    prev = 0
    for c in pts:
        w, row, det, shift, contraction = crossing(models, c)
        assert w > prev and (det > 0 or det < 0)
        print(
            "omega",
            w.str(15),
            "Jac",
            det.str(6),
            "step",
            shift.str(4),
            "lip",
            contraction.str(4),
        )
        prev = w
        rows.append(row)
    good = []
    for idx in combinations(range(8), 5):
        val = Mat([[r[i] for i in idx] for r in rows]).det()
        if val > 0 or val < 0:
            good.append((idx, val))
    print("nonzero minors", len(good))
    for i, v in sorted(good, key=lambda p: -abs(float(p[1])))[:4]:
        print(i, v.str(14))
    assert len(good) == 56 and all(abs(v) > R("2e-11") for _, v in good)
    d = dict(good)[0, 2, 3, 4, 5]
    assert R("1.55078620e-6") < d < R("1.55078621e-6")
    for cols in [range(4), range(4, 8)]:
        four = [
            Mat([[rows[i][j] for j in cols] for i in idx]).det()
            for idx in combinations(range(5), 4)
        ]
        assert all(v < R("-5e-6") for v in four)
        print("individual 4x4 minors", *[v.str(8) for v in four])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
