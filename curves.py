"""Floating point fundamental curve by impedance matching, not a certificate."""

from pathlib import Path
import json
import numpy as np


def models():
    data = json.loads(Path(__file__).with_name("five.json").read_text())
    return np.array(data["models"], dtype=float)


def mismatch(row, u, k):
    a, b, h, depth2 = row
    A = np.sqrt(a * (u - a))
    B = np.sqrt(b * abs(u - b))
    d = np.sqrt(1 - u)
    phi = k * depth2 * B / b
    th = np.arctan2(d, B)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.tanh(phi)
        y = np.where(
            u > b,
            B * np.tan(np.maximum(th - phi, 0)),
            np.where(
                u < b, B * (d + B * t) / (B + d * t), d / (1 + d * k * depth2 / b)
            ),
        )
    return k * h * A / a - np.arctan2(y, A)


def inverse(row, u):
    a, b, h, depth2 = row
    lo = 0
    hi = np.pi / (2 * h) * np.sqrt(a / (u - a))
    for _ in range(55):
        k = (lo + hi) * 0.5
        up = mismatch(row, u, k) > 0
        lo = np.where(up, lo, k)
        hi = np.where(up, k, hi)
    return (lo + hi) * 0.5


def phase(row, omega):
    lo, hi = row[0], 1
    for _ in range(55):
        u = (lo + hi) * 0.5
        up = mismatch(row, u, omega / np.sqrt(u)) > 0
        lo = np.where(up, lo, u)
        hi = np.where(up, u, hi)
    return np.sqrt((lo + hi) * 0.5)
