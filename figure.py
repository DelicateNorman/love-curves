"""Plot at fixed frequencies, not by varying the phase speed."""

from pathlib import Path
from curves import models, phase, np
import matplotlib.pyplot as plt

navy, teal, rust, grey = "#15304b", "#00776d", "#ad491d", "#53697c"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.edgecolor": "#b3c8d1",
    }
)
fig, (left, ax) = plt.subplots(
    1, 2, figsize=(12.2, 4.45), gridspec_kw={"width_ratios": [1, 2.25]}
)
for p in (left, ax):
    p.spines[["top", "right"]].set_visible(False)
    p.grid(axis="y", lw=0.6, color="#e3ebee")
    p.set_axisbelow(True)
for row, c, name in zip(models(), [teal, rust], ["A", "B"]):
    a, b, h, depth2 = row
    left.plot(
        [a, a, b, b, 1, 1],
        [0, h, h, h + depth2, h + depth2, 2.2],
        color=c,
        lw=2.7,
        label=name,
    )
    left.text(
        b + 0.035 if name == "A" else b - 0.038,
        h + depth2 - 0.05 if name == "A" else h + depth2 - 0.115,
        name,
        color=c,
        ha="left" if name == "A" else "right",
        weight="bold",
        size=12,
    )
left.set_yticks([0, 0.5, 1, 1.5, 2])
left.set(xlim=(0, 1.06), ylim=(2.2, 0), xlabel="Squared shear speed", ylabel="Depth")
left.set_title(
    "Two layer profiles", loc="left", weight="bold", fontsize=14, color=navy, pad=14
)
ax.set_title(
    "Relative difference in phase speed",
    loc="left",
    weight="bold",
    fontsize=14,
    color=navy,
    pad=14,
)


def draw(axis, w):
    A, B = models()
    y = 1e6 * (phase(A, w) / phase(B, w) - 1)
    axis.axhline(0, color=grey, lw=1)
    axis.plot(w, y, color=navy, lw=1.7)
    for sign, col in [(1, teal), (-1, rust)]:
        axis.fill_between(w, y, 0, where=y * sign > 0, color=col, alpha=0.22)
    axis.set_xlim(w[0], w[-1])


w = np.linspace(0.05, 1.69, 1800)
draw(ax, w)
ax.set_ylim(-490, 615)
ax.set(xlabel="Angular frequency", ylabel="A / B – 1   (parts per million)")
ax.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7])
inset = ax.inset_axes([0.575, 0.695, 0.385, 0.25])
inset.spines[["top", "right"]].set_visible(False)
draw(inset, np.linspace(0.04, 0.17, 360))
inset.set_xticks([0.05, 0.10, 0.15])
inset.set_yticks([-3, 0, 3])
inset.set_ylim(-4, 4)
inset.tick_params(labelsize=9)
inset.set_title("First crossing · enlarged", fontsize=10, loc="left", color=navy)
u, k = np.loadtxt(Path(__file__).with_name("centers.txt")).T
for i, r in enumerate(k * np.sqrt(u)):
    ax.scatter(r, 0, c=navy, edgecolor="white", s=54, zorder=6)
    ax.annotate(
        f"{r:.3f}",
        (r, 0),
        textcoords="offset points",
        xytext=([0, -22, 23, 8, 0][i], [13, 14, 16, -33, -41][i]),
        ha="center",
        weight="bold",
        size=10,
    )
    if i == 0:
        inset.scatter(r, 0, s=23, c=navy, zorder=5)
fig.tight_layout(pad=1.4, w_pad=2.2)
fig.savefig("profiles.png", dpi=180)
