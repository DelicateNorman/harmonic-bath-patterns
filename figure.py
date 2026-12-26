"""Current curves and small local departures from the two candidate patterns."""

import matplotlib.pyplot as plt
import numpy as np
from direct import spectral

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "text.color": "#16304A",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8DA1AF",
        "axes.labelcolor": "#16304A",
        "xtick.color": "#254960",
        "ytick.color": "#254960",
    }
)
fig, (left, right) = plt.subplots(
    1,
    2,
    figsize=(9.2, 3.15),
    layout="constrained",
    gridspec_kw={"width_ratios": [1.15, 1]},
)
X = 0.94328379892982492
z = np.sort(np.r_[np.linspace(0, 2, 181), X])
for name, c, ls in [
    ("+-", "#A9461D", "-"),
    ("++--", "#00685E", "-"),
    ("++-+--", "#50627D", "--"),
]:
    a = np.array([spectral(t, name) for t in z])
    left.plot(z, a, label=name.replace("-", "−"), lw=2, color=c, ls=ls)
    left.scatter(
        [X],
        [spectral(X, name)],
        s=33,
        color=c,
        edgecolor="white",
        linewidth=0.6,
        zorder=6,
    )
left.axvline(X, ls=":", color="#5C6E80", lw=1.3)
left.set_xlim(0, 2)
left.set_ylabel("Hot input per site, J")
left.set_xlabel("Second-neighbor stiffness  b")
left.legend(frameon=False, fontsize=10, loc="upper left", handlelength=1.65)
left.grid(axis="y", color="#E0E8EB")
for j, (pat, lab) in enumerate(
    [("+-", "Alternating"), ("++--", "Pairs"), ("++-+--", "Period six")]
):
    y = 2 - j
    word = (pat * 12)[:12]
    right.plot([0, 11], [y, y], lw=1.5, color="#93A4B1", zorder=1)
    right.scatter(
        np.arange(12),
        [y] * 12,
        s=140,
        edgecolor="white",
        linewidth=0.6,
        c=["#BB4820" if x == "+" else "#236E92" for x in word],
        zorder=2,
    )
    right.text(0, y + 0.24, lab)
right.set_xlim(-0.6, 11.6)
right.set_ylim(-0.52, 2.8)
right.axis("off")
right.text(0, -0.50, "●  Hot", color="#BB4820")
right.text(3.5, -0.50, "●  Cold", color="#236E92")
left.set_title("A    Heat input", pad=9)
right.set_title("B    Bath arrangements", pad=9)
fig.savefig("baths.png", dpi=230)
