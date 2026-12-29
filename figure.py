"""Draw finite-range examples from the two-mode trial."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
from direct import sampled


def profile(r, k):
    a = 3.15 / r
    j = np.arange(-r // 2 + 1, r // 2)
    d = np.cos(np.pi * j / r) + np.cos(3 * np.pi * j / r) / 40
    h = 2 * r * (np.cos(k[:, None] * j) @ d) ** 2
    u = cumulative_trapezoid(
        (h + sampled(r)[2]) * (np.cos(k) - np.cos(a)), k, initial=0
    )
    return u / np.max(u)


fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.1))
for ax, title, label in zip(
    axes,
    ("Momentum on the half zone", "Momentum near the fast front"),
    ("k / π", "R k"),
):
    ax.set_title(title, loc="left", color="#16304A", weight="bold", pad=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#9daebb")
    ax.set_xlabel(label)
    ax.set_ylim(-0.015, 1.07)
    ax.grid(axis="y", alpha=0.2)
    ax.margins(x=0)
axes[0].set_ylabel("Group velocity")
for r, color, ls in zip(
    (8, 32, 128), ("#b34d25", "#00716c", "#193e60"), ("-", "--", ":")
):
    k = np.linspace(0, np.pi, 10001)
    v = profile(r, k)
    axes[0].plot(k / np.pi, v, label=f"R = {r}", color=color, ls=ls, lw=2)
    axes[1].plot(k * r, v, color=color, ls=ls, lw=2)
axes[0].legend(frameon=False)
axes[1].set_xlim(0, 20)
axes[1].axvline(3.15, ls="--", color="#333333", alpha=0.4)
axes[1].annotate("3.15", xy=(3.15, 0.6), xytext=(3.6, 0.57), color="#16304A")
fig.tight_layout()
fig.savefig("velocity.png", dpi=200, bbox_inches="tight")
