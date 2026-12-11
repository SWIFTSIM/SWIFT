"""The level at which a symmetric (type 2) loop handles a pair of particles.

Particle j has the larger kernel and sits one level above particle i. Only j
has the other particle in its kernel. At the depth of j the cells holding i and
j touch and the pair of cells is visited. At the depth of i, the daughters
holding i and j do not touch: the recursion never visits them.
"""

import os

if os.path.exists("symmetric_pair.png"):
    # do not generate the plot again
    exit()

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from recursion_helpers import (
    DEPTH_COLOURS,
    PALETTE,
    cells_touch,
    centre,
    depth_h,
    draw_grid,
    sub_pairs,
)

W = 4.0  # Size of the two cells at depth d
ci, cj = (0.0, 0.0, W), (W, 0.0, W)

# The two particles: position and kernel radius gamma * h.
xi, Hi = np.array([3.3, 2.3]), 1.2
xj, Hj = np.array([6.3, 1.4]), 3.4
r = np.linalg.norm(xi - xj)
assert Hi < r < Hj

# Depth relative to the pair of cells (they are at depth 0 here).
di, dj = depth_h(Hi, W, 3), depth_h(Hj, W, 3)
assert (di, dj) == (1, 0)
col_i, col_j = DEPTH_COLOURS[2 + di], DEPTH_COLOURS[2 + dj]


def daughter_of(x, c):
    x0, y0, w = c
    h = 0.5 * w
    return (x0 + h * np.floor((x[0] - x0) / h), y0 + h * np.floor((x[1] - y0) / h), h)


def particles(a):
    a.add_patch(plt.Circle(xi, Hi, fill=False, ec=col_i, lw=2))
    a.add_patch(plt.Circle(xj, Hj, fill=False, ec=col_j, lw=2))
    a.plot(*zip(xi, xj), ls="--", color="0.3", lw=1)
    a.plot(*xi, "o", color=col_i, ms=7)
    a.plot(*xj, "o", color=col_j, ms=7)
    a.text(xi[0] - 0.12, xi[1] + 0.15, "$i$", fontsize=14, ha="right")
    a.text(xj[0] + 0.12, xj[1] + 0.15, "$j$", fontsize=14)


fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)

# (a) The depth of j: the pair of cells is visited.
a = ax[0]
a.add_patch(plt.Rectangle(ci[:2], W, W, color=col_i, alpha=0.15, lw=0))
a.add_patch(plt.Rectangle(cj[:2], W, W, color=col_j, alpha=0.2, lw=0))
xa, ya = centre(ci)
xb, yb = centre(cj)
particles(a)
draw_grid(a, 0, 0, W, 0)
draw_grid(a, W, 0, W, 0)
a.text(0.5 * W, -0.3, r"$c_i$", ha="center", va="top", fontsize=13)
a.text(1.5 * W, -0.3, r"$c_j$", ha="center", va="top", fontsize=13)
a.set_title(
    "(a) depth of $j$: the pair $(c_i, c_j)$ is visited.\n"
    "The pair $(i, j)$ is handled here, both particles are updated."
)

# (b) The depth of i: the daughters holding i and j are never paired.
a = ax[1]
si, sj = daughter_of(xi, ci), daughter_of(xj, cj)
assert not cells_touch(si, sj)
for p1, p2 in sub_pairs(ci, cj, 1):
    (x1, y1), (x2, y2) = centre(p1), centre(p2)
    a.plot([x1, x2], [y1, y2], "-o", color="0.55", lw=1.4, ms=4)
a.add_patch(plt.Rectangle(si[:2], si[2], si[2], color=col_i, alpha=0.2, lw=0))
a.add_patch(plt.Rectangle(sj[:2], sj[2], sj[2], color=col_j, alpha=0.2, lw=0))
particles(a)
draw_grid(a, 0, 0, W, 1)
draw_grid(a, W, 0, W, 1)
a.text(0.5 * W, -0.3, r"$c_i$", ha="center", va="top", fontsize=13)
a.text(1.5 * W, -0.3, r"$c_j$", ha="center", va="top", fontsize=13)
a.set_title(
    "(b) depth of $i$: the daughters holding $i$ and $j$ do not touch.\n"
    "The recursion (grey: pairs visited) never brings them together."
)

for a in ax:
    a.set_xlim(-0.3, 2 * W + 0.3)
    a.set_ylim(-0.9, W + 0.3)
    a.set_aspect("equal")
    a.axis("off")

fig.savefig("symmetric_pair.png", dpi=130)
