"""The sub-cells visited by the recursion of a self and of a pair task.

A self task recurses into the self of each daughter and into every pair of
daughters (DOSUB_SELF). A pair task only recurses into the pairs of daughters
that touch (cell_split_pairs, used by DOSUB_PAIR).
"""

import os

if os.path.exists("sub_pairs.png"):
    # do not generate the plot again
    exit()

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from recursion_helpers import PALETTE, centre, draw_grid, progeny, sub_pairs

W = 4.0

fig, ax = plt.subplots(1, 3, figsize=(13, 4.0), constrained_layout=True)


def link(a, c1, c2, colour):
    (x1, y1), (x2, y2) = centre(c1), centre(c2)
    a.plot([x1, x2], [y1, y2], "-", color=colour, lw=1.6, alpha=0.9)
    a.plot([x1, x2], [y1, y2], "o", color=colour, ms=4)


# Self task: 4 selfs and the 6 pairs of daughters (8 and 28 in 3D).
a = ax[0]
c = (0.0, 0.0, W)
kids = progeny(c)
for k, ck in enumerate(kids):
    x, y = centre(ck)
    a.add_patch(
        plt.Circle((x, y), 0.32, fill=False, ec=PALETTE["vermillion"], lw=1.6)
    )
    for cl in kids[k + 1 :]:
        link(a, ck, cl, PALETTE["blue"])
draw_grid(a, 0, 0, W, 1)
a.set_title("self task: 4 selfs + 6 pairs\n(3D: 8 selfs + 28 pairs)")

# Pair task: the touching daughters at the next level, then the one after.
for k, levels in enumerate((1, 2)):
    a = ax[k + 1]
    ci, cj = (0.0, 0.0, W), (W, 0.0, W)
    pairs = sub_pairs(ci, cj, levels)
    for p in set([p for pair in pairs for p in pair]):
        a.add_patch(plt.Rectangle(p[:2], p[2], p[2], color=PALETTE["sky"], alpha=0.3))
    for p1, p2 in pairs:
        link(a, p1, p2, PALETTE["blue"])
    draw_grid(a, 0, 0, W, levels)
    draw_grid(a, W, 0, W, levels)
    a.text(0.5 * W, -0.35, r"$c_i$", ha="center", va="top", fontsize=13)
    a.text(1.5 * W, -0.35, r"$c_j$", ha="center", va="top", fontsize=13)
    a.set_title(
        "pair task, %d level%s down: %d pairs visited"
        % (levels, "s" if levels > 1 else "", len(pairs))
    )

for a in ax:
    a.set_aspect("equal")
    a.axis("off")
ax[0].set_xlim(-0.6, W + 0.6)
ax[0].set_ylim(-1.0, W + 0.3)
for a in ax[1:]:
    a.set_xlim(-0.2, 2 * W + 0.2)
    a.set_ylim(-1.0, W + 0.3)

fig.savefig("sub_pairs.png", dpi=130)
