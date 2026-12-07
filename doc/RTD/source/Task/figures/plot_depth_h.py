"""The depth of the tree attached to each particle (depth_h).

A particle sits at the depth of the cell with dmin / 2 <= gamma h < dmin, as in
cell_set_part_h_depth() (src/cell.h).
"""

import os

if os.path.exists("depth_h.png"):
    # do not generate the plot again
    exit()

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from recursion_helpers import DEPTH_COLOURS, depth_h, draw_grid

L = 8.0  # Size of the cell at depth 0
leaf_depth = 3

# Position and kernel radius H = gamma * h of a few particles.
particles = [
    ("a", (1.3, 6.5), 0.6),
    ("b", (5.4, 5.5), 1.5),
    ("c", (2.5, 2.4), 2.9),
    ("d", (6.2, 1.7), 4.6),
]

fig, ax = plt.subplots(
    1,
    2,
    figsize=(11, 5.2),
    gridspec_kw={"width_ratios": [1, 1.25]},
    constrained_layout=True,
)

# Left: the cells and the kernels.
a = ax[0]
for name, (x, y), H in particles:
    d = depth_h(H, L, leaf_depth)
    w = L / 2**d
    cx, cy = np.floor(x / w) * w, np.floor(y / w) * w
    col = DEPTH_COLOURS[d]
    if d > 0:
        a.add_patch(plt.Rectangle((cx, cy), w, w, color=col, alpha=0.22, lw=0))
    else:
        # The whole cell: only outline it.
        a.add_patch(
            plt.Rectangle(
                (cx + 0.06, cy + 0.06), w - 0.12, w - 0.12, fill=False, ec=col, lw=3
            )
        )
    a.add_patch(plt.Circle((x, y), H, fill=False, ec=col, lw=2, clip_on=True))
    a.plot(x, y, "o", color=col, ms=6)
    a.text(x + 0.12, y + 0.12, name, fontsize=13, color="k", weight="bold")
draw_grid(a, 0, 0, L, leaf_depth)
a.set_xlim(-0.05, L + 0.05)
a.set_ylim(-0.05, L + 0.05)
a.set_aspect("equal")
a.axis("off")
a.set_title("Kernels and the cell at the depth of each particle")

# Right: the band of kernel sizes of each depth.
a = ax[1]
for d in range(leaf_depth + 1):
    dmin = L / 2**d
    lo = 0.5 * dmin if d < leaf_depth else L / 2**6
    a.barh(
        d,
        dmin - lo,
        left=lo,
        height=0.55,
        color=DEPTH_COLOURS[d],
        alpha=0.35,
        lw=0,
    )
    if d < leaf_depth:
        label = r"$d_{\rm min}/2 \leq \gamma h < d_{\rm min}$"
    else:
        label = r"$\gamma h < d_{\rm min}$ (leaf)"
    a.text(
        dmin * 1.04,
        d,
        label + (r",  $d_{\rm min} = L/%d$" % 2**d if d else r",  $d_{\rm min} = L$"),
        va="center",
        fontsize=10,
    )
for name, (x, y), H in particles:
    d = depth_h(H, L, leaf_depth)
    a.plot(H, d, "o", color=DEPTH_COLOURS[d], ms=8)
    a.text(H, d - 0.42, name, ha="center", fontsize=12, weight="bold")
a.set_xscale("log", base=2)
a.set_xlim(L / 2**5, L * 8)
a.set_xticks([L / 16, L / 8, L / 4, L / 2, L])
a.set_xticklabels(["L/16", "L/8", "L/4", "L/2", "L"])
a.set_ylim(leaf_depth + 0.7, -0.7)
a.set_yticks(range(leaf_depth + 1))
a.set_yticklabels(["depth %d" % d for d in range(leaf_depth + 1)])
a.set_xlabel(r"kernel radius $\gamma h$")
a.set_title("Depth attached to a particle (depth_h)")
for s in ("top", "right"):
    a.spines[s].set_visible(False)

fig.savefig("depth_h.png", dpi=130)
