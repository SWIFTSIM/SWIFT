"""Flow of the recursion of a sub-pair task (DOSUB_PAIR1 and DOSUB_PAIR2).

The sub-self tasks (DOSUB_SELF1 and DOSUB_SELF2) follow the same flow, with the
self of each daughter and every pair of daughters as the next level.
"""

import os

if os.path.exists("recursion_flow.png"):
    # do not generate the plot again
    exit()

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from recursion_helpers import PALETTE

fig, ax = plt.subplots(figsize=(11, 6.6), constrained_layout=True)
ax.set_xlim(0, 14)
ax.set_ylim(2.3, 12.3)
ax.axis("off")


def box(x, y, text, colour, question=False):
    style = "round4,pad=0.6" if question else "round,pad=0.6"
    ax.text(
        x,
        y,
        text,
        ha="center",
        va="center",
        fontsize=10.5,
        bbox=dict(boxstyle=style, fc=colour, ec="0.2", lw=1.2),
    )


def arrow(x1, y1, x2, y2, label=None, label_pos=None):
    ax.annotate(
        "",
        xy=(x2, y2),
        xytext=(x1, y1),
        arrowprops=dict(arrowstyle="-|>", color="0.2", lw=1.4),
    )
    if label:
        lx, ly = label_pos
        ax.text(lx, ly, label, fontsize=10.5, style="italic", ha="center")


task = "#FFFFFF"
question = "#F2F2F2"
work = PALETTE["sky"] + "66"
leaf = PALETTE["orange"] + "66"

box(
    5,
    11.5,
    "sub-pair task on $(c_i, c_j)$ at depth $d$\n"
    "with the multi-level flag of its parent (0 for the task itself)",
    task,
)
box(
    5,
    9.4,
    "is $c_i$ or $c_j$ a leaf, or does it hold fewer than\n"
    "cell_recurse_size_pair_hydro particles?",
    question,
    question=True,
)
box(
    11,
    9.4,
    "DOPAIR$(c_i, c_j)$ on the particles\n"
    "at depth $\\geq d$ if the flag is set\n"
    "(on all the particles otherwise)\n"
    "end of the recursion",
    leaf,
)
box(
    5,
    7.2,
    "is the flag set, or does a kernel not fit in a\n"
    "daughter: $\\gamma h_{\\rm max} + \\Delta x_{\\rm max} \\geq "
    "d_{\\rm min}/2$ in $c_i$ or $c_j$?",
    question,
    question=True,
)
box(
    11,
    5.3,
    "set the flag\n"
    "DOPAIR$(c_i, c_j)$ on the particles at depth $d$\n"
    "(type 2: the pairs whose particle with\n"
    "the larger $h$ is at depth $d$)",
    work,
)
box(
    5,
    3.3,
    "recurse into every pair of daughters that touch\n"
    "(cell_split_pairs), at depth $d+1$ with the flag",
    task,
)

arrow(5, 10.85, 5, 10.0)
arrow(8.2, 9.4, 8.95, 9.4, "yes", (8.55, 9.6))
arrow(5, 8.8, 5, 7.85, "no", (5.35, 8.25))
ax.plot([8.4, 11], [7.2, 7.2], color="0.2", lw=1.4)
arrow(11, 7.2, 11, 6.3, "yes", (11.35, 6.65))
arrow(11, 4.3, 7.75, 3.45)
arrow(5, 6.55, 5, 3.9, "no", (5.35, 5.2))

# Back to the top, one level down.
ax.plot([2.2, 0.5, 0.5], [3.3, 3.3, 11.5], color="0.2", lw=1.4)
arrow(0.5, 11.5, 1.6, 11.5)
ax.text(0.3, 7.4, "$d \\to d+1$", rotation=90, va="center", fontsize=11)

fig.savefig("recursion_flow.png", dpi=130)
