"""Drawing helpers for the figures of the neighbour-loop recursion page.

The figures are 2D analogues of the 3D cell tree of SWIFT: a cell is split in
4 (8 in 3D) and the kernel is a circle (a sphere in 3D). The rules drawn are the
ones of src/runner_doiact_functions_hydro.h and src/cell.h.
"""

# Okabe-Ito colour-blind safe palette (same as the time-stepping figures).
PALETTE = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
}

# One colour per depth of the tree.
DEPTH_COLOURS = [
    PALETTE["purple"],
    PALETTE["green"],
    PALETTE["orange"],
    PALETTE["blue"],
]


def depth_h(H, dmin_top, leaf_depth):
    """Depth of a particle of kernel radius H = gamma * h.

    Same rule as cell_set_part_h_depth() in src/cell.h: the deepest cell with
    dmin / 2 <= H < dmin. A kernel smaller than half the leaf cell sits at the
    depth of the leaf.
    """
    for d in range(leaf_depth, -1, -1):
        dmin = dmin_top / 2**d
        if d == leaf_depth and H < 0.5 * dmin:
            return d
        if 0.5 * dmin <= H < dmin:
            return d
    raise ValueError("Kernel larger than the top-level cell")


def cells_touch(a, b, eps=1e-9):
    """Do two boxes (x0, y0, width) share at least one point?"""
    ax0, ay0, aw = a
    bx0, by0, bw = b
    return (
        ax0 <= bx0 + bw + eps
        and bx0 <= ax0 + aw + eps
        and ay0 <= by0 + bw + eps
        and by0 <= ay0 + aw + eps
    )


def progeny(c):
    """The 4 daughters of a box (x0, y0, width)."""
    x0, y0, w = c
    h = 0.5 * w
    return [(x0 + i * h, y0 + j * h, h) for i in (0, 1) for j in (0, 1)]


def sub_pairs(ci, cj, levels):
    """Pairs of cells visited by the recursion of a pair task.

    Same as the loop over cell_split_pairs[sid] in DOSUB_PAIR: only the
    daughters that touch are paired at the next level.
    """
    pairs = [(ci, cj)]
    for _ in range(levels):
        pairs = [
            (a, b)
            for (pi, pj) in pairs
            for a in progeny(pi)
            for b in progeny(pj)
            if cells_touch(a, b)
        ]
    return pairs


def centre(c):
    x0, y0, w = c
    return (x0 + 0.5 * w, y0 + 0.5 * w)


def draw_grid(ax, x0, y0, width, depth, colour="0.35", lw_top=2.0):
    """Draw the cell edges of a uniformly split cell down to a given depth."""
    import matplotlib.pyplot as plt

    for d in range(depth, 0, -1):
        n = 2**d
        w = width / n
        lw = lw_top * 0.45 ** (d)
        for k in range(1, n):
            ax.plot([x0 + k * w] * 2, [y0, y0 + width], color=colour, lw=lw)
            ax.plot([x0, x0 + width], [y0 + k * w] * 2, color=colour, lw=lw)
    ax.add_patch(
        plt.Rectangle((x0, y0), width, width, fill=False, ec="k", lw=lw_top)
    )
