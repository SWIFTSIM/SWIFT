.. Recursion of the neighbour loops
   Matthieu Schaller, November 2026

.. _task_neighbour_loop_recursion:

Recursion of the neighbour loops
================================

The hydro neighbour loops (density, gradient, force, limiter and the RT loops)
run as self and pair tasks on cells of the tree. A task is attached to a cell
(or pair of cells) high in the tree, and the work is then done by the
sub-task functions ``DOSUB_SELF1``, ``DOSUB_PAIR1``, ``DOSUB_SELF2`` and
``DOSUB_PAIR2`` of ``src/runner_doiact_functions_hydro.h``. These recurse down
the tree and call the functions that loop over the particles (``DOSELF1``,
``DOPAIR1``, ``DOSELF2``, ``DOPAIR2`` and their ``_NAIVE`` versions) at the
levels where particles have to be interacted.

There are two families of loops:

* **Type 1** loops (``DOSUB_SELF1``, ``DOSUB_PAIR1``) update one particle at a
  time. An active particle :math:`i` gathers from the particles :math:`j` with
  :math:`r_{ij} < \gamma h_i`. They are used for the density, gradient, limiter
  and RT gradient loops.
* **Type 2** loops (``DOSUB_SELF2``, ``DOSUB_PAIR2``) are symmetric. A pair of
  particles interacts once, when :math:`r_{ij} < \max(\gamma h_i, \gamma h_j)`,
  and both particles are updated if they are active. They are used for the
  force and RT transport loops, and for the gradient loop of the schemes that
  define ``EXTRA_HYDRO_LOOP_TYPE2``.

In what follows :math:`\gamma h` is the kernel radius (``kernel_gamma * h`` in
the code) and :math:`d_{\rm min}` the size of a cell (``c->dmin``). The figures
are 2D versions of the 3D tree: a cell is split in 4 instead of 8 and the
kernels are circles.

The depth of a particle
-----------------------

Every particle carries the depth of the tree at which it is interacted
(``p->depth_h``). It is the depth of the cell that contains it and for which

.. math::
   \frac{d_{\rm min}}{2} \leq \gamma h < d_{\rm min}.

A kernel smaller than half the leaf cell gets the depth of the leaf. The depth
is set by ``cell_set_part_h_depth()`` (``src/cell.h``) when the tree is built,
when the ghost has found the new smoothing length and when the drift changes
:math:`h`. The cells store the same window as smoothing lengths, in
``c->h_min_allowed`` and ``c->h_max_allowed``.

.. figure:: figures/depth_h.png
   :width: 100%
   :alt: The depth attached to particles with kernels of different sizes

   Four particles in a cell of size :math:`L` split down to depth 3. Left: the
   kernel of each particle and, shaded, the cell at the depth of the particle
   (the whole cell for particle d). Right: the range of kernel sizes that
   belongs to each depth. Each step down halves the cell and the range.

Since :math:`\gamma h < d_{\rm min}` at the depth of the particle, all the
particles inside its kernel are in its cell at that depth or in a cell of the
same depth that touches it.

Which sub-cells are visited
---------------------------

A sub-self task recurses into the self of each of its daughters and into every
pair of daughters. A sub-pair task only recurses into the pairs of daughters
that touch each other. These are listed in the table ``cell_split_pairs``
(``src/cell.c``) for each of the 13 orientations ``sid`` of a pair: 16 pairs of
daughters for two cells that share a face, 4 for an edge and 1 for a corner.

.. figure:: figures/sub_pairs.png
   :width: 100%
   :alt: The pairs of sub-cells visited by a self and a pair task

   Left: a self task recurses into the self of each daughter (circles) and
   every pair of daughters (lines). Middle and right: a pair task only follows
   the daughters that touch (shaded, linked). Two levels down, only the
   sub-cells along the shared face are visited.

From the top-level tasks down, every pair of cells of the same depth that
touch is therefore visited exactly once, either as a pair or as part of a
self or pair that stops recursing at a higher level. Two cells that do not
touch are never brought together.

The recursion
-------------

The flow of a sub-pair task is shown below. The sub-self tasks follow the same
flow, with the self of each daughter and every pair of daughters as the next
level.

.. figure:: figures/recursion_flow.png
   :width: 100%
   :alt: Flowchart of the recursion of a sub-pair task

   Recursion of ``DOSUB_PAIR1`` and ``DOSUB_PAIR2``. The multi-level flag is
   the argument ``recurse_below_h_max``. Orange: the end of the recursion.
   Blue: the work done at a level above the leaves.

The recursion goes through three regimes:

1. As long as all the kernels of both cells, plus the distance the particles
   have moved since the last tree build, fit in a daughter cell, the function
   only recurses. The tests are ``cell_can_recurse_in_subpair_hydro_task()``
   and ``cell_can_recurse_in_subself_hydro_task()`` (with ``h_max_active``) for
   type 1 loops, and their ``subpair2`` and ``subself2`` versions (with
   ``h_max``) for type 2 loops.
2. At the first level where a kernel does not fit in a daughter, the
   multi-level flag is set and stays set for all the levels below. At each of
   these levels, the particles whose depth is the depth of the cells are
   interacted before going one level down.
3. At a leaf, or at a cell with fewer than ``Scheduler:cell_recurse_size_self_hydro``
   or ``Scheduler:cell_recurse_size_pair_hydro`` particles, the recursion
   stops. All the particles at that depth or deeper are interacted, or all the
   particles if the flag was never set.

The particle loops select the particles with the two arguments
``limit_min_h`` and ``limit_max_h``, which become a window of depths
``[min_depth, max_depth]`` (and ``[h_min, h_max]`` in the debugging checks):

====================  ===============  ===============  =========================
Where                 ``limit_min_h``  ``limit_max_h``  Depth of the particles
====================  ===============  ===============  =========================
Leaf, flag not set    0                0                any
Leaf, flag set        0                1                :math:`\geq d`
Above a leaf, flag    1                1                :math:`= d`
====================  ===============  ===============  =========================

where :math:`d` is the depth of the cells. The tasks are built at levels where
the cells are larger than the kernels, so no particle has a depth smaller than
that of its task. Every particle is therefore interacted at a single level:
its own depth, or the leaf if the recursion stops above it.

Type 1 loops
~~~~~~~~~~~~

A particle :math:`i` is updated at its own depth (or at the leaf), against all
the particles of the cells of the self or pair. Its neighbours are in its cell
or in a touching cell of the same depth (see above), and all these cells are
visited at that depth. No neighbour is missed and none is counted twice.

Type 2 loops
~~~~~~~~~~~~

A pair :math:`(i, j)` is handled once, at the depth of the particle with the
**larger** smoothing length:

.. math::
   d_{\rm pair} = \min(d_i, d_j).

At that depth :math:`r_{ij} < \max(\gamma h_i, \gamma h_j) < d_{\rm min}`, so
the two cells that hold :math:`i` and :math:`j` are the same or touch, and the
recursion visits them. The particle with the smaller :math:`h` may sit deeper
than this level: the particle loops therefore keep, in their lists of active
particles and update flags, all the particles at depth :math:`\geq` ``min_depth``
and apply the window to :math:`d_{\rm pair}`.

The pair cannot be handled at the depth of the particle with the smaller
:math:`h`. At that depth the two particles may sit in daughters that do not
touch, which the recursion never visits:

.. figure:: figures/symmetric_pair.png
   :width: 100%
   :alt: The depth at which a symmetric loop handles a pair of particles

   Particle :math:`j` has the larger kernel and :math:`i` sits one level
   deeper. Only :math:`j` has the other particle in its kernel. (a) At the
   depth of :math:`j`, the cells holding the two particles touch and the pair
   is handled there. (b) At the depth of :math:`i`, the daughters that hold the
   two particles do not touch. A type 2 loop that updated :math:`i` at its own
   depth would miss its interaction with :math:`j`.

A new symmetric loop must use the same rule. The debugging checks
(``--enable-debugging-checks``) verify that the larger smoothing length of
each interacting pair is in the window of the level. The brute-force checks
(``--enable-hydro-density-checks``) count the neighbours of a sample of
particles and compare the result with the loops.
