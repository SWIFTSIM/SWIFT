.. Fuse-SPH
   Matthieu Schaller, December 2026

.. _fuse_sph:

Fuse-SPH
========

Fuse-SPH is a density-energy SPH scheme (the thermal variable is the
internal energy per unit mass) that fuses the gradient and reconstruction
machinery of the MAGMA2 code
(`Rosswog 2020 <https://ui.adsabs.harvard.edu/abs/2020MNRAS.498.4230R>`_,
MNRAS 498, 4230) with dissipation switches in the style of SPHENIX. Its
gradients are computed by matrix inversion instead of kernel gradients, its
artificial dissipation acts on slope-limited reconstructions of the velocity
and internal energy at the pair mid-point rather than on the raw particle
differences, and its viscosity and conduction coefficients are per-particle
and time-dependent. The scheme combines:

+ The standard kernel-sum density, without a grad-h term, and SWIFT's usual
  smoothing-length iteration on the neighbour number
  (``SPH:resolution_eta``);
+ Linearly exact "gradient functions" :math:`\mathbf{G}_a` built from the
  correction matrix :math:`\mathsf{C}_a` (Rosswog 2015, 2020), computed in a
  third (gradient) loop over the neighbours, with a regularised inverse for
  planar or filamentary neighbourhoods and a per-pair fallback to kernel
  gradients;
+ Three conservative formulations of the equations of motion, MI1 and MI2
  from MAGMA2 and MI3, a variant of MI2 and the default, selected at
  configure time;
+ Artificial viscosity acting on the difference of velocities reconstructed
  to the pair mid-point with a van Leer slope limiter and a short-distance
  cut-off, with the time-dependent per-particle coefficient and the shear
  limiter of `Cullen & Dehnen (2010)
  <https://ui.adsabs.harvard.edu/abs/2010MNRAS.408..669C>`_;
+ Artificial conduction with a velocity-based signal speed plus a term driven
  by the pressure jump left after reconstruction, and a per-particle
  coefficient that keeps the conduction off in shocks and around feedback
  events;
+ The Durier & Dalla Vecchia (2012) time-step limiter and the usual SWIFT
  entropy and pressure floors.

The relation to MAGMA2 is summarised at the end of this page.

Configuring the scheme
----------------------

.. code-block:: bash

   ./configure --with-hydro=fuse --with-kernel=quintic-spline

``--with-hydro=fuse`` is the MI3 formulation; ``fuse-MI1``, ``fuse-MI2``
and ``fuse-MI3`` select a formulation explicitly. The ``Scheme`` attribute of
the ``HydroScheme`` group of the snapshots begins with ``Fuse-SPH-MI1``,
``Fuse-SPH-MI2`` or ``Fuse-SPH-MI3``.

The recommended configuration is the quintic spline kernel with
``SPH:resolution_eta: 1.5`` (150 neighbours in 3D, 34 in 2D) and
``SPH:CFL_condition: 0.2``. At this neighbour number the quintic spline gives
the most accurate densities and shock profiles at the lowest cost; the cubic
(86 neighbours) and quartic (116) splines pair, and the Wendland kernels
carry a positive density bias of 0.3 to 2 per cent (the self-contribution
bias of Dehnen & Aly 2012, not corrected in SWIFT). Wendland C6 (208
neighbours) is the alternative when the smoothest velocity field in a
subsonic flow matters more than cost. The scheme does not change SWIFT's
compile-time default kernel (cubic spline), so ``--with-kernel=quintic-spline``
must be given explicitly, and the generic example parameter files must be run
with ``-P SPH:resolution_eta:1.5 -P SPH:CFL_condition:0.2`` or edited.

.. note::
   Set ``SPH:h_max`` generously. Particles whose smoothing length is capped
   at ``h_max`` interact with plain SPH, without gradient functions or
   reconstruction (see the fallbacks below).

The run-time parameters and their defaults are:

.. code-block:: yaml

    SPH:
      resolution_eta:                 1.5    # Recommended (compulsory, no default)
      CFL_condition:                  0.2    # Recommended (compulsory, no default)

      limiter_eta_crit:              -1.     # Reconstruction cut-off distance in units of h; < 0: 1 / resolution_eta
      gradient_max_condition_number: 60.     # Clipping of the inverse C-matrix in degenerate directions
      viscosity_limiter_floor:        0.     # xi = max(xi, floor): viscosity fraction kept in pure shear
      viscosity_alpha_min:            0.5    # Floor of the per-particle viscosity alpha (maximum 1)
      viscosity_length:               0.05   # Cullen & Dehnen's l: the decay time is H / (2 l c_s)
      diffusion_beta:                 1.0    # Growth rate of the per-particle conduction coefficient
      diffusion_alpha_min:            1.0    # Floor and initial value of the conduction coefficient

The generic keys ``viscosity_alpha``, ``viscosity_alpha_max``,
``diffusion_alpha`` and ``diffusion_alpha_max`` are not read by this scheme.
The parameters are validated at start-up (``viscosity_init()`` and
``diffusion_init()``): the run aborts for any value outside its range, i.e.
a condition number below 1, a floor outside [0, 1], a negative
``diffusion_beta`` or a non-positive ``viscosity_length``.

Two of the run-time choices deserve a note. ``viscosity_alpha_min: 1`` turns
the time-dependent viscosity coefficient into the constant
:math:`\alpha = 1` of MAGMA2 in the force loop; the conduction cap reads the
coefficient before the floor and keeps working. ``diffusion_alpha_min: 0``
gives SPHENIX's conduction, on only where the Laplacian source has switched
it on; at the default of 1 the source and the decay are inert and the cap
alone shapes the coefficient, so ``diffusion_beta`` only matters with a
lower floor.

The remaining constants are fixed at compile time in
``src/hydro/Fuse/hydro_parameters.h`` (changing one means editing that file
and recompiling): :math:`\alpha_{\max} = 1`, :math:`\beta = 2`,
:math:`\epsilon = 0.1`, the cut-off width :math:`0.1\,\gamma_K`, the shear
limiter's Mach threshold 0.5 and dead zone 1.1, the angle limit 0.5 rad of
the pair fallback, :math:`\alpha_u = 0.05`, :math:`\alpha_P = 1` and
:math:`f_0 = 0.05`. The same file holds two commented-out diagnostic
switches: ``USE_ZEROTH_ORDER_VELOCITIES`` (no mid-point reconstruction; the
raw particle velocities and energies enter the dissipation terms) and
``USE_STANDARD_KERNEL_GRADIENTS`` (kernel gradients in place of the gradient
functions for every pair).

Equations of motion
-------------------

With :math:`\mathbf{d}_{ab} = \mathbf{r}_b - \mathbf{r}_a`,
:math:`V_b = m_b / \rho_b` and the correction matrix

.. math::
   \mathsf{C}_a = \Big[\sum_b V_b\, \mathbf{d}_{ab} \otimes \mathbf{d}_{ab}\,
   W_{ab}(h_a)\Big]^{-1},

each particle owns a gradient function for every neighbour,
:math:`\mathbf{G}_a = \mathsf{C}_a \mathbf{d}_{ab} W_{ab}(h_a)` and
:math:`\mathbf{G}_b = \mathsf{C}_b \mathbf{d}_{ab} W_{ab}(h_b)`, which are
exact for linear fields and odd under the exchange of the two particles.
Writing :math:`Q_a`, :math:`Q_b` for the viscous pressures and
:math:`\mathbf{v}_{ab} = \mathbf{v}_a - \mathbf{v}_b`:

.. math::
   \text{MI1 (MAGMA2 eqs. 2-3):}\quad
   \frac{d\mathbf{v}_a}{dt} = -\sum_b m_b \left[\frac{P_a + Q_a}{\rho_a^2}
   \mathbf{G}_a + \frac{P_b + Q_b}{\rho_b^2} \mathbf{G}_b\right], \qquad
   \frac{du_a}{dt} = \sum_b m_b \frac{P_a + Q_a}{\rho_a^2}\,
   \mathbf{v}_{ab} \cdot \mathbf{G}_a

.. math::
   \text{MI2 (MAGMA2 eqs. 10-11):}\quad
   \frac{d\mathbf{v}_a}{dt} = -\sum_b m_b \frac{P_a + P_b + Q_a + Q_b}
   {\rho_a \rho_b} \mathbf{G}_{ab}, \qquad
   \frac{du_a}{dt} = \sum_b m_b \frac{P_a + Q_a}{\rho_a \rho_b}\,
   \mathbf{v}_{ab} \cdot \mathbf{G}_{ab}, \qquad
   \mathbf{G}_{ab} = \tfrac{1}{2}(\mathbf{G}_a + \mathbf{G}_b)

.. math::
   \text{MI3:}\quad
   \frac{d\mathbf{v}_a}{dt} = -\sum_b m_b \left[\frac{P_a + Q_a}{\rho_a \rho_b}
   \mathbf{G}_a + \frac{P_b + Q_b}{\rho_a \rho_b} \mathbf{G}_b\right], \qquad
   \frac{du_a}{dt} = \sum_b m_b \frac{P_a + Q_a}{\rho_a \rho_b}\,
   \mathbf{v}_{ab} \cdot \mathbf{G}_a

MI3 keeps the :math:`1/(\rho_a \rho_b)` weighting of MI2 (the
:math:`\sigma = 1` member of MAGMA2's eq. 8, which is what removes the
surface tension of MI1 at contact discontinuities) but attaches each
pressure to the gradient function of its own particle, as MI1 does. All
three conserve linear momentum exactly and the energy equation is the exact
partner of the momentum equation; angular momentum is conserved only
approximately in all of them because :math:`\mathbf{G}_a` is not parallel to
:math:`\mathbf{d}_{ab}`.

Which one to use:

+ **MI3 (default)**: MI2's freedom from surface tension with the full
  divergence operator of every particle. The motivation is the behaviour at
  large smoothing-length contrasts: when :math:`h_a \gg h_b` most neighbours
  :math:`b` do not see :math:`a` (:math:`W_{ab}(h_b) = 0`), so
  :math:`\mathbf{G}_b = 0` and MI2's average collapses to
  :math:`\mathbf{G}_a / 2`; the hot centre of a Sedov blast then cools too
  slowly in MI2. In MI3 only the :math:`P_b` term vanishes, as it should.
+ **MI2**: MAGMA2's recommended formulation; use it to compare with the
  paper. Expect a hotter blast centre than MI3 at high :math:`h` contrast.
+ **MI1**: the Newtonian limit of the Rosswog (2015) formulation. It has the
  surface tension of standard SPH at contact discontinuities (the square
  becomes a diamond) and is provided for comparison. MI1 and MI3 reach more
  pair fallbacks than MI2 because they test :math:`\mathbf{G}_a` and
  :math:`\mathbf{G}_b` separately (see below).

Gradient functions and fallbacks
--------------------------------

The gradient loop accumulates :math:`\mathsf{C}_a^{-1}`, the matrix
gradients of the velocity, internal energy and pressure, the Cullen & Dehnen
shock-presence sum, the Laplacian of :math:`u` and the largest sound speed
and viscosity coefficient among the neighbours. The Laplacian is the
Brookshaw SPH estimate with the linear part of each jump removed using the
previous step's matrix gradient of :math:`u`, so that it vanishes across a
smooth gradient on any particle distribution and keeps its response to steps
and hot spots. In the extra ghost task the matrix is inverted with a
regularisation: directions in which the condition number exceeds
``SPH:gradient_max_condition_number`` (planar or filamentary neighbourhoods)
are clipped while the well-sampled directions keep their exact inverse. A
particle falls back to standard SPH (kernel gradients, no reconstruction)
when the matrix cannot be inverted at all or when :math:`h > 0.99\,
h_{\max}`; the reason is written to the ``FallbackFlags`` snapshot field. In
the force loop, a pair falls back to kernel gradients when the gradient
function points away from the pair separation or makes an angle larger than
0.5 rad with it (MI1 and MI3 test :math:`\mathbf{G}_a` and
:math:`\mathbf{G}_b` separately, MI2 their average); the number of such pairs
is written to ``GradientFallbackPairs``.

Reconstruction and slope limiter
--------------------------------

Every dissipative term acts on the jump left after each particle's gradient
has been extrapolated to the pair mid-point,
:math:`\tilde q_a = q_a + \tfrac{1}{2} \Phi_{ab} (\nabla q)_a \cdot
\mathbf{d}_{ab}`. The limiter :math:`\Phi_{ab}` is the van Leer factor
:math:`\min(1, 4A/(1+A)^2)` of the ratio :math:`A` of the two particles'
directional slopes (no reconstruction when the slopes have opposite signs),
times an exponential cut-off that switches the reconstruction off for pairs
closer than ``SPH:limiter_eta_crit`` smoothing lengths (default: the mean
inter-particle separation, :math:`1/\eta`) with a width of
:math:`0.1\,\gamma_K` smoothing lengths, :math:`\gamma_K` being the ratio of
the kernel support to :math:`h`. The cut-off is scaled by the convergence
fraction of the flow, :math:`(\nabla \cdot \mathbf{v})^2 / ((\nabla \cdot
\mathbf{v})^2 + |\mathsf{S}|^2)` with :math:`\mathsf{S}` the traceless
strain (the larger of the two particles' values for a pair), so that close
pairs in pure shear (differential rotation) keep their reconstruction and
the viscosity does not act on the shear. The velocity, internal energy and
pressure each have their own limiter; the internal-energy reconstruction is
additionally replaced by the pair mean if it would invert the sign of the
jump. The reconstruction is linear (first order in :math:`\mathbf{d}_{ab}`).

Artificial viscosity
--------------------

The viscous pressure is :math:`Q_a = \rho_a(-\alpha_a c_a \mu_a + \beta
\mu_a^2)` with :math:`\mu_a = \min(0, \tilde{\mathbf{v}}_{ab} \cdot
\boldsymbol{\eta}_a / (\eta_a^2 + \epsilon^2))` built from the
reconstructed velocity difference, :math:`\boldsymbol{\eta}_a =
\mathbf{r}_{ab} / h_a`, :math:`\beta = 2` and :math:`\epsilon = 0.1`;
:math:`\alpha_a` is the particle's time-dependent coefficient described
below, bounded by :math:`\alpha_{\max} = 1`. :math:`Q` is only applied to
pairs that approach (raw velocities, including the Hubble flow) and only
where its heating term :math:`\mathbf{v}_{ab} \cdot \mathbf{G}` is positive.

Each particle's :math:`Q_a` is multiplied by its Cullen & Dehnen (2010)
shear limiter :math:`\xi_a` (their eqs. 17-18): the convergence fraction
with the divergence boosted by the shock-presence factor :math:`2(1-R_a)^4`,
where :math:`R_a = \rho_a^{-1} \sum_b \mathrm{sign}(\nabla\cdot\mathbf{v}_b)
m_b W_{ab}` (the sum includes :math:`a` itself) is :math:`-1` when every
neighbour converges and :math:`+1` when every neighbour diverges. In
disordered flow with mixed signs :math:`R_a` scatters about zero by its
particle noise, the particle's own term :math:`m_a W(0)/\rho_a` plus about
:math:`1/\sqrt{N_{\rm ngb}}` (0.43 with the quintic spline at
:math:`\eta = 1.5` in 2D, 0.21 in 3D). The factor therefore reads
:math:`R_a` through a dead zone of 1.1 times that noise (capped at 0.9),
computed per particle from its mass, density and smoothing length:
:math:`|R_a|` below it is mapped to 0 (the factor 2) and the rest rescaled
so that :math:`R_a = \mp 1` keep the factors 32 and 0. Only a net majority
of converging neighbours thus raises the factor; without the dead zone the
converging half of the particles of a cold Keplerian disc get a boosted
limiter and plunge, with it the disc holds and the factor keeps its full
strength in a front. The limiter is floored at
``SPH:viscosity_limiter_floor`` (default 0) and acts on the linear term of
:math:`Q` only for pairs with :math:`|\mu_a| > 0.5\, c_a`: subsonic shear
layers keep the full linear viscosity that maintains their particle order,
cold supersonic shear (Keplerian discs) is relieved of it.

The coefficient :math:`\alpha_a` is the time-dependent one of Cullen &
Dehnen (2010) in the form used by SPHENIX: the source :math:`A_a = \xi_a H^2
\max(0, -d(\nabla\cdot\mathbf{v})/dt)` of a converging flow sets
:math:`\alpha_{\rm loc} = \alpha_{\max} A_a/(A_a + c_s^2)`, which is of order
:math:`(kH)^2` times the amplitude in a linear wave and 1 in a shock;
:math:`\alpha_a` jumps up to :math:`\alpha_{\rm loc}` and decays back
towards it exponentially over :math:`H / (2\, \ell\, c_s)` with
:math:`\ell =` ``SPH:viscosity_length`` (default 0.05, ten sound crossings of
the support), and is floored at ``SPH:viscosity_alpha_min`` (default 0.5).
Particles start at the floor. The same coefficient is the shock measure of
the conduction cap below. Note that the limiter :math:`\xi_a` acts twice, in
the trigger and on :math:`Q`.

The floor is the viscosity of smooth flow. The reconstruction leaves a few
per cent of the velocity jump of a pair to :math:`Q` (gradient noise and the
first-order mid-point reconstruction), so the scheme is not inviscid in
smooth flow and the residual is damped at the floor's strength: the damping
of a linear sound wave is linear in the floor (about 2 per cent per period
at 32 particles per wavelength at the default, 4.5 at a floor of 1), and a
lower floor reduces the numerical viscosity of smooth vortices and extends
the inertial range of subsonic turbulence. The price is particle noise at
contact discontinuities (square test, high-contrast Kelvin-Helmholtz, the
contacts of shock tubes, the Evrard collapse), which a constant
:math:`\alpha` damps; shocks, cold discs and Galilean invariance do not
depend on the floor. The default of 0.5 is the compromise between the two;
0.1 adds visible noise in shear layers, 1 restores a constant viscosity.

Artificial conduction
---------------------

The conduction term is MAGMA2's (its eq. 24) with the signal speed

.. math::
   v^{\rm sig}_{ab} = \alpha_u\, |\tilde{\mathbf{v}}_a - \tilde{\mathbf{v}}_b|
   + \alpha_P \sqrt{\frac{2\, \max(0, |\Delta P_{\rm rec}| - f_0 \bar P)}
   {\rho_a + \rho_b}},

where the first term is the velocity-based, gravity-safe form
(:math:`\alpha_u = 0.05`) and the second (:math:`\alpha_P = 1`,
:math:`f_0 = 0.05`) acts on the pressure jump that the slope-limited
reconstruction of the thermal pressure does *not* remove: nothing across a
resolved pressure gradient (hydrostatic equilibrium), the full kernel-scale
pressure blip across an entropy jump or in a shock. The pair term is scaled
by the pressure-weighted mean of the two particles' coefficients
:math:`\alpha^D_a` (``DiffusionParameters`` in the snapshots), which grow at
``SPH:diffusion_beta`` :math:`H \nabla^2 u / \sqrt{u}` where :math:`u` has a
local minimum, decay towards ``SPH:diffusion_alpha_min`` over a signal
crossing time of the support (the sum of the particle's and its hottest
neighbour's sound speeds), and are capped by :math:`1 - (\alpha^{\rm
ngb}_{\max} - \alpha_{\min}) / (\alpha_{\max} - \alpha_{\min})`, the SPHENIX
limiter, with :math:`\alpha^{\rm ngb}_{\max}` the largest viscosity
coefficient of the particle (its current value) and its neighbours and
:math:`\alpha_{\min}` the smaller of ``SPH:viscosity_alpha_min`` and 0.5.
The cap reads the viscosity coefficient before the floor of the force loop
is applied, so that raising the viscosity floor does not weaken it.

With ``SPH:diffusion_alpha_min`` at its default of 1 the coefficient is this
cap alone: full conduction wherever the gas is not viscous, none in shocks
and around a particle that a feedback event has just heated (the feedback
hook raises its :math:`\alpha_a` to the maximum). ``SPH:diffusion_alpha_min:
0`` gives SPHENIX's behaviour, conduction only where the Laplacian source has
switched it on.

Time step
---------

Each particle takes

.. math::
   \Delta t = C_{\rm CFL}\, \min\!\left(\sqrt{\frac{2 H_a}{|\mathbf{a}_a|}},\;
   \frac{H_a}{c^{\max}_a + 0.6\,\alpha_{\max}\,(c^{\max}_a + 2 \tilde\mu_a)}
   \right),

with :math:`H_a` the kernel support, :math:`c^{\max}_a` the largest sound
speed of the particle and its neighbours, :math:`\alpha_{\max} = 1` the
bound of the viscosity coefficient (which reaches it within a step of a
shock forming, before the particle's next time-step computation) and
:math:`\tilde\mu_a` the largest softened approach velocity over the
particle's pairs. SWIFT's criteria are written with the kernel support
:math:`H`, MAGMA2's with :math:`h = H/2`, so the recommended
``SPH:CFL_condition: 0.2`` is MAGMA2's :math:`C = 0.4` and SWIFT's generic
0.1 is its 0.2. At 0.2 the errors of the scheme-comparison suite are set by
the resolution, not by the time step, and the step count equals that of
SPHENIX at its recommended 0.1; at 0.3 shocks degrade by several to tens of
per cent and at 0.4 particles collapse onto each other. The
hottest-neighbour sound speed in :math:`c^{\max}_a` is what keeps the energy
error of a hot blast at :math:`10^{-3}` rather than :math:`10^{-1}`; the
cheaper forms of the signal speed take fewer steps at the same
:math:`C_{\rm CFL}` but need the same number at equal accuracy, and the
time-step limiter does not repair the energy loss.

Floors, feedback and sub-grid hooks, cosmology
----------------------------------------------

The force loop uses the pressure including the pressure floor. The
conduction terms, their reconstruction gradient, the pressure residual of
the signal speed and the decay speed of the conduction coefficient use the
thermal pressure :math:`\rho u (\gamma - 1)` without the floor, so that the
floor does not drive conduction at its boundary; the pressure-weighted mean
of the two coefficients uses the floored pressure. The entropy floor and the
minimal internal energy are applied as in the other schemes.

The feedback hooks are those of SPHENIX. The velocity-kick correction of
kinetic feedback raises the particle's signal velocity :math:`v_{\rm sig}`
by :math:`\beta\,\Delta v`. The diffusive feedback reset sets the viscosity
coefficient to its maximum and the conduction coefficient to zero until the
particle's next force preparation; the raised coefficient, through the
conduction cap, then keeps the conduction of the particle and its neighbours
off until it has decayed, about ten sound-crossing times of the kernel
support, whatever the viscosity floor. ``hydro_set_viscosity_alpha()`` sets
the coefficient directly. The velocity divergence used by the GEAR star
formation and sink models is the trace of the matrix velocity gradient
recorded at the last force preparation; it is zero for particles whose
correction matrix could not be inverted, while particles capped at ``h_max``
keep theirs.

Cosmological runs are supported: the Hubble flow enters the approach test,
:math:`\mu_a`, the viscous heating, the conduction signal speed, the velocity
limiter and the divergence seen by the shear limiter, the shock-presence sum
and the :math:`\alpha_a` trigger, and the adiabatic :math:`P\,dV` term uses
the peculiar velocity only.

Snapshot output
---------------

Besides the standard fields, the scheme writes per particle:
``GradientsXVelocities``, ``GradientsYVelocities``, ``GradientsZVelocities``
and ``GradientsInternalEnergies`` (the matrix gradients, comoving),
``FallbackFlags`` (bit 0: C-matrix not invertible, bit 1: :math:`h` near
``h_max``, both meaning standard SPH gradients were used; bit 2: the inverse
was regularised but the gradient functions were still used),
``GradientFallbackPairs`` (pairs that used kernel gradients in the last force
loop), ``ConvergenceFraction``, ``ViscosityLimiter`` (the Cullen & Dehnen
:math:`\xi_a`), ``DiffusionParameters`` (:math:`\alpha^D_a`),
``ViscosityParameters`` (the per-particle :math:`\alpha_a`; the names are
SPHENIX's), ``VelocityDivergences`` (the trace of the matrix velocity
gradient, comoving, without the Hubble flow) and
``LaplacianInternalEnergies`` (the Laplacian estimate of the last gradient
loop). After the first step a healthy run has ``FallbackFlags`` equal to 0
for essentially all particles and a mean ``GradientFallbackPairs`` well
below 1; in the initial snapshot, written before the first gradient loop,
every particle carries bit 0 and ``ConvergenceFraction`` is 0. The
scheme-comparison suite reports both fallback fractions in its summary
table. The ``HydroScheme`` group records every constant and parameter of the
dissipation terms (``Alpha viscosity``, ``Beta viscosity``,
``Epsilon viscosity``, ``Limiter eta_crit``, ``Limiter width``,
``Viscosity limiter floor``, ``Viscosity limiter Mach``,
``Viscosity boost dead zone (noise units)``, ``Alpha viscosity (min)``,
``Viscosity decay length``, ``Gradient max condition number``,
``Gradient cos angle limit``, ``Alpha diffusion``,
``Alpha diffusion (pressure residual)``, ``Pressure residual threshold``,
``Beta diffusion``, ``Alpha diffusion (min)``).

Known limitations
-----------------

+ Adaptive softening is not implemented (configuring with
  ``--with-adaptive-softening`` fails to compile).
+ Initial conditions holding entropies instead of internal energies are not
  supported: the scheme has no conversion for them and their dissipation
  coefficients would not be initialised.
+ The reconstruction is linear; together with the gradient noise this
  leaves a few per cent of the velocity jump to the viscosity in smooth
  flow, so a linear sound wave is damped by about 2 per cent per period at
  32 particles per wavelength with the default floor of the viscosity
  coefficient (``SoundWave_3D`` and ``WaveDamping`` in the scheme-comparison
  suite).
+ The matrix correction makes difference gradients linearly exact, but the
  pair operator :math:`\mathbf{G}_a` does not sum to zero over the
  neighbours, so on disordered particles the residual pressure force at
  constant pressure is about 1.5 times that of plain SPH. This is inherent
  to the formulation.
+ Angular momentum is conserved only approximately.
+ Particles at ``h_max`` and particles whose correction matrix cannot be
  inverted use plain SPH without reconstruction.
+ The scheme is not hand-vectorised (``--enable-hand-vec`` applies to
  GADGET-2 only).
+ Three loops over the neighbours, a 3x3 inversion per particle and the
  reconstruction in every force pair make a step about 2.5 to 3 times the
  cost of a SPHENIX step at the same neighbour number, and the recommended
  neighbour number is larger than SPHENIX's.
+ MHD, radiative transfer and the GIZMO-style Riemann options have not been
  tested with this scheme.

Relation to MAGMA2
------------------

Kept from Rosswog (2020): the correction matrix and gradient functions, the
mid-point reconstruction with the van Leer limiter and the distance cut-off
(its eqs. 14-23, with the lengths converted to SWIFT's :math:`h`), the MI1
and MI2 equations of motion, :math:`\beta = 2`, :math:`\epsilon = 0.1`, the
conduction term with its velocity-based signal speed and
:math:`\alpha_u = 0.05`, and the two time-step criteria.

Different: the reconstruction is linear, not quadratic; :math:`\mu_a` is
written in SWIFT's :math:`h` while the paper's kernels have a support of
:math:`2h`, so at the same kernel support :math:`\alpha = 1`,
:math:`\beta = 2` act as the paper's 0.91 and 1.66 with the quintic spline
(0.82 and 1.33 with the Wendland C6); the viscosity coefficient is
time-dependent with the Cullen & Dehnen shear limiter, its Mach threshold,
dead zone and floor, instead of a constant :math:`\alpha = 1`; the
reconstruction cut-off is scaled by the convergence fraction; :math:`Q` is
gated to approaching pairs with positive heating; the conduction has the
pressure-residual term and a per-particle coefficient with the viscosity cap
and the feedback hook, so it is off in shocks where the paper's is on; MI3
is the default formulation; the time step uses the neighbour-maximum sound
speed and SWIFT's leapfrog with individual time steps and the Durier & Dalla
Vecchia limiter instead of a global TVD Runge-Kutta step. The paper uses the
Wendland C6 kernel with 300 neighbours (:math:`\eta = 1.70` in SWIFT's
convention).

The closest run-time approximation to the paper is ``fuse-MI2`` with
``SPH:viscosity_alpha_min: 1`` and ``SPH:viscosity_limiter_floor: 1``; the
pressure-residual conduction term and the conduction cap are compile-time
and remain.

Examples
--------

The scheme is exercised by ``examples/HydroTests/SchemeComparison``
(``run_suite.sh``, which builds MI1, MI2 and MI3 beside SPHENIX from the same
tree and runs the suite's tests with identical initial conditions) and by
the individual hydro tests, in particular those added for the scheme's
dissipation switches: ``KeplerianRing_CullenDehnen`` (shear limiter and Mach
threshold), ``KeplerianRing`` in 2D (a cold Mach-700 disc, the dead zone),
``ShearingShock_3D`` (a shock seen through strong shear),
``ThermalDiffusion_2D`` (pressure-residual conduction at a contact),
``SoundWave_3D`` and ``TaylorGreenVortex_2D`` (numerical dissipation in
smooth flow), ``StrongBlastWave_3D`` (section 3.4.3 of Rosswog 2020),
``YeeVortex_2D`` (order of convergence) and ``DrivenTurbulence_3D``. In each
case run the example with ``-P SPH:resolution_eta:1.5 -P SPH:CFL_condition:0.2``
on top of its parameter file, or edit the file.

What to expect at the recommended configuration: Sod and Sedov profiles at
least as sharp as SPHENIX's with a smaller velocity error; the square test
keeps its corners (MI2/MI3) or becomes a diamond (MI1); the Gresho vortex,
the Cullen & Dehnen ring and the cold 2D disc survive with the shear
limiter and spread within a few orbits without it; the Yee vortex converges
at first order in :math:`L_1(\rho)`.

References
----------

+ S. Rosswog, "The Lagrangian hydrodynamics code MAGMA2", MNRAS 498, 4230
  (2020), `arXiv:1911.13093 <https://arxiv.org/abs/1911.13093>`_: the
  gradient functions, the MI1 and MI2 formulations, the slope-limited
  reconstruction and the dissipation terms.
+ S. Rosswog, "Boosting the accuracy of SPH techniques: Newtonian and
  special-relativistic tests", MNRAS 448, 3628 (2015): the matrix-inversion
  gradients.
+ L. Cullen & W. Dehnen, "Inviscid SPH", MNRAS 408, 669 (2010),
  `arXiv:1006.1524 <https://arxiv.org/abs/1006.1524>`_: the shear limiter
  and the per-particle viscosity coefficient.
+ N. Frontiere, C. D. Raskin & J. M. Owen, "CRKSPH", J. Comp. Phys. 332, 160
  (2017), `arXiv:1605.00725 <https://arxiv.org/abs/1605.00725>`_: the
  van Leer limiter of the reconstruction.
+ D. J. Price, "Modelling discontinuities and Kelvin-Helmholtz
  instabilities in SPH", J. Comp. Phys. 227, 10040 (2008): the
  pressure-jump conduction signal speed.
+ J. Borrow, M. Schaller, R. G. Bower & J. Schaye, "SPHENIX", MNRAS 511,
  2367 (2022): the per-particle conduction coefficient and its viscosity
  cap, the feedback reset.
+ W. Dehnen & H. Aly, "Improving convergence in SPH simulations without
  pairing instability", MNRAS 425, 1068 (2012): kernel choice and
  neighbour numbers.
