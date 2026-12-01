.. Decaying dark matter
   Matthieu Schaller, December 2026

.. _decaying_dark_matter:

Decaying dark matter
====================

SWIFT can model cold dark matter that decays into dark radiation (massless,
non-interacting particles) at the background level, following the conventions
of the CLASS Boltzmann code. The model is activated by setting the two
parameters ``Cosmology:Omega_dcdmdr_0`` and ``Cosmology:Gamma_dcdm`` (see
:ref:`Parameters_cosmology`). The decaying species is part of the ordinary
dark matter particles (``PartType1`` and the background ``PartType2``); no new
particle type is introduced. Decaying dark matter requires the ``--cosmology``
run-time flag and the GSL library.

Background evolution
--------------------

With :math:`\rho_{\rm dcdm}` and :math:`\rho_{\rm dr}` the densities of the
decaying matter and of the dark radiation, the code solves

.. math::
   \dot{\rho}_{\rm dcdm} + 3H\rho_{\rm dcdm} = -\Gamma_{\rm dcdm}\rho_{\rm dcdm}, \qquad
   \dot{\rho}_{\rm dr} + 4H\rho_{\rm dr} = +\Gamma_{\rm dcdm}\rho_{\rm dcdm},

where :math:`\Gamma_{\rm dcdm}` is the decay rate, given in the parameter file
in km/s/Mpc (the same units as :math:`H_0`), and :math:`H` is the Hubble rate,
which itself contains both species. Writing the effective present-day density
parameters :math:`\Omega_{\rm dcdm}(a) \equiv \rho_{\rm dcdm}(a) a^3 /
\rho_{\rm crit,0}` and :math:`\Omega_{\rm dr}(a) \equiv \rho_{\rm dr}(a) a^4 /
\rho_{\rm crit,0}`, which are constant in the absence of decays, the expansion
rate reads

.. math::
   E^2(a) = \left(\Omega_{\rm cdm} + \Omega_{\rm b} + \Omega_{\rm dcdm}(a)\right) a^{-3}
   + \left(\Omega_{\rm r} + \Omega_\nu(a) + \Omega_{\rm dr}(a)\right) a^{-4}
   + \Omega_{\rm k} a^{-2} + \Omega_\Lambda(a).

The first equation integrates to :math:`\Omega_{\rm dcdm}(a) = \Omega_{\rm
dcdm, ini} \exp(-\Gamma_{\rm dcdm} t(a))`, with :math:`t(a)` the cosmic time.
The initial value :math:`\Omega_{\rm dcdm, ini}` is not a free parameter: it is
found by a root search such that :math:`\Omega_{\rm dcdm}(1) + \Omega_{\rm
dr}(1)` equals the user-provided ``Omega_dcdmdr_0``. The curvature is closed
with

.. math::
   \Omega_{\rm k} = 1 - \Omega_{\rm cdm} - \Omega_{\rm b} - \Omega_{\rm r}
   - \Omega_\Lambda - \Omega_{\nu,0} - \Omega_{\rm dcdm+dr,0}.

Note that ``Omega_cdm`` is the density parameter of the *stable* cold dark
matter only. The total matter density entering the expansion rate, the
start-up check against the initial conditions and the FOF linking length is
:math:`\Omega_{\rm cdm} + \Omega_{\rm b} + \Omega_{\rm dcdm}(a)`, which
decreases with time.

The two densities are integrated once at start-up from :math:`a = 10^{-5}`
(where the dark radiation density is still zero) to the present day and
tabulated on two grids in :math:`\log a`, one ending just before ``a_begin``
and one covering the simulation, up to :math:`\max(1, a_{\rm end})`. The
tables are rebuilt on restart.

Particle masses
---------------

The loss of matter is applied statistically: every dark matter particle, of
``PartType1`` or ``PartType2``, is treated as the same mixture of stable and
decaying dark matter. Each particle keeps its initial mass :math:`m_{\rm ini}`
as read from the initial conditions and, at every step where it is active, is
given the mass

.. math::
   m(a) = m_{\rm ini}\,\frac{\Omega_{\rm cdm} + \Omega_{\rm dcdm}(a)\;[+\Omega_{\rm b}]}
                         {\Omega_{\rm cdm} + \Omega_{\rm dcdm}(a_{\rm begin})\;[+\Omega_{\rm b}]},

with the baryon term included only in runs without hydrodynamics. This is done
by the ``dcdm_weight`` task, which runs after the first kick in the same way
as the ``neutrino_weight`` task of the :math:`\delta f` neutrino method. Only
the particles starting a time-step are updated, so particles on longer
time-steps lag behind the background by at most a fraction :math:`\Gamma_{\rm
dcdm}\,\Delta t\,\Omega_{\rm dcdm}/\Omega_{\rm m}` until their next kick. The
decay products are assumed to be homogeneous: their perturbations are
neglected, in the same way as the perturbations of photons and massless
neutrinos.

Initial conditions
------------------

The dark matter particle masses in the initial conditions must add up to the
*total* dark matter density at the starting redshift,

.. math::
   \sum_i m_i = \left(\Omega_{\rm cdm} + \Omega_{\rm dcdm}(a_{\rm begin})\right)
   \rho_{\rm crit,0} V,

plus the baryons for simulations without hydrodynamics, and *not* to the
present-day value ``Omega_dcdmdr_0`` or to :math:`\Omega_{\rm dcdm, ini}`.
SWIFT checks this on start-up and prints the value of :math:`\Omega_{\rm
dcdm}` it expects. The transfer functions used to generate the initial
conditions should come from a Boltzmann code implementing the same model, e.g.
CLASS with ``Omega_dcdmdr`` and ``Gamma_dcdm``, with the same decay rate and
present-day densities.

Interaction with other models
-----------------------------

* Massive neutrinos evolved as particles (see :ref:`neutrinos`) are unaffected
  by the decays: their masses are not rescaled and their :math:`\delta f`
  weights depend only on the neutrino background. Both models share the same
  expansion history.
* The neutrino linear response method weights the cold dark matter transfer
  function with the time-dependent dark matter fraction :math:`(\Omega_{\rm
  cdm} + \Omega_{\rm dcdm}(a)) / (\Omega_{\rm cdm} + \Omega_{\rm dcdm}(a) +
  \Omega_{\rm b})`. The transfer functions must then come from a Boltzmann run
  with the same decaying model, and the cold dark matter transfer function
  must describe the total (stable plus decaying) dark matter. In linear theory
  with adiabatic initial conditions both components have the same density
  contrast, so the ``cdm`` output of CLASS can be used.
* Zoom-in simulations are supported: the background particles decay in the
  same way as the high-resolution ones.

Output
------

The ``/Cosmology`` group of snapshots contains the additional attributes
``Omega_dcdmdr_0``, ``Omega_dcdm_0``, ``Omega_dr_0``, ``Gamma_dcdm [km/s/Mpc]``,
``Gamma_dcdm [internal units]`` and ``Omega_dcdm_ini``, which are constants,
and ``Omega_dcdm`` and ``Omega_dr``, which are the effective density
parameters at the scale-factor of the snapshot. As for all the other density
parameters, the attribute ``Omega_m`` is the present-day value, :math:`\Omega_{\rm
cdm} + \Omega_{\rm b} + \Omega_{\rm dcdm}(a=1)`, so that tools reading it as
a constant keep working. Note, however, that a standard :math:`\Lambda{\rm CDM}`
or :math:`w_0 w_a` cosmology object constructed from these numbers (e.g. by
``astropy``) cannot reproduce the expansion history of a decaying dark matter
model; the attributes ``Omega_dcdm_ini`` and ``Gamma_dcdm`` are provided so that
analysis tools can integrate the background equations themselves.
