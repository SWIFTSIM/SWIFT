.. GEAR sub-grid model interstellar radiation field

.. _gear_isrf:

Interstellar radiation field
============================

Young stars produce a local, non-ionizing ultraviolet radiation field that heats the gas through the photoelectric effect on dust grains and dissociates molecular hydrogen. The GEAR interstellar radiation field (ISRF) module follows this field in two bands:

- **PE**, 6 to 11.2 eV, which drives photoelectric heating on dust,
- **LW** (Lyman-Werner), 11.2 to 13.6 eV, which drives :math:`\mathrm{H}_2` photodissociation.

Each star carries a band luminosity interpolated from the radiation datasets of its yields table (``GEARFeedback:yields_table``), as a function of its mass, metallicity and age. The luminosity is deposited on the gas particles inside the star's SPH kernel. Every receiving gas particle then attenuates the field it sees by a dust extinction factor :math:`\exp(-\kappa_\mathrm{eff} \Sigma)`, with the column :math:`\Sigma = \rho \, \ell` built from the particle's own density and a path :math:`\ell` set by the receiver-side extinction mechanism (see below; by default, the star-to-particle separation). The dust opacity scales with the particle's metallicity, so a metal-free gas particle is not shielded.

Injection alone illuminates only the stars' immediate neighbourhoods. Optionally (``GEARFeedback:ISRF_propagation: 1``), the light of each star is instead handed from particle to particle by a packet-hop transport: the light travels as packets of energy from one gas particle to the next, reaches gas beyond the source kernels at a finite speed and is shadowed by the gas in between. This is the only transport scheme of the module. The terms of the transport are explained in :ref:`gear_isrf_glossary`.

The resulting per-particle field is handed to the cooling library, Grackle or geajay, every step. The Lyman-Werner band alone sets the :math:`\mathrm{H}_2` photodissociation rate (see :ref:`gear_isrf_h2`). Photoelectric heating uses a different field, the Habing field :math:`G_0`. The Habing band spans 6 to 13.6 eV, so :math:`G_0` sums the PE and Lyman-Werner band energies. Lyman-Werner energy therefore feeds photoelectric heating even without an :math:`\mathrm{H}_2` network, for instance with ``grackle_1``. A ``grackle_0`` build stops at start-up with the module on.

Working configurations are shipped in ``examples/SubgridTests/StellarFeedback/ISRF/``; each example directory carries its own README with its configure line, run command and check script.

Configuring and compiling
-------------------------

The module is part of the GEAR feedback model and is coupled to a cooling library, so a run needs at least:

.. code:: bash

   ./configure --with-feedback=GEAR --with-chemistry=GEAR_10 --with-stars=GEAR \
               --with-cooling=grackle_2 --with-grackle=$GRACKLE_ROOT

or, with the geajay library in place of Grackle:

.. code:: bash

   ./configure --with-feedback=GEAR --with-chemistry=GEAR_10 --with-stars=GEAR \
               --with-cooling=geajay_2 --with-geajay=$GEAJAY_ROOT

Give only one of ``--with-grackle`` and ``--with-geajay``: configure refuses both together.

For the packet-hop transport (see below), add the HEALPix library (``--with-chealpix=<path>``, which can need CFITSIO; see :doc:`the compilation instructions </GettingStarted/compiling_code>`) and, optionally, the number of reception slots:

.. code:: bash

   ./configure --with-feedback=GEAR --with-chemistry=GEAR_10 --with-stars=GEAR \
               --with-cooling=grackle_2 --with-grackle=$GRACKLE_ROOT \
               --with-chealpix=$CHEALPIX_ROOT --with-isrf-packet-slots=12

To keep the energy budgets of the transport and write them to the snapshot, add ``--enable-isrf-debugging-checks`` (off by default; it makes the particles larger and is independent of ``--enable-debugging-checks``; a restart file can only be resumed by a build with the same setting). Without it the snapshot has no ``Packet*`` field.

See :ref:`gear_radiation` for the per-band Grackle mode gating shared by every radiation channel (and why ``--with-subgrid=GEAR`` is the wrong shortcut here), and :ref:`gear_grackle_cooling` for the cooling module itself.

.. _gear_isrf_geajay:

**Running the ISRF with the geajay cooling.** The ISRF also runs with ``--with-cooling=geajay_N`` (``N`` from 0 to 4) and ``--with-geajay=<path>`` in place of Grackle. The field is the same: the sum of the PE and Lyman-Werner band energies in Habing units feeds the photoelectric heating and the dust chemistry, and the Lyman-Werner band alone feeds the :math:`\mathrm{H}_2` photodissociation rate. Points that differ from the Grackle cooling:

- The run-time key ``GeajayCooling:primordial_chemistry_network`` selects the species that the solver follows: ``tabulated``, ``H_He``, ``H_He_H2``, ``H_He_H2_D`` or ``H_He_H2_D_ions`` (or the numbers 0 to 4, in this order). It cannot exceed the mode chosen at configure time, which is also its default. :math:`\mathrm{H}_2` photodissociation acts only with ``H_He_H2`` or above.
- ``GEARFeedback:with_interstellar_radiation_field`` sets ``GeajayCooling:dust_model`` to ``basic``, whatever the parameter file says.
- ``GeajayCooling:isrf_from_field`` is not needed with the ISRF on: the cooling always reads the field of the particle. With ``background_mode`` other than ``per_band``, a nonzero value stops the run at start-up.
- **H2 self-shielding.** ``GeajayCooling:h2_self_shielding`` is required when the network tracks :math:`\mathrm{H}_2`, with or without the ISRF. It has no default. See :ref:`gear_isrf_h2_shielding`.
- **HII photoionization needs a species network.** With ``GEARFeedback:with_photoionization`` on and ``GeajayCooling:primordial_chemistry_network`` set to ``tabulated`` (0) in a build of mode 1 or higher, SWIFT stops at start-up. The tabulated solve does not write the species back, so the neutral hydrogen of gas that leaves an HII region would stay at zero. Use ``H_He`` or above, or build ``geajay_0`` to run with the tabulated network.

.. _gear_isrf_h2_shielding:

H2 self-shielding with geajay
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``GeajayCooling:h2_self_shielding`` takes one of these values:

- A length: ``kernel_radius`` (:math:`\gamma_K h`), ``kernel_diameter``, ``sobolev`` (:math:`\rho / |\nabla \rho|`, between :math:`h` / ``resolution_eta`` and :math:`\gamma_K h`), ``Jeans`` (local Jeans length) or ``hybrid_chimes``. One shielding factor acts on the background rate and on the light of the stars together. ``sobolev`` needs the ``isrf`` or the ``sobolev`` part of ``--with-subgrid-radiation`` and a hydro scheme with a gradient loop.
- ``none``: no :math:`\mathrm{H}_2` self-shielding. An illuminated cloud cannot keep its :math:`\mathrm{H}_2`. With the ISRF on, SWIFT prints a warning at start-up.
- ``transported_column_background_<length or none>``: the :math:`\mathrm{H}_2` column that the light packets carry shields the light of the stars, and the :math:`\mathrm{H}_2` lines absorb light on that path. The named length shields the background, because the packets carry no column for light from outside the box. It needs ``ISRF_propagation: 1`` and an :math:`\mathrm{H}_2` network. It does not work with Grackle.

The ``hybrid_chimes`` length is the larger of the thermal and the turbulent Jeans column of the gas, divided by its hydrogen density and capped at a proper length. As in geajay, the column is also limited to :math:`10^{24}\,\mathrm{cm}^{-2}`, and it fades towards :math:`3.1 \times 10^{15}\,\mathrm{cm}^{-2}` in hot gas, between :math:`10^4` and :math:`10^5` K. Its keys are in ``GeajayCooling``. If ``h2_self_shielding`` names another choice, a key below set to a value other than its default stops the run. The keys are:

- ``h2_hybrid_chimes_factor`` (default ``0.5``): factor applied to the Jeans column.
- ``h2_hybrid_chimes_turbulent_velocity_km_per_s`` (default ``6``): turbulent velocity dispersion.
- ``h2_hybrid_chimes_max_length_low_z_kpc`` (default ``50``) and ``h2_hybrid_chimes_max_length_high_z_kpc`` (default ``10``): cap of the length below and above the transition redshift.
- ``h2_hybrid_chimes_transition_redshift`` (default ``7``).

``GEARFeedback:ISRF_cooling_field`` selects the field that the cooling reads. It acts with either cooling library; the forms ``own_transmission`` and ``log_mean_transmission`` need the transported column, hence geajay.

- ``kernel_mean``: the heating and the :math:`\mathrm{H}_2` rate use the mean field of the neighbours.
- ``own_field``: the particle's own light replaces the mean. This changes the :math:`\mathrm{H}_2` rate, the photoelectric heating and the Lyman-Werner photon output. It needs ``ISRF_propagation: 1``.
- ``own_transmission``: the heating uses the kernel mean. The :math:`\mathrm{H}_2` rate uses the kernel-mean Lyman-Werner energy times the particle's own :math:`\mathrm{H}_2` line transmission. It needs the transported column.
- ``log_mean_transmission``: as ``own_transmission``, with the log mean of the transmission of the lit neighbours. It needs the transported column and ``ISRF_packet_read_mean_time_Myr: 0``.

The default is ``own_transmission`` with the transported column, else ``kernel_mean``. With the transported column we recommend ``own_transmission``.

.. _gear_isrf_h2:

The H2 channel
--------------

Lyman-Werner photons dissociate :math:`\mathrm{H}_2`. The rate per molecule that the module hands to the cooling library is

.. math::

   k_\mathrm{diss} = \frac{\sigma_{\mathrm{H}_2}}{\bar E_\mathrm{LW}} \, c \, \rho \, u_\mathrm{LW},

with :math:`u_\mathrm{LW}` the Lyman-Werner energy per unit mass that the cooling reads (see ``ISRF_cooling_field`` above), :math:`\rho` the physical gas density, :math:`c` the speed of light and :math:`\sigma_{\mathrm{H}_2} / \bar E_\mathrm{LW} = 1.4425 \times 10^{-7}\,\mathrm{cm}^2\,\mathrm{erg}^{-1}`, the value for the `Draine (1978) <https://ui.adsabs.harvard.edu/abs/1978ApJS...36..595D>`_ field. The rate is zero unless the chemistry network tracks :math:`\mathrm{H}_2`: ``grackle_2``, ``grackle_3``, or a geajay network ``H_He_H2`` or above.

- **Spectrum of the stars.** A star with a spectrum harder or softer than the Draine field dissociates more or less per unit Lyman-Werner energy. If the yields table has the ``L_LW_dissociating`` datasets, each star carries its own factor on the dissociation rate. ``GEARFeedback:ISRF_LW_population_dissociation`` (default ``1``) switches this on. With ``0``, or with a table without these datasets, every star uses the Draine value (SWIFT warns at start-up for such a table). The factor changes only the dissociation rate, not :math:`G_0` or the dust absorption. A table with these datasets must carry the attribute ``h2_dissociation_reference``, and SWIFT stops if it differs from its own constant.
- **Self-shielding.** The lines of :math:`\mathrm{H}_2` absorb the light that would dissociate the molecules behind them. Both libraries multiply the rate by a shielding factor computed from a local :math:`\mathrm{H}_2` column, a number density times a length that you choose (``GrackleCooling:H2_self_shielding``, see :ref:`gear_isrf_grackle_coupling`, or ``GeajayCooling:h2_self_shielding``, see :ref:`gear_isrf_h2_shielding`). With geajay the column can instead travel with the light of the stars.

.. note::

   Grackle and geajay can shield differently for the same length. Both use the factor of `Wolcott-Green and Haiman (2019) <https://doi.org/10.1093/mnras/sty3280>`_. Grackle before version 3.4 gives it an :math:`\mathrm{H}_2` line width :math:`\sqrt{2}` times the thermal one, so it shields less, in cold gas mostly at columns near :math:`10^{15}` to :math:`10^{17}\,\mathrm{cm}^{-2}`. Version 3.4 and later use the thermal width. With ``Jeans``, every Grackle release up to 3.4.1 also uses twice the :math:`\mathrm{H}_2` column, so it shields more. geajay uses the thermal width and the actual column.

Switching the module on
-----------------------

A single parameter enables the module:

.. code:: YAML

   GEARFeedback:
     with_interstellar_radiation_field: 1   # Master switch of the ISRF module

This switch turns on both channels and forces on internally the cooling options they need, so you do not set those yourself. With Grackle these are the ISRF field, the dust chemistry, the photoelectric heating and, from ``grackle_2`` upwards, the radiative-transfer rate channel. With geajay these are the ISRF field, the basic dust model and, from ``geajay_2`` upwards, the radiative-transfer rate channel. The basic dust model turns on the photoelectric heating unless ``GeajayCooling:photoelectric_heating_model`` says otherwise; with ``none`` SWIFT warns.

With ``with_interstellar_radiation_field: 1`` and everything else left at its default, stars illuminate their own kernels, the receiving gas is shielded by its own dust column, and no transport takes place. This is enough for the photoelectric heating channel in a well-resolved interstellar medium, and it is the cheapest configuration.

Propagation
-----------

Set ``GEARFeedback:ISRF_propagation: 1`` to transport the light of the stars with the packet hop. The default, ``0``, adds the dose of a star to the gas inside its kernel at once.

A star splits its band luminosity into emission cones and hands each cone to the gas particles it reaches. Each gas particle gathers the light that reaches it in reception slots, which are cells of equal solid angle fixed in a rotated frame. Once per own time step the particle absorbs a part of the light in its dust and hands the rest to its downstream neighbours with a transmission cone :math:`W \max(0, \mu)^p`. The field that Grackle reads is the kernel mean of the light that the particle holds. The transport rides the time step of the gas: there is no separate radiation clock.

The transport also runs in cosmological boxes, see :ref:`gear_isrf_cosmology`.

The transport needs a yields table with the datasets ``MeanPhotonEnergyPE`` and ``Integrated_MeanPhotonEnergyPE`` in the ``Data/Radiation`` group (see :ref:`gear_radiation_tables`). SWIFT stops at start-up if one is missing. Without dust the light of gas at zero metallicity is never absorbed, so check the initial metallicity of the gas.

Light held by a gas particle with no downstream neighbour escapes and leaves the transport. A star counts the light that its emission cones send to no gas as escaped too. Light held by a gas particle that becomes a star, or that a sink swallows, leaves with it and is booked to that star or sink as removed. ``./configure --enable-isrf-debugging-checks`` keeps these energy budgets and writes them to the snapshot (see :ref:`gear_radiation`).

``GEARFeedback:ISRF_packet_light_speed`` (default ``cap`` with ``ISRF_propagation: 1``)
  Speed limit of the light. Leave the key out with ``ISRF_propagation: 0``: ``cap`` and ``fixed`` stop the run there. ``cap``: a share arrives no earlier than the separation divided by the limit speed, in the frame of the gas. The light still moves at most one kernel per gas step, so in a production run its speed is set by the gas time step and is typically far below :math:`c`; the limit speed is only a ceiling. ``fixed``: as ``cap``, and the time step of each gas particle is bounded by :math:`f_{\Delta t}\,a\,h / v`, so that the light can move at the limit speed, at the cost of many more steps. ``unlimited``: a share arrives at the next step of its receiver, and the light can move faster than :math:`c` (debugging only, SWIFT warns at start-up). With ``cap`` and ``fixed``, keep the star step at or below 16 gas steps: at 32 and 64 gas steps the light arrives in pulses, once per star step (17 to 31 gas steps were not tested). The pulse amplitude is 1.0 to 1.7 of the mean field at 32 and 64 gas steps. At 4, 8 and 16 gas steps no field ripple above about :math:`10^{-2}` of the mean was seen, within the sensitivity of the test (noise :math:`3\times10^{-3}`). These tests used one star. ``unlimited`` has no pulse.

``GEARFeedback:ISRF_packet_light_speed_fraction_of_c`` (default ``0.99``)
  Limit speed :math:`v` as a fraction of :math:`c`, in :math:`(0, 1]`. Read by ``cap`` and ``fixed``. With ``cap`` it only limits the arrival delay and does not set the speed of the light (see above). Raise it only to approach :math:`c` with ``fixed``; lower it to slow the light on purpose.

``GEARFeedback:ISRF_packet_light_speed_time_step_margin`` (default ``0.5``)
  Margin :math:`f_{\Delta t}` of the time step bound of ``fixed``, in :math:`(0, 1.69]`. Above about :math:`0.8` the bulk of the light lags behind the limit speed while its front keeps it.

``GEARFeedback:ISRF_packet_minimum_hop_speed_km_s`` (default ``0``, off)
  Only with ``cap``. Bounds the time step of each gas particle by :math:`a\,h / v_{\min}`, so that the light moves at about :math:`v_{\min}` (in km/s), since the hop length is the separation of the neighbour, up to the kernel radius. Production runs leave it off; it makes the steps shorter.

``GEARFeedback:ISRF_packet_cone_power`` (default ``4``)
  Power :math:`p \geq 1` of the transmission cone. A larger value gives a narrower beam and less lateral spread.

``GEARFeedback:ISRF_packet_read_mean_time_Myr`` (default ``0``)
  Time constant of a running mean of the field that a particle reads. ``0`` switches it off. Use a few typical time steps of the gas, converted to Myr, to smooth step-to-step noise of the field.

``GEARFeedback:ISRF_packet_octant_frame_angles_deg`` (default ``[24, 36, 66]``) and ``ISRF_packet_octant_frame_seed_offset`` (default ``0``)
  Rotation of the frame of the reception slots, in degrees about x, y and z, and the seed of an extra random rotation (``0``: none). The defaults avoid alignment of the slot boundaries with the axes of a box. Change them only to test that a result does not depend on the frame.

Test beams
~~~~~~~~~~

Three optional parameters inject a pulse of light without a star and set its geometry. They exist to validate the transport and are not meant for a production run.

``GEARFeedback:ISRF_packet_test_beam_1`` and ``GEARFeedback:ISRF_packet_test_beam_2`` (default: off)
  Each is a list of 11 numbers in internal units: the lower corner of a box (3), the upper corner of the box (3), the direction of the beam (3), and the energy given to each gas particle in the PE band and in the Lyman-Werner band (2). Every gas particle inside the box receives that energy once, at its first step, as light that travels along the direction (it is normalised). The pulse then propagates like any other light. A beam with zero energy in both bands is off. The energy is an energy, not a specific energy, in the internal energy unit of the run (internal mass unit times the square of the internal velocity unit). For example, with the units of the example parameter file (:math:`10^{10}\,\mathrm{M}_\odot`, 1 kpc, 1 km/s), one internal energy unit is :math:`1.988\times10^{53}` erg, so a pulse of :math:`10^{45}` erg in the PE band is written as :math:`10^{45} / 1.988\times10^{53} = 5.03\times10^{-9}`.

``GEARFeedback:ISRF_packet_test_beam_origin_distance_h`` (default ``1000``, valid range :math:`(0, 10^4]`)
  Distance, in smoothing lengths, of the origin of the beam behind each particle that receives it. A large value gives a collimated (parallel) beam: with 1000 the receivers at the kernel edge see the origin within 0.11 degrees of the beam direction. The value ``1`` gives a fan: the first hop then spreads over up to 63 degrees about the direction, and two beams that cross no longer add up. The hop path is a difference of two large distances in single precision, so the dust absorption of a hop loses accuracy at the top of the range.

The injected energy is in no budget, so a test adds it up from the parameters. SWIFT prints one message for each active beam, stops if an energy is negative, the direction is zero or the upper corner is not above the lower one, and stops if a beam is set with ``ISRF_propagation: 0``. In a cosmological run the corners are comoving coordinates.

.. _gear_isrf_cosmology:

Cosmological runs
~~~~~~~~~~~~~~~~~

The transport needs no extra parameter in a cosmological run: it reads the scale factor :math:`a` and the Hubble rate :math:`H` from the cosmology. A static box has :math:`H = 0`, so none of what follows applies to it.

Units.
  Positions, separations and smoothing lengths of the transport are comoving. The dust absorption, the time steps, the speed of light and the field that Grackle reads are physical. The optical depth of a hop is the dust absorption rate times the physical path, :math:`a` times the comoving one. The field handed to Grackle is a physical specific energy.

Light speed.
  ``ISRF_packet_light_speed_fraction_of_c`` sets a physical speed, so a share covers a comoving distance of :math:`v\,\Delta t / a` in a physical time :math:`\Delta t`. With ``fixed`` the bound on the time step uses the physical smoothing length :math:`a h`.

Redshift of the light in transit.
  Light loses energy to the expansion on its way. A band edge is fixed in physical energy, so the energy of a band falls, and the part of the Lyman-Werner light that drops below 11.2 eV enters the photoelectric band. The photon numbers change at their own rates. The loss of a hop grows with the physical path times :math:`H / c`: it is of the order of :math:`10^{-8}` for a 7 pc hop at :math:`z = 0` and of :math:`10^{-7}` at :math:`z = 9`.

Booking.
  The loss is taken once, when a share is booked at its receiver, and before the dust absorbs. The energy removed is booked as redshifted, not as absorbed, and the light that remains is what the dust sees. With the debugging option, the redshifted energy is a snapshot field of the gas (``PacketRedshiftedEnergies``). The photoelectric band gains light from the Lyman-Werner band, so its redshifted energy can be negative. Light that escapes (no downstream neighbour) is booked as escaped, as in a static box.

Accuracy.
  The shares are stored in single precision, so below :math:`z \approx 4` the loss of one hop is smaller than the rounding of a stored share, and the stored light carries it only on average. The budgets are in double precision and book the loss exactly. A check of the energy balance must allow for this rounding.

Which mode?
~~~~~~~~~~~

Use the default (no transport) when only the gas inside the source kernels matters, for instance for photoelectric heating in a well-resolved interstellar medium. Use ``ISRF_propagation: 1`` when the light must reach gas beyond the kernels of its stars, be shadowed by the gas in between, or arrive after a delay. The transport costs memory in every gas particle (see below). Measured on one fixture (32768 gas particles in a periodic box, one star, all gas in one time bin, 12 slots, one thread, Grackle cooling on), a step with the transport costs 1.21 times a step without it during the first steps (steps 2 to 8, 904 against 749 ms). The cost then grows as the light fills the box and is 3.92 times the cost without transport from step 40 on (2946 against 752 ms). The cost follows the number of pairs of a particle and a non-empty slot, so a run with many stars reaches this plateau at once, and a fixture with more expensive cooling shows a smaller ratio. Runs with MPI, with several time bins or with many stars were not measured. With ``ISRF_packet_light_speed: fixed``, or with ``ISRF_packet_minimum_hop_speed_km_s`` above 0, the time step of the gas is also bounded, which can make the run slower.

.. _gear_isrf_glossary:

Glossary
~~~~~~~~

Packet
  Energy of one band that travels from a source to a gas particle with one direction.
Emission cone
  Solid angle into which a star sends one share of its luminosity.
Reception slot
  One of a fixed number of cells of equal solid angle around a gas particle, fixed in a rotated frame. All light that arrives from one cell is merged into one packet.
Arrival bin, far cell
  Time cells of each slot. A near arrival bin is one time step wide. A far cell holds light that arrives later than the near bins.
Arrived light
  Light received by a particle since its last step.
Reservoir
  Light that waits beyond the arrival bins.
Downstream neighbour
  For one reception slot of a gas particle: a gas neighbour inside the smoothing kernel of the particle (distance below :math:`\gamma_K h`) that lies ahead of the direction of the slot, with the cosine of the angle to that direction above :math:`10^{-3}`. Only these neighbours receive light from that slot. A slot without one lets its light escape.
Kernel mean
  The mean of the field of the neighbours of a particle, weighted by mass times the smoothing kernel :math:`W(r/h)`, with the particle itself included. This is the field that Grackle reads.
Budget
  Snapshot fields that close the energy balance of a run (see :ref:`the packet fields <gear_output_isrf_packet>`).

Compile-time options
--------------------

``--with-isrf-packet-slots=<N>``
  Number of reception slots of each gas particle: 12 (default), 8, 16, 24 or 48. More slots keep the directions of incoming light apart better and cost memory in every gas particle. See :ref:`gear_radiation` for the shapes of the partitions.

``RADIATION_PACKET_BINS`` (default 8) and ``RADIATION_PACKET_FAR_CELLS`` (fixed at 2)
  Number of near arrival bins per slot, one time step wide, and of far arrival cells per slot, for light that arrives later. Set the first with ``CFLAGS="-DRADIATION_PACKET_BINS=<n>"`` at configure time, from 1 to 31. Each bin costs 20 bytes in every slot (the slot is rounded up to 8 bytes), so ``20 * slots`` bytes in every gas particle (240 bytes at 12 slots). Light that arrives beyond the near bins waits in the far cells and leaves late, which slows a beam. A hop of light needs about ``ceil(0.97 r_h / q) + s`` bins for its bulk, with ``q`` the distance that the light covers in one receiver step over the receiver smoothing length, ``r_h`` the smoothing length of the sender over that of the receiver and ``s`` the step ratio of the sender to the receiver. With 8 bins a ``fixed`` beam at 0.43 h per step keeps its one-bin speed when half of the gas is on half the step; slower light or a deeper step hierarchy needs more. In the ``fixed`` mode the code prints this demand at start-up, and a build with ``--enable-isrf-debugging-checks`` and a speed limit warns once at the first step in which more than 3 percent of the new light went to the far cells. A restart file of another number of bins cannot be resumed.

``--with-chealpix=<path>``
  Path of the HEALPix C library (https://healpix.sourceforge.io), needed for the emission cones of the stars. HEALPix can need CFITSIO. See :doc:`the compilation instructions </GettingStarted/compiling_code>`.

Memory
~~~~~~

The transport adds 304 bytes per reception slot to every gas particle at the default of 8 near arrival bins. With ``--enable-isrf-debugging-checks`` off (the default), a gas particle is 4256 bytes with 12 slots and 3040 bytes with 8 slots (``sizeof(struct part)`` of a GEAR build with ``grackle_2``); with the option on, the budget adds 96 bytes. The 16-slot build adds 1216 bytes to the 12-slot size. For example, :math:`10^7` gas particles need 43 GB for the particles alone with 12 slots and 30 GB with 8 slots, without the option. A snapshot can be large too, see :ref:`gear_output_isrf`.

Restart and MPI
---------------

A restart MUST use the same number of slots, near arrival bins, far cells and far scale (``RADIATION_PACKET_FAR_SCALE``), the same ``--with-subgrid-radiation`` selection, the same ``--enable-isrf-debugging-checks`` setting and the same number of MPI ranks as the run that wrote it. A file whose particles have another size stops at the particle block with the message ``Mismatched data length``. SWIFT does not detect a different far scale: the file reads without an error and the light is placed wrongly. Rerun from the initial conditions instead of resuming across versions.

The transport works with MPI: a star of a foreign rank hands its light to the local receivers. MPI support of the radiation model is still being tested, so check a multi-rank run against a single-rank one.

Limits
------

The light moves at most at the chosen speed in the frame of the gas, and no faster than :math:`c`. The transport is a hop between neighbouring gas particles, not a ray trace. Light that crosses a region of few particles spreads laterally by the transmission cone, and each reception slot merges all the light that arrives from one cell of directions into one packet with one direction.

.. _gear_isrf_grackle_coupling:

Grackle coupling
----------------

Three ``GrackleCooling`` parameters control how the field is turned into heating and dissociation rates. Their defaults are chosen for a run without the ISRF, so a new ISRF run should look at all three.

``GrackleCooling:H2_self_shielding``
  How :math:`\mathrm{H}_2` shields itself from the Lyman-Werner field. ``none`` means no shielding, ``kernel_radius`` sets the shielding column path to one kernel support radius, ``kernel_diameter`` to twice that, and ``Jeans`` uses Grackle's own local Jeans length. One factor acts on the background rate and on the light of the stars together. Any other value, also a number, stops SWIFT at start-up.

  The key is **required** when the module is on and ``primordial_chemistry`` is 2 or above. Elsewhere its default is ``none``. Choose ``Jeans`` unless you have a reason to prefer a kernel length; the shipped ``ISRFH2Photodissociation`` example sets ``Jeans``. With ``none``, the local Lyman-Werner rate dissociates molecular gas that a real cloud would keep, and SWIFT prints a warning at start-up.

``GrackleCooling:photoelectric_heating_efficiency`` (default ``constant``)
  Which photoelectric efficiency Grackle applies to the Habing field (the PE+Lyman-Werner sum described above): ``constant`` (a fixed efficiency of 0.05 with prefactor :math:`10^{-24}`, Wolfire et al. 1995 Eq. 1) or ``wolfire1995`` (the electron-density-dependent efficiency of the same paper, Eq. 2). ``wolfire1995`` needs free electrons, and Grackle in SWIFT has no cosmic rays to make them, so starlight hardly heats cold neutral gas: SWIFT warns at start-up. With geajay, cosmic rays supply the electrons (see :ref:`geajay_cooling`). None of the shipped ISRF examples override this: they run at the default, ``constant``.

Two further parameters are worth checking:

- ``GrackleCooling:local_dust_to_gas_ratio`` sets the dust content that the photoelectric rate is proportional to. A negative value uses Grackle's own default.
- ``GrackleCooling:RT_H2_dissociation_rate_cgs`` is a constant :math:`\mathrm{H}_2` dissociation rate for all gas. It is ignored while this module is on and :math:`\mathrm{H}_2` is tracked: the per-particle rate this module computes replaces it, zero included. Set it to ``0`` in an ISRF run. SWIFT warns if it is nonzero.

Receiver-side extinction
------------------------

The keys of this section act only with ``ISRF_propagation: 0``. With the transport on, the dust absorbs the light along the path of each hop, and ``ISRF_dust_extinction_path`` and its two sub-keys have no effect.

``GEARFeedback:ISRF_dust_extinction_path`` (default ``pair_separation``) selects the mechanism that sets the path length :math:`l` of the dust column each gas particle shields itself with. The column is :math:`\Sigma = \rho_j l`, with the receiver's own density.

``constant_kernel_path``
  :math:`l = R\,\gamma_K h_j`, with :math:`R` set by ``ISRF_dust_extinction_path_in_kernel_radii`` (default ``1.0``). :math:`R = 1` is one kernel support radius, the largest path the geometry admits, since the illuminating star sits inside the receiver's own kernel.

``pair_separation``
  :math:`l = r`, the star-to-particle separation of the pair being injected. It is the only mechanism that varies the attenuation across the kernel instead of applying one flat factor, and it is the default. Its kernel-weighted mean is :math:`5/12\,\gamma_K h` in the uniform optically thin limit, the value :math:`R = 5/12` of ``constant_kernel_path`` reproduces there.

``temperature_capped_jeans``
  :math:`l = \min(\lambda_J(\min(T, T_\mathrm{cap})), \gamma_K h_j)`, with :math:`T_\mathrm{cap}` set by ``ISRF_dust_extinction_jeans_temperature_cap_K`` (default ``40`` K). Safranek-Shrader et al. (2017), MNRAS 465, 885, Section 3.4, rank the temperature-capped Jeans length best of five local column estimators. The cap at one support radius is not optional: uncapped, the Jeans length is orders of magnitude too opaque in diffuse gas, since the extinction acts only inside the illuminating star's own kernel.

An unrecognised value is a fatal error, not a fallback. This parameter is independent of the :math:`\mathrm{H}_2` self-shielding length, since the two shield different processes.

Complete parameter list
-----------------------

The ISRF section of the ``GEARFeedback`` block, with every parameter at its default. ``ISRF_packet_light_speed`` is commented out because ``cap`` and ``fixed`` stop the run with ``ISRF_propagation: 0``:

.. code:: YAML

   GEARFeedback:
     with_interstellar_radiation_field: 0                    # Master switch of the ISRF module
     ISRF_propagation: 0                                     # Transport the light with the packet hop
     ISRF_LW_population_dissociation: 1                      # Each star dissociates H2 with the factor of its own spectrum
     ISRF_cooling_field: kernel_mean                         # Field the cooling reads; the default is own_transmission with the transported column
     ISRF_dust_extinction_path: pair_separation              # Receiver-side dust column path mechanism
     ISRF_dust_extinction_path_in_kernel_radii: 1.0          # Path R in kernel support radii, constant_kernel_path only
     ISRF_dust_extinction_jeans_temperature_cap_K: 40        # Jeans-length temperature cap, temperature_capped_jeans only
     ISRF_packet_light_speed_time_step_margin: 0.5           # Margin of the time step bound, ISRF_packet_light_speed fixed only
     # ISRF_packet_light_speed: cap                          # Speed limit of the light with ISRF_propagation 1: cap, fixed or unlimited
     ISRF_packet_light_speed_fraction_of_c: 0.99             # Limit speed as a fraction of c
     ISRF_packet_minimum_hop_speed_km_s: 0                   # Minimum hop speed of the light, cap only, 0 is off
     ISRF_packet_cone_power: 4                               # Power of the transmission cone
     ISRF_packet_read_mean_time_Myr: 0                       # Running mean time of the field read, 0 is off
     ISRF_packet_octant_frame_angles_deg: [24, 36, 66]       # Rotation of the frame of the reception slots
     ISRF_packet_octant_frame_seed_offset: 0                 # Seed of an extra random rotation of the frame

and the recommended ``GrackleCooling`` entries for an ISRF run tracking :math:`\mathrm{H}_2` (these are not Grackle's own defaults; see :ref:`gear_grackle_cooling` for the full block and its actual defaults):

.. code:: YAML

   GrackleCooling:
     H2_self_shielding: Jeans                     # Required in an ISRF run tracking H2
     photoelectric_heating_efficiency: constant   # constant or wolfire1995
     local_dust_to_gas_ratio: -1                  # -1 uses Grackle's own default
     RT_H2_dissociation_rate_cgs: 0               # Keep at 0 in an ISRF run

With geajay, set ``GeajayCooling:h2_self_shielding`` (required when :math:`\mathrm{H}_2` is tracked) and ``GeajayCooling:dust_to_gas_model`` (required with the ISRF on); neither has a default. With ``background_mode: grackle`` set ``GeajayCooling:isrf_habing`` too, although the solve reads the field of each particle in its place. Leave ``GeajayCooling:rt_h2_dissociation_rate_per_s`` at 0: like the Grackle key, it is ignored while this module is on and :math:`\mathrm{H}_2` is tracked.

Initial conditions
------------------

Three optional gas fields let an initial-conditions file seed the radiation field directly, for a test setup that starts with a field already in place rather than with a star that produces one. All three are singular, following SWIFT's convention that distinguishes input from output fields, and all three are for test and diagnostic use, not a normal production IC. With ``ISRF_propagation: 1`` the field is rewritten from the packet at every step.

.. list-table::
   :header-rows: 1
   :widths: 30 45 25

   * - Name
     - Description
     - Units
   * - ``PESpecificEnergy``
     - Initial specific PE-band energy
     - [U_L^2 U_T^{-2}]
   * - ``LWSpecificEnergy``
     - Initial specific Lyman-Werner-band energy
     - [U_L^2 U_T^{-2}]
   * - ``LWPhotonSpecificEnergy``
     - Initial Lyman-Werner-band photon-number moment, energy-equivalent at a fixed reference photon energy, not a photon count
     - [U_L^2 U_T^{-2}]

An initial-conditions file without any of them is unaffected: every field starts at zero. ``LWSpecificEnergy`` and ``LWPhotonSpecificEnergy`` are coupled at first init, per particle: on any particle where one of the two is zero and the other is not, SWIFT sets the zero one equal to the other, since a Lyman-Werner field with no accompanying photon moment is by definition at the reference photon energy. A particle with a nonzero ``LWSpecificEnergy`` therefore always carries a photon moment: to start with no photon moment, set ``LWSpecificEnergy`` to zero as well.

Snapshot outputs
------------------

The star and gas fields this channel writes are documented on the :ref:`gear_output_isrf` section of the :ref:`gear_output_fields` page. Only two gas fields are needed for an analysis: ``PESpecificEnergies`` and ``LWSpecificEnergies``. ``LWPhotonSpecificEnergies`` is the Lyman-Werner photon moment; no heating or dissociation rate reads it. The ``Packet*`` fields are energy budgets and diagnostics, written only by a build with ``--enable-isrf-debugging-checks``. Switch them off with the output selection of :ref:`Output_selection_label` to save space.
