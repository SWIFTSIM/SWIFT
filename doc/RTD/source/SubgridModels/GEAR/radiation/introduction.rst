.. GEAR sub-grid model radiation feedback
   Darwin Roduit, 24th September 2026

.. _gear_radiation:

Radiation feedback
===================

Young, massive stars couple to the surrounding gas through radiation long before their first supernova. GEAR models three separate channels of this coupling:

- **HII photoionization**: a star ionizes and heats the gas around it, mimicking a Strömgren (Stromgren) sphere.
- **Radiation pressure**: the star's bolometric light pushes on the dusty gas around it through momentum deposition.
- **Interstellar radiation field (ISRF)**: a non-ionizing ultraviolet field that heats dust (photoelectric heating) and dissociates :math:`\mathrm{H}_2` (Lyman-Werner), optionally transported away from the source by a packet hop.

This is a sub-grid coupling built into the GEAR feedback module. It is a different code path from the mesh-based radiative-transfer solver at :ref:`rt_GEAR` (``--with-rt=GEAR_N``): that solver replaces the hydro scheme with GIZMO-MFV and solves photon transport on the mesh, while the model on this page runs inside any ordinary GEAR feedback build and only moves energy and ionization state between a star and its SPH neighbours.

Every channel reads the star's photon output (an ionizing photon rate, a bolometric luminosity, band luminosities) from the ``Data/Radiation`` group of the stellar evolution table (``GEARFeedback:yields_table``), as a function of the star's mass, metallicity and age. See :ref:`gear_radiation_tables` for what this group must contain and how to get one. The three channels are otherwise independent: each is switched on by its own parameter, and you can run any combination of them.

.. warning::
   MPI support for this radiation model is work in progress. Test carefully before relying on a multi-rank run.

   A run of the FVPM chemistry with its positivity limiter (``GEARChemistry:use_positivity_limiter: 1``), the ``GEAR-mechanical_2`` feedback and this radiation on two ranks stopped with ``Link table overflow`` at the default ``Scheduler:links_per_tasks: 25``. Set ``Scheduler:links_per_tasks: 50`` in the parameter file for such runs.

.. list-table:: Switching a channel on
   :header-rows: 1
   :widths: 30 40 30

   * - Channel
     - Switch
     - Page
   * - HII photoionization
     - ``GEARFeedback:with_photoionization``
     - :ref:`gear_radiation_hii`
   * - Radiation pressure
     - ``GEARFeedback:with_radiation_pressure`` (with ``GEARFeedback:radiation_pressure_efficiency``)
     - :ref:`gear_radiation_pressure`
   * - Interstellar radiation field
     - ``GEARFeedback:with_interstellar_radiation_field``
     - :ref:`gear_isrf`

Limitations
-------------

- **No sub-cycling.** Radiation rides the star's or gas particle's own timestep; there is no separate, finer radiation clock. See "Timestep criteria" below.
- **Two ISRF bands only.** The ISRF module transports the PE (6.0 to 11.2 eV) and Lyman-Werner (11.2 to 13.6 eV) bands. Radiation pressure and HII photoionization instead use the star's bolometric luminosity and ionizing photon rate as single lumped quantities, not a spectrum: no channel resolves the field by wavelength outside the two ISRF bands.
- **H2 photodissociation needs Grackle mode 2 or 3, or geajay with the ``H_He_H2`` network or above.** Below that, the Lyman-Werner band is still computed, transported and written to snapshots, and it still contributes to photoelectric heating, but it does not dissociate :math:`\mathrm{H}_2`. See the Grackle cooling mode paragraph below and the geajay paragraph of :doc:`isrf`.
- **HII rate-coupling is H-only.** ``GEARFeedback:HII_couple_ionization_rate`` derives a per-particle HI photoionization rate; the HeI/HeII ionization rates Grackle also accepts stay at their separate, spatially-uniform ``GrackleCooling`` scalars.
- **No ray tracing or shadowing.** HII photoionization spends a star's photon budget on gas by distance (or, with ``HII_angular_nside``, by angular sector), not along a traced sightline. A particle the cone cannot afford is an ionization front and ends its cone for that pass, so the gas behind it is not ionized. Without ``ISRF_propagation``, the injected ISRF field only reaches gas inside the illuminating star's own SPH kernel; with it on, the field is carried by the packet hop at a limited speed, which shadows behind dense gas but is not a ray trace.

Configuring and compiling
--------------------------

The radiation model is part of the GEAR feedback module (``--with-feedback=GEAR``), so it is built whenever GEAR feedback is:

.. code:: bash

   ./configure --with-chemistry=GEAR_10 --with-feedback=GEAR \
               --with-cooling=grackle_0 --with-stars=GEAR --with-sink=GEAR \
               --with-star-formation=GEAR --with-tracers=GEAR \
               --with-kernel=wendland-C2 --with-grackle=path/to/grackle

With the ISRF on, ``grackle_0`` is not supported: use ``grackle_1`` or higher, or geajay (see the cooling mode paragraph below).

Radiation itself only needs ``--with-feedback=GEAR``, its matching ``--with-stars=GEAR`` (the ``Stars:HII_max_search_radius`` parameter and the HII search-radius machinery exist only in the GEAR stars particle, so no other stars module will compile against it). HII photoionization and the ISRF also need a Grackle cooling mode (``--with-cooling=grackle_N``, ``N`` chosen per the requirements below and in :ref:`gear_isrf`); radiation pressure and a build with no channel do not. ``--with-chemistry=GEAR_10`` is not itself required to build the model, but every metallicity-dependent term on this page (the HII temperature floor, the radiation-pressure opacities, the ISRF dust extinction) reads the particle's metallicity, so a non-GEAR chemistry model gives every particle ``Z=0`` and silently disables those terms. ``--with-sink=GEAR``, ``--with-star-formation=GEAR`` and ``--with-kernel=wendland-C2`` are not read by the radiation code at all: they come from the shipped examples' own full-simulation configure line, needed to form and evolve the stars that radiation then acts on, not required by the radiation channels themselves. ``--with-tracers=GEAR`` is read in exactly one place: radiation pressure's own momentum and kick diagnostics (described next). No other radiation channel touches the tracers module. This is why :ref:`gear_isrf`'s own configure line lists only five options, marked "at least": it is the radiation-only minimum, not a full production build.

**The GEAR tracers module is optional to build.** Every radiation channel compiles without ``--with-tracers=GEAR``: the HII ionization tag lives outside the tracers module, and none of the HII or ISRF snapshot fields are tracers-module fields, so none of them need ``--with-tracers`` (see :ref:`gear_output_hii` and :ref:`gear_output_isrf`). The one exception is radiation pressure's own diagnostic fields, ``CumulativeMomentumFromRadiationPressure`` and ``MaxKickVelocityFromRadiationPressure`` (see :ref:`gear_output_radiation_pressure`): those still live in the GEAR tracers module, so build with ``--with-tracers=GEAR`` if you want them. A run with photoionization switched on requires the ``Stars:HII_max_search_radius`` parameter in the YAML file (see :ref:`gear_radiation_hii`); a run with it off, or a build without the HII channel, does not need it.

**Choosing the compiled channels.** ``--with-subgrid-radiation`` selects which of the three channels a GEAR feedback build compiles: ``all`` (the default), ``none``, or a comma-separated list of ``rp`` (radiation pressure), ``hii`` (HII photoionization) and ``isrf`` (the local Lyman-Werner/PE field), e.g. ``--with-subgrid-radiation=hii,isrf``. The list may also name ``sobolev``: the density gradient of the gas for the Sobolev length of the geajay H2 self-shielding, which ``isrf`` includes, without the ISRF itself; it needs a geajay cooling mode and a hydro scheme with a gradient loop (Fuse included). A channel that is not compiled costs nothing at run time: its particle fields, its neighbour-loop work, its tasks and its snapshot fields are absent. The parameters of a channel that is not compiled, its ``with_`` switch included, are ignored with one start-up warning; they never stop the run. ``hii`` and ``isrf`` need a Grackle cooling mode or a geajay cooling mode, and ``isrf`` needs a hydro scheme with a gradient loop (SPHENIX, the default, does); configure stops if a requested channel lacks either. With the default ``all``, configure warns and drops a channel that the build cannot support: without Grackle or geajay cooling only ``rp`` is compiled, and with a hydro scheme that has no gradient loop ``isrf`` is dropped. Fuse drops ``isrf`` too, so the default ``all`` compiles no Sobolev length there: list ``sobolev`` to get it. With a geajay cooling mode the default ``all`` compiles ``hii`` and ``isrf`` too, and configure says so. The geajay cooling takes the ISRF and the HII rates as input and holds the HII-tagged gas at the ionized floor, as the Grackle cooling does. With photoionization on, a geajay build of mode 1 or higher stops at start-up if the run-time species network is 0, because the tabulated network does not write the species back: build ``geajay_0`` to run network 0. The start-up message "geajay radiation coupling" states whether each is on. An empty list, an unknown name, or ``--with-subgrid-radiation`` with another feedback model stops configure. A restart file can only be resumed by a build with the same selection.

**Choosing the number of reception slots.** ``--with-isrf-packet-slots=<N>`` sets how many reception slots each gas particle holds with ``ISRF_propagation: 1``: 12 (the default), 8, 16, 24 or 48. The slots are cells of equal solid angle of a partition of directions that is fixed in a rotated frame: for 12 the faces of a rhombic dodecahedron, for 8 the octants of the frame, for 16 the octants halved by the plane :math:`|x| = |y|` of the frame, for 24 the faces of a tetrakis hexahedron (each cube face cut by its two diagonals) and for 48 the faces of a disdyakis dodecahedron (those triangles halved again). More slots merge fewer directions of incoming light into one packet, and each one adds 272 bytes to every gas particle at the default of 8 near arrival bins. The snapshot fields ``PacketSlot*`` have one entry per slot. They are written only with ``--enable-isrf-debugging-checks`` (next paragraph), and a restart file can only be resumed by a build with the same number.

**Keeping the ISRF debugging data.** ``--enable-isrf-debugging-checks`` (macro ``SWIFT_DEBUG_CHECKS_ISRF``, off by default) keeps the data that only audits the packet transport and never feeds back into it: the cumulative energy and photon ledgers of the gas, star and sink particles, the counters of light arriving too early, the per-step diagnostic messages, and the debugging snapshot fields (``PacketAbsorbedEnergies`` and the other ``Packet*`` ledger fields). Without the option these members are not compiled, and the particles are smaller. The option is independent of ``--enable-debugging-checks``. A restart file can only be resumed by a build with the same setting of this option.

**The Grackle cooling mode gates the ISRF's two effects differently.** ``--with-cooling=grackle_N`` sets how many chemical species Grackle tracks (0: none, 1: H/He, 2: + :math:`\mathrm{H}_2`, 3: + D). HII photoionization and radiation pressure work at any mode. For the ISRF:

- photoelectric heating and dust chemistry are fed by the sum of the PE and Lyman-Werner band energies (the Habing field), at ``grackle_1`` or higher. SWIFT stops at start-up when the ISRF is on at ``grackle_0``, because that mode estimates no electron density for cold gas and the grain recombination term is NaN;
- :math:`\mathrm{H}_2` photodissociation is fed by the Lyman-Werner band alone, and only at ``grackle_2`` or ``grackle_3`` (or with a geajay network that tracks :math:`\mathrm{H}_2`), since :math:`\mathrm{H}_2` is untracked below that.

The ISRF needs ``grackle_1`` or higher with the official grackle-swift. So at ``grackle_1``, the Lyman-Werner band is still computed, transported and written to snapshots, and its energy still counts towards photoelectric heating through the Habing sum above. What is inert is only its own dedicated effect: it never dissociates :math:`\mathrm{H}_2` below mode 2, and SWIFT gives no start-up warning for this case. Rate-coupling the HII ionizing rate into Grackle (``GEARFeedback:HII_couple_ionization_rate``) requires ``grackle_1`` or higher.

**The** ``--with-subgrid=GEAR`` **and** ``--with-subgrid=GEAR-G3`` **shortcuts fix both the Grackle mode and the Jeans pressure floor** (:ref:`gear_pressure_floor`) as a pair, and configure rejects either shortcut combined with an explicit ``--with-cooling`` or ``--with-pressure-floor`` option. ``--with-subgrid=GEAR`` gives ``grackle_0`` with the pressure floor on. The ISRF needs ``grackle_1`` or higher with the official grackle-swift, so SWIFT stops at start-up if the ISRF is on at ``grackle_0``. ``--with-subgrid=GEAR-G3`` gives ``grackle_3`` with the pressure floor off. For both :math:`\mathrm{H}_2` photodissociation and the pressure floor, drop ``--with-subgrid`` and pass the individual options shown above, with ``--with-cooling=grackle_2`` or ``grackle_3`` plus ``--with-pressure-floor=GEAR`` (the individual ``--with-pressure-floor`` option defaults to ``none`` if left out, same as ``GEAR-G3``).

Running an example
-------------------

Each channel has its own worked examples under ``examples/SubgridTests/StellarFeedback/``, each with a README covering its own configure line, run command and check script. There is no radiation-specific command-line flag: SWIFT decides which channels run from the ``GEARFeedback:`` parameters in the table above, once the run itself has stars and feedback switched on. A minimal invocation, once the parameter file sets the channels you want, is:

.. code:: bash

   ./swift --hydro --self-gravity --stars --star-formation --feedback --cooling --threads=4 params.yml

The ``--gear`` shortcut expands to exactly ``--hydro --limiter --sync --self-gravity --stars --star-formation --cooling --feedback``; note that it does not add ``--sinks``, so a run that also wants sink particles needs that flag on top. Each shipped example's own ``run.sh`` adjusts the flag set to its own setup (some also drop gravity in favour of ``--external-gravity``, or leave out cooling to isolate one channel); see the example's README for the exact flags it uses.

- ``HIIRegions/Starbench`` is a good place to start with photoionization: a single ionizing source, checked against the STARBENCH D-type expansion solution of Bisbas et al. (2015). ``HIIRegions/StromgrenSphere`` is a simpler setup with the same geometry, but its own README states that it exists to exercise the search-radius/rebuild-cadence machinery rather than to reproduce a published result.
- ``RadiationPressure/RadiationPressureShellExpansion`` exercises the radiation-pressure channel on an expanding shell, checked against the analytic solution of Krumholz and Matzner (2009).
- ``ISRF/ISRFPhotoelectricHeating`` is the simplest ISRF setup: photoelectric heating from a single star, no propagation. If you specifically want to check :math:`\mathrm{H}_2` photodissociation, use ``ISRF/ISRFH2Photodissociation`` instead.

The full set under ``HIIRegions/`` and ``ISRF/`` covers more specific behaviour, one aspect per directory.

Timestep criteria
--------------------

A star with an HII region (younger than ``HII_max_age_Myr``) has its timestep bounded by ``GEARFeedback:HII_rebuild_time_Myr``, so it is active at every HII rebuild; see :ref:`gear_radiation_hii`. The other bounds of the star timestep are described in :ref:`gear_star_timestep`.

On the gas side, a particle generally rides its own hydrodynamic timestep: no radiation channel adds a general CFL-like bound to it. The exceptions are the ISRF's ``ISRF_packet_light_speed: fixed`` mode, where ``GEARFeedback:ISRF_packet_light_speed_time_step_margin`` sets a bound on the time step of every gas particle, and the optional ``GEARFeedback:ISRF_packet_minimum_hop_speed_km_s`` of the ``cap`` mode, which does the same (off by default); see :ref:`gear_isrf`. A gas particle freshly ionized or freshly illuminated is synced onto a shorter time bin on the step it is first touched, but this is a one-off wake-up, not sub-cycling: it then rides its own step like any other particle.

A wake-up like this one, from the time-step synchronization or from the :ref:`time-step limiter <time_step_limiter>`, can cut a long gas step short. The cooling solve of Grackle or geajay then also covers the time that no earlier solve covered. The species keep the result of the whole solve. The internal energy keeps only the share of the present step, because the kicks have already applied an energy change over the missed time. The solve uses the present gas state and radiation field for the whole interval. Gas that holds a rate-coupled HII tag (``GEARFeedback:HII_couple_ionization_rate``) gets no such extension: for a freshly claimed particle the ionizing light starts at the cut, and the extension would dilute its heating. There is no parameter to set.

Checking a run
----------------

At start-up SWIFT logs each channel's on/off state, and, when a channel is on, its main efficiency or margin value (grep the log for ``Photoionization``, ``Radiation pressure`` or ``Photo-electric heating``), so a switch left off by mistake shows up before the run gets far. To stop a production snapshot from carrying every radiation diagnostic field, select the fields you actually want with an output-selection file; see :ref:`Output_selection_label`. The full list of radiation snapshot fields is on the :ref:`gear_output_fields` page.
