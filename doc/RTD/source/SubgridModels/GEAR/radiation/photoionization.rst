.. GEAR sub-grid model HII photoionization
   Darwin Roduit, 24th September 2026

.. _gear_radiation_hii:

HII photoionization
=====================

A young, hot star ionizes and heats the gas around it, carving out an HII region. GEAR models this as a Strömgren (Stromgren)-sphere-like budget: each star is given an ionizing photon rate (:math:`Q_\mathrm{H}`, read from the radiation table), and it spends this budget on the gas particles around it, closest first.

A gas particle is eligible to be ionized if it is cold (:math:`T \leq 1.01 \times 10^4` K) and dense enough (physical density above ``GEARFeedback:HII_min_density_Hpcm3``). Once ionized, a particle is held at a metallicity-dependent temperature, a fit to the mean temperature of ionized gas in Cloudy photoionization models: :math:`T = 17\,255\,\mathrm{K} / [1 + (Z/0.78\,Z_\odot)^{0.683}]`. It is valid for gas densities of 1 to :math:`10^6` hydrogen atoms per cm\ :sup:`3` and does not depend on the ionizing photon rate. It falls from 17,255 K at zero metallicity, through :math:`10^4` K around :math:`Z \approx 0.49\,Z_\odot`, to about 7,900 K at solar metallicity, so a metal-poor particle is held hotter than a metal-rich one. The Cloudy models stop at :math:`2\,Z_\odot`: above that metallicity the temperature stays at its :math:`2\,Z_\odot` value, about 5,950 K.

Claiming a fresh particle costs its remaining neutral hydrogen content, plus a maintenance reserve sized to the interval until the star's next pass; this reserve is what makes the region's growth implicit and numerically stable even when that interval is much longer than the local recombination time. A particle stays ionized as long as the star can afford its recombination losses every pass, computed from the case-B recombination coefficient (Hui and Gnedin 1997, a fit accurate to 0.7% from 1 K to :math:`10^9` K) evaluated at the held temperature above. When the budget of a cone pays the upkeep of a held particle only in part, the particle is renewed with probability paid/owed. A particle that loses the draw ends its ionization tag at once (cooling clears the flag on its next call). So a particle that costs more upkeep than the cone emits does not stay ionized for ever, and the ionized mass is the Strömgren mass on average when the gas recombination time is short compared with the pass interval.

When a star's budget cannot fully afford its outermost (boundary) particle, ``GEARFeedback:HII_deterministic_boundary_ionization`` decides what happens: probabilistically (the default) or deterministically (always ionize it for the photons left, which over-ionizes on average). In the probabilistic case the particle is ionized with probability budget/cost, which keeps the ionized mass unbiased on average. A budget never goes below zero. Photons a pass leaves unspent escape, except after a stop at the covered radius (see below). A boundary particle that is not ionized is the ionization front: it absorbs the rest of the budget and the star stops spending in that direction for this pass (Hopkins et al. 2018, Appendix E). The draw applies to all gas the cone cannot afford (in the default spherical mode the one cone is the whole star; with ``HII_angular_nside`` > 0 it is one angular sector), including gas that recombines faster than the cone emits. A cone whose Strömgren mass is below one particle then ionizes a particle now and then, and the ionized mass is the Strömgren mass on average. The average holds when the gas recombination time is short compared with the pass interval ``HII_rebuild_time_Myr``. When it is longer, a cone below one particle pays the neutral hydrogen again at each re-claim and holds less than its Strömgren mass.

The star's search for gas to ionize is bounded by ``Stars:HII_max_search_radius`` (comoving), with automatic radius expansion and retry if a single pass does not reach every eligible particle. A pass whose search finds nothing more ends at the first of four limits: the expansion tries are used up, the radius reaches ``HII_max_search_radius``, the radius reaches the covered radius, or a star that already holds ionized gas has had one empty expansion. An expansion that reaches gas another star holds is not empty, so a star whose region lies inside the regions of other stars searches past them. The covered radius is the radius inside which the pass visits every cell that held gas at the last tree rebuild. A pass that stops there asks for a wider tree and keeps its unspent photons for the star's next pass, if the tree reach (the covered radius set by the last tree rebuild) grew since the star's last such stop. Otherwise, or with ``HII_carry_photons_at_coverage_stop`` set to 0, those photons count as escaped. A build with ``--enable-debugging-checks`` reports the stops in the step log (grep for ``HII coverage stops``, ``HII one-probe stops`` and ``HII tries or ceiling stops``). These counts are cumulative over the run and start again from zero at a restart. This search geometry is parsed whenever the build compiles the HII channel (the default of ``--with-subgrid-radiation``), and ``HII_max_search_radius`` has no default: a run with photoionization on must set it, a run with it off need not.

Optionally, a star's ionizing budget can be split across several independent angular sectors (a HEALPix tessellation, ``GEARFeedback:HII_angular_nside``), so that one heavily-illuminated direction cannot starve another. By default each star's sectors are turned by a random rotation fixed by the star's ID (``GEARFeedback:HII_random_cone_frame_per_star``), so the sectors of different stars are not aligned with each other or with the box axes. ``GEARFeedback:HII_cone_frame_redraw_period`` makes each star draw a new rotation every N of its own passes.

By default, an ionized particle is simply flagged and held at its floor temperature by the cooling module until its tag expires. Setting ``GEARFeedback:HII_couple_ionization_rate`` instead derives a physically motivated, distance-dependent photoionization rate coefficient (:math:`\Gamma_\mathrm{HI} = \sigma_\mathrm{HI} \times` ionizing flux, with :math:`\sigma_\mathrm{HI} = 6.3 \times 10^{-18}\,\mathrm{cm}^2` at the Lyman limit, Osterbrock and Ferland 2006) and feeds it into the radiative-transfer rate fields of the cooling library, Grackle or geajay, every step, instead of the instant flag-and-floor scheme. This requires a Grackle or geajay mode of 1 or higher and runs on one MPI rank only: SWIFT stops at start-up on more ranks. The mean photon energy above the Lyman limit is held in erg, since its absolute per-particle value underflows float precision in internal units.

**HII photoionization needs a species network.** With ``GEARFeedback:with_photoionization`` on and ``GrackleCooling:primordial_chemistry`` set to 0 in a build of ``grackle_1`` or higher, SWIFT stops at start-up. The tabulated solve does not write the species back, so the neutral hydrogen of gas that leaves an HII region would stay at zero. Set ``primordial_chemistry`` to 1 or higher, or build ``grackle_0`` to run with the tabulated solve. The same holds for geajay, with ``GeajayCooling:primordial_chemistry_network`` and the build ``geajay_0``.

All stars rebuild their HII regions at the same times: the ends of the steps of the largest time bin whose step does not exceed ``GEARFeedback:HII_rebuild_time_Myr``. The interval between two rebuilds is thus between half the rebuild time and the rebuild time. A star with an HII region has a timestep in that bin or below, so it is active at every rebuild. A smaller rebuild time forces smaller, more numerous steps. A star that misses a rebuild time rebuilds at the end of its first step that ends twice the rebuild time or more after its last pass.

Configuring and compiling
--------------------------

See :ref:`gear_radiation` for how to configure and build this channel.

Model parameters
------------------

* ``with_photoionization``: master switch. 1 turns the channel on, 0 (default) leaves it off.
* ``HII_min_density_Hpcm3``: minimum physical gas density (nucleons/cm^3: the density divided by the proton mass) for a particle to be eligible for ionization. Default: 1. The default is tuned for cosmological runs, where it keeps diffuse gas that is not part of a neutral cloud out of the budget; a lower-density idealised box (a uniform test box, for instance) needs a lower value, or nothing is ever ionized. The shipped ``StromgrenSphere`` example sets it to 0.01.
* ``HII_max_age_Myr``: age above which a star stops doing photoionization. Default: 20.
* ``HII_rebuild_time_Myr``: sets the interval between HII budget rebuilds, see above. A zero or negative value rebuilds at every step of the star instead. Default: 0.1. A long interval under-fills the region between two rebuilds, so the front comes out too small.
* ``HII_rebuild_floor_Myr``: the interval whose photons a first pass issues ahead when the star is younger than this interval, in practice at age 0. This holds for a star of the initial conditions and for every star when ``HII_rebuild_time_Myr`` is zero or negative; a newborn star with a positive rebuild time first passes at about one cadence of age and issues the photons since birth (each later pass issues the photons emitted since the age already covered, so every instant is counted once). It is also the star timestep when ``HII_rebuild_time_Myr`` is zero or negative. Must be positive, and at most ``HII_rebuild_time_Myr`` if that is positive: the run stops at start-up otherwise. Default: 1e-4.
* ``HII_angular_nside``: HEALPix splitting of the ionizing budget. 0 (default) is spherical, one shared budget; N >= 1 gives :math:`12 N^2` angular pixels. N > 0 requires building with ``--with-chealpix``, and the resulting pixel count must fit the build's ``--with-number-of-hii-angular-pixels`` (default 12, i.e. N <= 1).
* ``HII_random_cone_frame_per_star``: 1 (default) turns the angular pixels of each star by a random rotation fixed by its ID, 0 keeps them on the box axes. This removes the alignment of the pixels between stars; the shape of a single region changes little. Ignored for ``HII_angular_nside`` 0.
* ``HII_cone_frame_redraw_period``: used only with ``HII_random_cone_frame_per_star`` 1. N > 0 draws a new rotation for each star every N of its own passes; 0 (default) keeps one rotation for the star's life.
* ``HII_carry_photons_at_coverage_stop``: 1 (default) keeps the unspent photons of a pass stopped at the covered radius for the star's next pass, if the tree reach grew since the star's last such stop. 0 counts them as escaped.
* ``HII_deterministic_boundary_ionization``: 0 (default, probabilistic) or 1 (deterministic) treatment of the boundary particle described above.
* ``HII_couple_ionization_rate``: rate-couple the photoionization rate into the cooling library instead of the default flag-and-floor scheme. 0 (default) or 1. Requires ``--with-cooling=grackle_1`` or ``geajay_1``, or higher, and one MPI rank; it turns on the radiative-transfer rates of the library internally. With geajay, the two helium rates ``GeajayCooling:rt_hei_ionisation_rate_per_s`` and ``rt_heii_ionisation_rate_per_s`` must be 0, else the run stops.

Four further parameters, in the ``Stars`` section, control the search geometry and are parsed whenever the build compiles the HII channel:

* ``HII_max_search_radius``: maximum search radius a star extends to look for gas to ionize, in comoving internal units (physical reach = ``a`` times this value). Mandatory, with no default, when ``with_photoionization`` is 1; optional otherwise. This is a hard cap, not just a starting value for the expansion below: if the true Strömgren radius would need a larger search, the region simply stops growing at this radius, and gas beyond it is never ionized, with no error. Raise it if you expect a physically larger HII region than the cap allows.
* ``HII_max_retry_full_buffer``: number of full-buffer retries, at a fixed search radius, allowed per search pass. Default: 10.
* ``HII_max_radius_expansion_tries``: number of times the search radius is allowed to expand within one pass. Default: 5.
* ``HII_radius_expansion_factor``: growth factor applied to the search radius at each expansion try. Default: 1.1.

.. code:: YAML

   GEARFeedback:
     with_photoionization: 0                       # Master switch of the HII photoionization channel
     HII_min_density_Hpcm3: 1                       # Minimal density to consider a particle eligible for ionization (nucleons/cm^3). Lower this for a low-density idealised box, or nothing is ever ionized
     HII_max_age_Myr: 20                            # Age (Myr) at which stars stop doing photoionization
     HII_rebuild_time_Myr: 0.1                      # Upper bound (Myr) of the interval between HII budget rebuilds; zero or negative rebuilds every step
     HII_rebuild_floor_Myr: 1e-4                    # Budget interval (Myr) of a star's first pass; star timestep when HII_rebuild_time_Myr <= 0
     HII_angular_nside: 0                           # HEALPix splitting of the ionizing budget: 0 = spherical, N>=1 = 12*N^2 pixels
     HII_random_cone_frame_per_star: 1              # 1 = random rotation of each star's pixels, 0 = pixels on the box axes
     HII_cone_frame_redraw_period: 0                # N > 0 = new rotation every N passes of the star, 0 = one rotation for life
     HII_deterministic_boundary_ionization: 0       # 0 = probabilistic, 1 = deterministic boundary-particle treatment
     HII_carry_photons_at_coverage_stop: 1          # 1 = keep the photons of a pass stopped at the covered radius for the next pass, 0 = they escape
     HII_couple_ionization_rate: 0                  # Rate-couple into the RT fields of the cooling library instead of flag-and-floor

   Stars:
     HII_max_search_radius: 0.1                     # Maximal comoving search radius for gas to ionize
     HII_max_retry_full_buffer: 10                  # (Optional) Full-buffer retries per search pass (Default: 10)
     HII_max_radius_expansion_tries: 5               # (Optional) Search-radius expansion tries per pass (Default: 5)
     HII_radius_expansion_factor: 1.1                # (Optional) Growth factor per expansion try (Default: 1.1)

Compile-time constants
------------------------

``--with-number-of-hii-angular-pixels`` (default 12) caps the HEALPix pixel count ``HII_angular_nside`` may request; see above. Every star carries an array of this size, so a larger value costs memory per star.

Three ``-D`` flags, set via ``CFLAGS+="..." ./configure``, are for test and diagnostic setups, not production runs. The shipped ``Starbench``, ``ClumpSmith2021``, ``Hu2017`` and ``StromgrenSphereCosmo`` examples use them to build the idealised, two-state configuration their check scripts compare against:

* ``-DIONIZATION_FEEDBACK_DEBUG_NO_COOLING``: tagged gas never cools, so a tag never expires.
* ``-DIONIZATION_FEEDBACK_DEBUG_FIXED_IONIZED_TEMPERATURE_K=<K>``: holds every ionized particle at a fixed temperature regardless of metallicity, instead of the metallicity-dependent floor above.
* ``-DIONIZATION_FEEDBACK_DEBUG_FIXED_NEUTRAL_TEMPERATURE_K=<K>``: also pins neutral gas to a fixed temperature. Combined with the previous flag, this gives an idealised two-temperature medium.

Snapshot outputs
------------------

The gas and star fields this channel writes are documented on the :ref:`gear_output_hii` section of the :ref:`gear_output_fields` page.

References
-----------

- Hui and Gnedin (1997), MNRAS 292, 27, Appendix A: case-B recombination coefficient.
- Cloudy 25.00 photoionization models: the fit of the ionized gas temperature to the metallicity.
- Osterbrock and Ferland (2006): HI photoionization cross-section at the Lyman limit.
