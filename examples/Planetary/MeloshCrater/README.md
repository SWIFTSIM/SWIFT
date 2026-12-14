Melosh Acoustic Fluidisation Crater
-----------------------------------

NOTE: THIS EXAMPLE USES TILLOTSON GRANITE. SWITCH TO ANEOS GRANITE, AS USED BY
RAJSIC ET AL. (2024), BEFORE COMPARING RESULTS WITH THE PAPER.

A vertical impact of a granite sphere (radius 720 m, 12 km/s) into a granite
half-space under g = 9.81 m/s^2, following the Earth case of Rajsic et al.
(2024, JGR Planets 129, e2024JE008562). The target has the Collins et al.
(2004) strength model with the granite values of Rajsic et al. (Table S1) and
the Melosh model of acoustic fluidisation as implemented in iSALE by Hay et al.
(2024, JGR Planets 129, e2024JE008544), with the Rajsic best-fit parameters
lambda = 0.2 a = 144 m, Q = 50, e_s = 0.025, xi = 1e3 m^2/s and psi = 10. The
expected crater is ~17.8 km rim-to-rim and ~0.7 km deep (Collins et al. 2005
scaling).

The resolution is set by `particles_per_projectile_radius` in `ic_config.py`.
The default of 5 (1.8e6 particles) is for testing the setup; the paper's
resolution (24 per radius, 2.0e8 particles) needs a cluster. The target
starts in lithostatic equilibrium, with density from the EoS at the overburden
pressure.

./configure --with-hydro=remix --with-equation-of-state=planetary --with-kernel=wendland-C2 --enable-material-strength --with-strength-artificial-stress=basis-independent --with-strength-yield-stress=collins --with-strength-yield-stress-weakening-thermal=tanh-melt --with-strength-damage-shear=collins --with-strength-acoustic-fluidisation=melosh --with-forcing=boundary-particles --with-ext-potential=constant

./run.sh
