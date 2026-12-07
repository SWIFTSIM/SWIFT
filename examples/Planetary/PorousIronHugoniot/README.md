Porous Iron Hugoniot
--------------------

Planar impacts of a non-porous iron flyer into porous iron targets, to compare
the shocked states with semi-analytic Hugoniots of the epsilon-alpha porous
compaction model (Collins, Melosh & Wunnemann 2011). The cases are the 75%
porosity iron of their Fig. 1, with the improved (thermal expansion) and the
original model, and the alpha_0 = 1.82 (Table 4) and alpha_0 = 1.35 (Table 2,
Tillotson values) parameters. The iron is their Tillotson iron (Table 3), i.e.
SWIFT's Tillotson iron with a = 0.75.

The setup is a thin 3D slab, periodic in y and z, with vacuum either side in x.
The flyer and target are lattices of equal-mass particles, with the target
spacing alpha_0^(1/3) times the flyer spacing, both tiling the same y-z box
(12 to 19 target particles across, so that the flyer spacing is isotropic
to within 1%). The flyer is half as thick as the target. Each
run ends shortly before the release wave from the back of the flyer reaches
the target. The shocked state is measured on the plateau between the
impact interface and the shock, and compared with the semi-analytic Hugoniot
(hugoniot.py: Rankine-Hugoniot with SWIFT's Tillotson EoS and the same
epsilon-alpha model, with a two-wave structure for the elastic precursor).

./configure --with-hydro=remix --with-equation-of-state=planetary --with-kernel=wendland-C2 --enable-material-strength --with-strength-porosity=epsilon-alpha

./run.sh
