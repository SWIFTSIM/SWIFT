class Config:
    # Impact geometry (Rajsic et al. 2024, Earth case)
    impactor_radius = 720.0  # m
    impactor_speed = 12e3  # m/s (vertical impact)
    impactor_z_offset = 0.0  # m (0 corresponds to touching surface)

    # Resolution: particles per projectile radius (the cell-size analogue of
    # iSALE's CPPR). Rajsic et al. used 24 CPPR.
    particles_per_projectile_radius = 5
    lattice_type = "bcc"  # "cubic" or "bcc"

    # Domain, in units of the impactor radius
    approx_surface_width = 140 * impactor_radius  # m
    approx_surface_depth = 40 * impactor_radius  # m
    approx_highres_width = 32 * impactor_radius  # m
    approx_highres_depth = 12 * impactor_radius  # m
    box_height = 60 * impactor_radius  # m (height of box above surface)

    # Transitions
    N_transitions = 3
    approx_intermediate_layer_width = 2  # units of particle separation

    # Material: surface (Tillotson granite, material ID 101)
    mat_id_surface = 101
    density_surface = 2680.0  # kg/m^3 (Tillotson rho_0; the target is compressed below this from the EoS)
    u_surface = 1e3  # J/kg

    # Gravity, for the lithostatic target (must match ConstantPotential:g_cgs in impact.yml)
    gravity = 9.81  # m/s^2

    # Tillotson granite (SWIFT's set_Til_granite), condensed branch only
    Til_granite_a = 0.5
    Til_granite_b = 1.3
    Til_granite_A = 1.8e10  # Pa
    Til_granite_B = 1.8e10  # Pa
    Til_granite_u_0 = 1.6e7  # J/kg
    Til_granite_u_iv = 3.5e6  # J/kg

    # Material: impactor
    mat_id_impactor = 101
    density_impactor = 2680.0  # kg/m^3
    u_impactor = 1e3  # J/kg

