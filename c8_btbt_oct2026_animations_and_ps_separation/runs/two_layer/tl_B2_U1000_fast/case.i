# Evolution is integrated by CoatingFV in the MOOSE C++ executable.
# No Python evolution, no pre-generated phase-field trajectory.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 280
  ny = 120
  xmax = 280.0
  ymax = 120.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 280
    ny = 120
    length_um = 280.0
    transverse_um = 120.0
    channels = 1024
    internal_dt_tilde = 0.0011
    end_s = 1.45
    phi0 = 0.008821335729885468
    evaporation = 0.008
    speed_um_s = 1000.0
    border_um = 28.0
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    orientations = '0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0'
    seed_radius_tilde = 0
    execute_on = 'initial timestep_end'
    minimum_height_fraction = 0.0005294030451263156
    h0_tilde = 0.37
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1.0
    match_growth_liquidus = true
    track_grain_lineage = true
    fv_threads = 6
    continuous_grain_orientations = true
    birth_orientation_kappa = 0.0
    thinfilm_flow = true
    liquid_viscosity_Pa_s = 0.000631
    liquid_surface_tension_N_m = 0.02953
    flow_step_s = 0.002
    flow_cfl = 0.4
    viscosity_concentration_alpha = 5.0
    ordered_permeability_power = 4.0
    phi_PS_0 = 0.002857142857142857
    N_C8 = 1.0
    N_PS = 1796.7785
    chi_C8_PS = 1.0
    chi_C8_CB = 1.17
    chi_PS_CB = 0.4
    ordered_PS_penalty = 10.0
    viscosity_PS_alpha = 20.0
    polymer_mobility_ratio = 0.032193
    C8_PS_exchange_ratio = 0.032193
    minimum_solvent_fraction = 0.005
    shear_precursor_orientation = true
    precursor_Dr_ref_s = 61.6
    precursor_aspect_ratio = 2.2907
    precursor_height_fraction = 0.5
    precursor_to_crystal_axis_deg = 0.0
    orientation_history_step_s = 0.01
    orientation_angular_step = 0.01
    orientation_history_budget_MB = 1024.0
    precursor_flow_coupling = 1.0
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    two_layer_partition = true
    surface_PS_preference = 3.943
    surface_C8_preference = 0.0
    surface_range_um = 0.01
    crystal_generators = '0.7692676742984068 -1.0227483167658926 2.6614646514031866 0.0 0.7692676742984068 1.0227483167658926 0.0 0.704503366468215'
    nucleation_model = cnt
    film_temperature_K = 313.15
    nucleation_reference_K = 313.15
    saturation_phi_ref = 0.07057068583908374
    dissolution_enthalpy_J_mol = 0.0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = 6.808031181222123e-28
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1
    attachment_activation_J_mol = 15000.0
    nucleation_activity_chi = 0.0
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = 2026102301
  []
[]
[AuxVariables]
  [top_C8]
    family = MONOMIAL
    order = CONSTANT
  []
  [top_PS]
    family = MONOMIAL
    order = CONSTANT
  []
  [bottom_PS]
    family = MONOMIAL
    order = CONSTANT
  []
  [bottom_thickness_um]
    family = MONOMIAL
    order = CONSTANT
  []
  [PS]
    family = MONOMIAL
    order = CONSTANT
  []
  [CB]
    family = MONOMIAL
    order = CONSTANT
  []
  [viscosity_Pa_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [vertical_shear_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [inplane_gradient_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [flow_u_um_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [flow_v_um_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [flow_speed_um_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [flow_pressure_Pa]
    family = MONOMIAL
    order = CONSTANT
  []
  [orientation_deg]
    family = MONOMIAL
    order = CONSTANT
  []
  [phi]
    family = MONOMIAL
    order = CONSTANT
  []
  [height_um]
    family = MONOMIAL
    order = CONSTANT
  []
  [order]
    family = MONOMIAL
    order = CONSTANT
  []
  [channel]
    family = MONOMIAL
    order = CONSTANT
  []
  [sum_eta]
    family = MONOMIAL
    order = CONSTANT
  []
  [border_um]
    family = MONOMIAL
    order = CONSTANT
  []
  [grain_id]
    family = MONOMIAL
    order = CONSTANT
  []
  [grain_birth_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [temperature_K]
    family = MONOMIAL
    order = CONSTANT
  []
  [supersaturation]
    family = MONOMIAL
    order = CONSTANT
  []
  [nucleation_rate_um2_s]
    family = MONOMIAL
    order = CONSTANT
  []
  [nucleation_barrier_kT]
    family = MONOMIAL
    order = CONSTANT
  []
  [critical_radius_nm]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [top_C8]
    type = CoatingFVAux
    variable = top_C8
    model = coating
    quantity = top_C8
    execute_on = 'initial timestep_end'
  []
  [top_PS]
    type = CoatingFVAux
    variable = top_PS
    model = coating
    quantity = top_PS
    execute_on = 'initial timestep_end'
  []
  [bottom_PS]
    type = CoatingFVAux
    variable = bottom_PS
    model = coating
    quantity = bottom_PS
    execute_on = 'initial timestep_end'
  []
  [bottom_thickness_um]
    type = CoatingFVAux
    variable = bottom_thickness_um
    model = coating
    quantity = bottom_thickness_um
    execute_on = 'initial timestep_end'
  []
  [PS]
    type = CoatingFVAux
    variable = PS
    model = coating
    quantity = PS
    execute_on = 'initial timestep_end'
  []
  [CB]
    type = CoatingFVAux
    variable = CB
    model = coating
    quantity = CB
    execute_on = 'initial timestep_end'
  []
  [viscosity_Pa_s]
    type = CoatingFVAux
    variable = viscosity_Pa_s
    model = coating
    quantity = viscosity_Pa_s
    execute_on = 'initial timestep_end'
  []
  [vertical_shear_s]
    type = CoatingFVAux
    variable = vertical_shear_s
    model = coating
    quantity = vertical_shear_s
    execute_on = 'initial timestep_end'
  []
  [inplane_gradient_s]
    type = CoatingFVAux
    variable = inplane_gradient_s
    model = coating
    quantity = inplane_gradient_s
    execute_on = 'initial timestep_end'
  []
  [flow_u_um_s]
    type = CoatingFVAux
    variable = flow_u_um_s
    model = coating
    quantity = flow_u_um_s
    execute_on = 'initial timestep_end'
  []
  [flow_v_um_s]
    type = CoatingFVAux
    variable = flow_v_um_s
    model = coating
    quantity = flow_v_um_s
    execute_on = 'initial timestep_end'
  []
  [flow_speed_um_s]
    type = CoatingFVAux
    variable = flow_speed_um_s
    model = coating
    quantity = flow_speed_um_s
    execute_on = 'initial timestep_end'
  []
  [flow_pressure_Pa]
    type = CoatingFVAux
    variable = flow_pressure_Pa
    model = coating
    quantity = flow_pressure_Pa
    execute_on = 'initial timestep_end'
  []
  [orientation_deg]
    type = CoatingFVAux
    variable = orientation_deg
    model = coating
    quantity = orientation_deg
    execute_on = 'initial timestep_end'
  []
  [phi]
    type = CoatingFVAux
    variable = phi
    model = coating
    quantity = phi
    execute_on = 'initial timestep_end'
  []
  [height_um]
    type = CoatingFVAux
    variable = height_um
    model = coating
    quantity = height_um
    execute_on = 'initial timestep_end'
  []
  [order]
    type = CoatingFVAux
    variable = order
    model = coating
    quantity = order
    execute_on = 'initial timestep_end'
  []
  [channel]
    type = CoatingFVAux
    variable = channel
    model = coating
    quantity = channel
    execute_on = 'initial timestep_end'
  []
  [sum_eta]
    type = CoatingFVAux
    variable = sum_eta
    model = coating
    quantity = sum_eta
    execute_on = 'initial timestep_end'
  []
  [border_um]
    type = CoatingFVAux
    variable = border_um
    model = coating
    quantity = border_um
    execute_on = 'initial timestep_end'
  []
  [grain_id]
    type = CoatingFVAux
    variable = grain_id
    model = coating
    quantity = grain_id
    execute_on = 'initial timestep_end'
  []
  [grain_birth_s]
    type = CoatingFVAux
    variable = grain_birth_s
    model = coating
    quantity = grain_birth_s
    execute_on = 'initial timestep_end'
  []
  [temperature_K]
    type = CoatingFVAux
    variable = temperature_K
    model = coating
    quantity = temperature_K
    execute_on = 'initial timestep_end'
  []
  [supersaturation]
    type = CoatingFVAux
    variable = supersaturation
    model = coating
    quantity = supersaturation
    execute_on = 'initial timestep_end'
  []
  [nucleation_rate_um2_s]
    type = CoatingFVAux
    variable = nucleation_rate_um2_s
    model = coating
    quantity = nucleation_rate_um2_s
    execute_on = 'initial timestep_end'
  []
  [nucleation_barrier_kT]
    type = CoatingFVAux
    variable = nucleation_barrier_kT
    model = coating
    quantity = nucleation_barrier_kT
    execute_on = 'initial timestep_end'
  []
  [critical_radius_nm]
    type = CoatingFVAux
    variable = critical_radius_nm
    model = coating
    quantity = critical_radius_nm
    execute_on = 'initial timestep_end'
  []
[]
[Postprocessors]
  [partition_residual_max]
    type = CoatingFVMetric
    model = coating
    quantity = partition_residual_max
    execute_on = 'initial timestep_end'
  []
  [partition_unconverged]
    type = CoatingFVMetric
    model = coating
    quantity = partition_unconverged
    execute_on = 'initial timestep_end'
  []
  [bottom_PS_equivalent_nm]
    type = CoatingFVMetric
    model = coating
    quantity = bottom_PS_equivalent_nm
    execute_on = 'initial timestep_end'
  []
  [top_C8_equivalent_nm]
    type = CoatingFVMetric
    model = coating
    quantity = top_C8_equivalent_nm
    execute_on = 'initial timestep_end'
  []
  [PS_mass_error]
    type = CoatingFVMetric
    model = coating
    quantity = PS_mass_error
    execute_on = 'initial timestep_end'
  []
  [ternary_free_energy]
    type = CoatingFVMetric
    model = coating
    quantity = ternary_free_energy
    execute_on = 'initial timestep_end'
  []
  [PS_equivalent_nm]
    type = CoatingFVMetric
    model = coating
    quantity = PS_equivalent_nm
    execute_on = 'initial timestep_end'
  []
  [C8_equivalent_nm]
    type = CoatingFVMetric
    model = coating
    quantity = C8_equivalent_nm
    execute_on = 'initial timestep_end'
  []
  [CB_min]
    type = CoatingFVMetric
    model = coating
    quantity = CB_min
    execute_on = 'initial timestep_end'
  []
  [PS_min]
    type = CoatingFVMetric
    model = coating
    quantity = PS_min
    execute_on = 'initial timestep_end'
  []
  [PS_max]
    type = CoatingFVMetric
    model = coating
    quantity = PS_max
    execute_on = 'initial timestep_end'
  []
  [viscosity_max_Pa_s]
    type = CoatingFVMetric
    model = coating
    quantity = viscosity_max_Pa_s
    execute_on = 'initial timestep_end'
  []
  [precursor_trajectories]
    type = CoatingFVMetric
    model = coating
    quantity = precursor_trajectories
    execute_on = 'initial timestep_end'
  []
  [precursor_substeps]
    type = CoatingFVMetric
    model = coating
    quantity = precursor_substeps
    execute_on = 'initial timestep_end'
  []
  [orientation_history_frames]
    type = CoatingFVMetric
    model = coating
    quantity = orientation_history_frames
    execute_on = 'initial timestep_end'
  []
  [flow_steps]
    type = CoatingFVMetric
    model = coating
    quantity = flow_steps
    execute_on = 'initial timestep_end'
  []
  [flow_rejected_steps]
    type = CoatingFVMetric
    model = coating
    quantity = flow_rejected_steps
    execute_on = 'initial timestep_end'
  []
  [flow_linear_residual_max]
    type = CoatingFVMetric
    model = coating
    quantity = flow_linear_residual_max
    execute_on = 'initial timestep_end'
  []
  [flow_max_speed_um_s]
    type = CoatingFVMetric
    model = coating
    quantity = flow_max_speed_um_s
    execute_on = 'initial timestep_end'
  []
  [capillary_energy_J]
    type = CoatingFVMetric
    model = coating
    quantity = capillary_energy_J
    execute_on = 'initial timestep_end'
  []
  [mass_error]
    type = CoatingFVMetric
    model = coating
    quantity = mass_error
    execute_on = 'initial timestep_end'
  []
  [solvent_error]
    type = CoatingFVMetric
    model = coating
    quantity = solvent_error
    execute_on = 'initial timestep_end'
  []
  [remaining_solvent]
    type = CoatingFVMetric
    model = coating
    quantity = remaining_solvent
    execute_on = 'initial timestep_end'
  []
  [onset_s]
    type = CoatingFVMetric
    model = coating
    quantity = onset_s
    execute_on = 'initial timestep_end'
  []
  [steps]
    type = CoatingFVMetric
    model = coating
    quantity = steps
    execute_on = 'initial timestep_end'
  []
  [attempts]
    type = CoatingFVMetric
    model = coating
    quantity = attempts
    execute_on = 'initial timestep_end'
  []
  [insertions]
    type = CoatingFVMetric
    model = coating
    quantity = insertions
    execute_on = 'initial timestep_end'
  []
  [projection]
    type = CoatingFVMetric
    model = coating
    quantity = projection
    execute_on = 'initial timestep_end'
  []
  [max_flux_limit]
    type = CoatingFVMetric
    model = coating
    quantity = max_flux_limit
    execute_on = 'initial timestep_end'
  []
  [limited_steps]
    type = CoatingFVMetric
    model = coating
    quantity = limited_steps
    execute_on = 'initial timestep_end'
  []
  [border_um]
    type = CoatingFVMetric
    model = coating
    quantity = border_um
    execute_on = 'initial timestep_end'
  []
  [mean_height_um]
    type = CoatingFVMetric
    model = coating
    quantity = mean_height_um
    execute_on = 'initial timestep_end'
  []
  [eta_max]
    type = CoatingFVMetric
    model = coating
    quantity = eta_max
    execute_on = 'initial timestep_end'
  []
  [phi_min]
    type = CoatingFVMetric
    model = coating
    quantity = phi_min
    execute_on = 'initial timestep_end'
  []
  [phi_max]
    type = CoatingFVMetric
    model = coating
    quantity = phi_max
    execute_on = 'initial timestep_end'
  []
  [order_integral]
    type = CoatingFVMetric
    model = coating
    quantity = order_integral
    execute_on = 'initial timestep_end'
  []
  [coverage]
    type = CoatingFVMetric
    model = coating
    quantity = coverage
    execute_on = 'initial timestep_end'
  []
  [cnt_events]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_events
    execute_on = 'initial timestep_end'
  []
  [cnt_rejections]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_rejections
    execute_on = 'initial timestep_end'
  []
  [cnt_expected_events]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_expected_events
    execute_on = 'initial timestep_end'
  []
  [cnt_first_event_s]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_first_event_s
    execute_on = 'initial timestep_end'
  []
  [cnt_represented_density_mm2]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_represented_density_mm2
    execute_on = 'initial timestep_end'
  []
  [cnt_event_density_mm2]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_event_density_mm2
    execute_on = 'initial timestep_end'
  []
  [cnt_rate_per_s]
    type = CoatingFVMetric
    model = coating
    quantity = cnt_rate_per_s
    execute_on = 'initial timestep_end'
  []
  [supersaturation_max]
    type = CoatingFVMetric
    model = coating
    quantity = supersaturation_max
    execute_on = 'initial timestep_end'
  []
  [supersaturation_min]
    type = CoatingFVMetric
    model = coating
    quantity = supersaturation_min
    execute_on = 'initial timestep_end'
  []
  [temperature_min_K]
    type = CoatingFVMetric
    model = coating
    quantity = temperature_min_K
    execute_on = 'initial timestep_end'
  []
  [temperature_max_K]
    type = CoatingFVMetric
    model = coating
    quantity = temperature_max_K
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 0.024166666666666666
  end_time = 1.45
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end final'
  []
  [recovery]
    type = Checkpoint
    num_files = 2
    execute_on = 'timestep_end'
  []
  [console]
    type = Console
    execute_on = 'initial final'
    output_nonlinear = false
    output_linear = false
  []
[]
