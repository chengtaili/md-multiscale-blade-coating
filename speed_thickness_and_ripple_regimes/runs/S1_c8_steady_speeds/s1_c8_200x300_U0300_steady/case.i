# Standalone Viscoelastic Meniscus & Stage-Oscillation Native MOOSE C++ Deck
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 200
  ny = 300
  xmax = 200.0
  ymax = 300.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 200
    ny = 300
    length_um = 200.0
    transverse_um = 300.0
    channels = 1024
    internal_dt_tilde = 0.0035
    end_s = 1.066
    phi0 = 0.009358990679218941
    phi_PS_0 = 0.003031283944743837
    h0_tilde = 0.341526
    minimum_solvent_fraction = 0.02
    minimum_height_fraction = 0.0005294030451263156
    evaporation = 0.008
    speed_um_s = 300
    border_um = 20
    viscoelastic_meniscus = true
    ve_relaxation_time_s = 0.035
    ve_pinning_yield_um = 5.6
    ve_normal_stress_Pa = 12.8
    ve_carreau_time_s = 0.00045
    ve_carreau_exponent = 0.26
    stage_oscillation_amplitude_um = 0
    stage_oscillation_freq_Hz = 0
    explicit_stability_guard = true
    explicit_stability_limit = 1.6
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '0.7692676742984068 -1.022748316765893 2.661464651403187 0 0.7692676742984068 1.022748316765893 0 0.704503366468215'
    orientations = '0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
    seed_radius_tilde = 0
    events_file = ''
    nucleation_model = cnt
    film_temperature_K = 313.15
    nucleation_reference_K = 313.15
    saturation_phi_ref = 0.07057068583908374
    dissolution_enthalpy_J_mol = 0.0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = 6.808031181222123e-28
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = 2.2
    nucleation_random_seed = 2026102301
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1.0
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = 1796.778521104862
    chi_C8_PS = 1.0
    chi_C8_CB = 1.17
    chi_PS_CB = 0.4
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = 0.032193
    C8_PS_exchange_ratio = 0.032193
    continuous_grain_orientations = true
    thinfilm_flow = true
    shear_precursor_orientation = true
    liquid_viscosity_Pa_s = 0.0006310000000000001
    liquid_surface_tension_N_m = 0.02953
    flow_step_s = 0.0025
    precursor_aspect_ratio = 2.2907
    precursor_Dr_ref_s = 61.6
    precursor_height_fraction = 0.5
    orientation_history_step_s = 0.005
    orientation_history_budget_MB = 1536
    two_layer_partition = true
    surface_PS_preference = 3.943
    surface_C8_preference = 0.0
    surface_range_um = 0.010
    fv_threads = 4
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
  [channel]
    family = MONOMIAL
    order = CONSTANT
  []
  [orientation_deg]
    family = MONOMIAL
    order = CONSTANT
  []
  [order]
    family = MONOMIAL
    order = CONSTANT
  []
  [height_um]
    family = MONOMIAL
    order = CONSTANT
  []
  [PS]
    family = MONOMIAL
    order = CONSTANT
  []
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
[]
[AuxKernels]
  [channel]
    type = CoatingFVAux
    variable = channel
    model = coating
    quantity = channel
    execute_on = 'initial timestep_end'
  []
  [orientation_deg]
    type = CoatingFVAux
    variable = orientation_deg
    model = coating
    quantity = orientation_deg
    execute_on = 'initial timestep_end'
  []
  [order]
    type = CoatingFVAux
    variable = order
    model = coating
    quantity = order
    execute_on = 'initial timestep_end'
  []
  [height_um]
    type = CoatingFVAux
    variable = height_um
    model = coating
    quantity = height_um
    execute_on = 'initial timestep_end'
  []
  [PS]
    type = CoatingFVAux
    variable = PS
    model = coating
    quantity = PS
    execute_on = 'initial timestep_end'
  []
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
[]
[Postprocessors]
  [mass_error]
    type = CoatingFVMetric
    model = coating
    quantity = mass_error
    execute_on = 'initial timestep_end'
  []
  [PS_mass_error]
    type = CoatingFVMetric
    model = coating
    quantity = PS_mass_error
    execute_on = 'initial timestep_end'
  []
  [solvent_error]
    type = CoatingFVMetric
    model = coating
    quantity = solvent_error
    execute_on = 'initial timestep_end'
  []
  [insertions]
    type = CoatingFVMetric
    model = coating
    quantity = insertions
    execute_on = 'initial timestep_end'
  []
  [coverage]
    type = CoatingFVMetric
    model = coating
    quantity = coverage
    execute_on = 'initial timestep_end'
  []
  [border_um]
    type = CoatingFVMetric
    model = coating
    quantity = border_um
    execute_on = 'initial timestep_end'
  []
  [stage_x_um]
    type = CoatingFVMetric
    model = coating
    quantity = stage_x_um
    execute_on = 'initial timestep_end'
  []
  [meniscus_x_um]
    type = CoatingFVMetric
    model = coating
    quantity = meniscus_x_um
    execute_on = 'initial timestep_end'
  []
  [meniscus_eq_x_um]
    type = CoatingFVMetric
    model = coating
    quantity = meniscus_eq_x_um
    execute_on = 'initial timestep_end'
  []
  [ve_stretch_um]
    type = CoatingFVMetric
    model = coating
    quantity = ve_stretch_um
    execute_on = 'initial timestep_end'
  []
  [ve_is_pinned]
    type = CoatingFVMetric
    model = coating
    quantity = ve_is_pinned
    execute_on = 'initial timestep_end'
  []
  [ve_pin_stress]
    type = CoatingFVMetric
    model = coating
    quantity = ve_pin_stress
    execute_on = 'initial timestep_end'
  []
  [ve_cy_factor]
    type = CoatingFVMetric
    model = coating
    quantity = ve_cy_factor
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
  [partition_unconverged]
    type = CoatingFVMetric
    model = coating
    quantity = partition_unconverged
    execute_on = 'initial timestep_end'
  []
  [partition_residual_max]
    type = CoatingFVMetric
    model = coating
    quantity = partition_residual_max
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
[]
[Executioner]
  type = Transient
  dt = 0.013325
  end_time = 1.066
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [cp]
    type = Checkpoint
    num_files = 2
    time_step_interval = 12
  []
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
    time_step_interval = 2
  []
[]
