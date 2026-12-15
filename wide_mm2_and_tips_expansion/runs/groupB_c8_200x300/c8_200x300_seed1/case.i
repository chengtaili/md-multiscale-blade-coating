# Native MOOSE C++ CoatingFV Two-Layer / Fine-Grid / Wide-Domain Deck
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 280
  ny = 420
  xmax = 200.0
  ymax = 300.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 280
    ny = 420
    length_um = 200.0
    transverse_um = 300.0
    channels = 512
    internal_dt_tilde = 0.002
    end_s = 1.35
    phi0 = 0.008821335729885468
    phi_PS_0 = 0.002857142857142857
    h0_tilde = 0.37
    minimum_height_fraction = 0.0005294030451263156
    evaporation = 0.008
    speed_um_s = 300
    border_um = 20
    explicit_stability_guard = true
    explicit_stability_limit = 1.6
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '0.7692676742984068 -1.022748316765893 2.661464651403187 0 0.7692676742984068 1.022748316765893 0 0.704503366468215'
    orientations = '0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
    seed_radius_tilde = 0
    events_file = ''
    nucleation_model = cnt
    film_temperature_K = 313.15
    nucleation_reference_K = 313.15
    saturation_phi_ref = 0.07057068583908374
    dissolution_enthalpy_J_mol = 0
    crystal_solution_gamma_J_m2 = 0.008
    molecular_volume_m3 = 6.808031181222123e-28
    nucleation_contact_angle_deg = 45.0
    nucleation_prefactor_um2_s = 1.0
    attachment_activation_J_mol = 15000.0
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = 2026102301
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1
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
    flow_step_s = 0.025
    precursor_aspect_ratio = 2.2907
    precursor_Dr_ref_s = 61.6
    precursor_height_fraction = 0.5
    orientation_history_budget_MB = 1536.0
    two_layer_partition = true
    surface_PS_preference = 3.943
    surface_C8_preference = 0.0
    surface_range_um = 0.010
    fv_threads = 7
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
  dt = 0.03
  end_time = 1.35
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
  []
[]
