# Direct First-Principles 4th-Order Free-Surface Landau-Levich Blade-Reservoir Deck (C8-BTBT : PS-192k / CB (40 C))
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 900
  ny = 12
  xmax = 360.0
  ymax = 4.800000000000001
[]
[Problem]
  solve = false
  kernel_coverage_check = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 900
    ny = 12
    length_um = 360.0
    transverse_um = 4.800000000000001
    channels = 2
    internal_dt_tilde = 0.0020
    end_s = 0.01667
    phi0 = 0.008821335729885468
    phi_PS_0 = 0.002857142857142857
    h0_tilde = 0.37
    minimum_height_fraction = 0.0005294030451263156
    evaporation = 1e-9
    evaporation_gate_width_tilde = 0.308641975308642
    speed_um_s = 15000
    border_um = 20.0
    blade_reservoir = true
    reservoir_height_um = 50
    reservoir_offset_um = 50.0
    reservoir_pressure_Pa = -1181.2
    reservoir_initial_film_um = 0.05
    viscoelastic_meniscus = false
    explicit_stability_guard = true
    explicit_stability_limit = 1.6
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    crystal_generators = '1.05 0 0 0.95'
    orientations = '0 90'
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
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = 2026102301
    growth_rate_multiplier = 1.0
    solute_diffusion_multiplier = 0.11
    match_growth_liquidus = true
    track_grain_lineage = false
    N_C8 = 1.0
    N_PS = 1796.778521104862
    chi_C8_PS = 1.0
    chi_C8_CB = 1.15
    chi_PS_CB = 0.41
    nucleation_ideal_C8_reference = true
    kinetic_viscosity_coupling = false
    binary_limiter_reserves = true
    binary_BS_mobility = true
    binary_gradient_weighting = true
    polymer_mobility_ratio = 0.032193
    C8_PS_exchange_ratio = 0.032193
    continuous_grain_orientations = false
    thinfilm_flow = true
    shear_precursor_orientation = false
    liquid_viscosity_Pa_s = 0.0006310000000000001
    liquid_surface_tension_N_m = 0.02953
    flow_step_s = 2e-5
    two_layer_partition = true
    surface_PS_preference = 3.943
    surface_C8_preference = 0.0
    surface_range_um = 0.010
    fv_threads = 4
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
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
  [border_um]
    type = CoatingFVMetric
    model = coating
    quantity = border_um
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
[]
[Executioner]
  type = Transient
  dt = 0.0006668000000000001
  end_time = 0.01667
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
    time_step_interval = 5
  []
[]
