# Evolution is integrated by CoatingFV in the MOOSE C++ executable.
# No Python evolution, no pre-generated phase-field trajectory.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 500
  ny = 500
  xmax = 500
  ymax = 500
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 500
    ny = 500
    length_um = 500
    transverse_um = 500
    channels = 8
    internal_dt_tilde = 0.001
    end_s = 2.8
    phi0 = 0.008821335729885468
    evaporation = 0.008
    speed_um_s = 300.0
    border_um = 32.4
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    orientations = '0.0 22.5 45.0 67.5 90.0 112.5 135.0 157.5'
    seed_radius_tilde = 0
    execute_on = 'initial timestep_end'
    minimum_height_fraction = 0.0005294030451263156
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1.0
    match_growth_liquidus = true
    track_grain_lineage = true
    fv_threads = 8
    crystal_generators = '0.7692676742984068 -1.0227483167658926 2.6614646514031866 0.0 0.7692676742984068 1.0227483167658926 0.0 0.704503366468215'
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
    nucleation_activity_chi = 0.0
    numerical_nucleus_radius_um = 2.0
    nucleation_random_seed = 20261020
  []
[]
[AuxVariables]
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
  [eta0]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta1]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta2]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta3]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta4]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta5]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta6]
    family = MONOMIAL
    order = CONSTANT
  []
  [eta7]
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
  [eta0]
    type = CoatingFVAux
    variable = eta0
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 0
  []
  [eta1]
    type = CoatingFVAux
    variable = eta1
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 1
  []
  [eta2]
    type = CoatingFVAux
    variable = eta2
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 2
  []
  [eta3]
    type = CoatingFVAux
    variable = eta3
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 3
  []
  [eta4]
    type = CoatingFVAux
    variable = eta4
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 4
  []
  [eta5]
    type = CoatingFVAux
    variable = eta5
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 5
  []
  [eta6]
    type = CoatingFVAux
    variable = eta6
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 6
  []
  [eta7]
    type = CoatingFVAux
    variable = eta7
    model = coating
    quantity = eta
    execute_on = 'initial timestep_end'
    grain = 7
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
  dt = 0.03333333333333333
  end_time = 2.8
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
  [console]
    type = Console
    execute_on = 'initial final'
    output_nonlinear = false
    output_linear = false
  []
[]
