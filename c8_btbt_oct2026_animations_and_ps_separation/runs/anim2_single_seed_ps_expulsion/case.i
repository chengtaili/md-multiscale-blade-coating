# Evolution is integrated by CoatingFV in the MOOSE C++ executable.
# No Python evolution, no pre-generated phase-field trajectory.
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 96
  ny = 96
  xmax = 64.0
  ymax = 64.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [coating]
    type = CoatingFV
    nx = 96
    ny = 96
    length_um = 64.0
    transverse_um = 64.0
    channels = 1
    internal_dt_tilde = 0.0001
    end_s = 0.6
    phi0 = 0.35285342919541873
    evaporation = 0.0
    speed_um_s = 0
    border_um = 0.0
    lambda_um = 3.24
    tau_s = 0.00607
    anisotropic = true
    orientations = '30.0'
    seed_radius_tilde = 2.4691358024691357
    execute_on = 'initial timestep_end'
    minimum_height_fraction = 0.0
    h0_tilde = 0.009249894200945945
    growth_rate_multiplier = 4.0
    solute_diffusion_multiplier = 1.0
    match_growth_liquidus = false
    track_grain_lineage = false
    fv_threads = 8
    continuous_grain_orientations = false
    birth_orientation_kappa = 0.0
    thinfilm_flow = false
    liquid_viscosity_Pa_s = 0.000631
    liquid_surface_tension_N_m = 0.033
    flow_step_s = 0.001
    flow_cfl = 0.4
    viscosity_concentration_alpha = 0.0
    ordered_permeability_power = 4.0
    phi_PS_0 = 0.11428571428571428
    N_C8 = 4.0286084
    N_PS = 1796.7785
    chi_C8_PS = 1.0
    chi_C8_CB = 0.5
    chi_PS_CB = 0.4
    ordered_PS_penalty = 10.0
    viscosity_PS_alpha = 0.0
    polymer_mobility_ratio = 0.032193
    C8_PS_exchange_ratio = 0.032193
    minimum_solvent_fraction = 0.005
    shear_precursor_orientation = false
    precursor_Dr_ref_s = 100.0
    precursor_aspect_ratio = 3.0
    precursor_height_fraction = 1.0
    precursor_to_crystal_axis_deg = 0.0
    orientation_history_step_s = 0.01
    orientation_angular_step = 0.01
    orientation_history_budget_MB = 768.0
    precursor_flow_coupling = 0.0
    saturation_phi_ref = 0.07057068583908374
    film_temperature_K = 313.15
    seed_preparation_s = 0.4
    seed_initial_amplitude = 0.999
    seed_width_tilde = 0.24
    seed_monitor_radius_um = 8.0
    species_transport_floor = 1e-10
    crystal_generators = '0.7692676742984068 -1.0227483167658926 2.6614646514031866 0.0 0.7692676742984068 1.0227483167658926 0.0 0.704503366468215'
  []
[]
[AuxVariables]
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
[]
[AuxKernels]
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
[]
[Postprocessors]
  [seed_C8_in_um3]
    type = CoatingFVMetric
    model = coating
    quantity = seed_C8_in_um3
    execute_on = 'initial timestep_end'
  []
  [seed_PS_in_um3]
    type = CoatingFVMetric
    model = coating
    quantity = seed_PS_in_um3
    execute_on = 'initial timestep_end'
  []
  [seed_C8_inventory_um3]
    type = CoatingFVMetric
    model = coating
    quantity = seed_C8_inventory_um3
    execute_on = 'initial timestep_end'
  []
  [seed_PS_inventory_um3]
    type = CoatingFVMetric
    model = coating
    quantity = seed_PS_inventory_um3
    execute_on = 'initial timestep_end'
  []
  [seed_preparation_active]
    type = CoatingFVMetric
    model = coating
    quantity = seed_preparation_active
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
[]
[Executioner]
  type = Transient
  dt = 0.01
  end_time = 0.6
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
