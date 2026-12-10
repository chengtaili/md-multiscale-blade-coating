[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 32
  xmin = 0.0
  xmax = 1.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [column]
    type = StratifiedZUO
    nz = 32
    height0_um = 1.198683460405467
    c8_mg_ml = 10
    ps_mg_ml = 3
    temperature_K = 313.15
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    c8_sat_40C_mg_ml = 80.0
    dH_diss_over_R_K = 3200.0
    enable_crystallization = false
    k_cryst_40C_um_s = 18.0
    wall_sub = 1.733
    wall_top = 2.21
    wall_range_um = 0.003591
    gradient_length_um = 0.0020
    D_C8_40C_um2_s = 614.73
    D_PS_40C_um2_s = 19.79
    use_legacy_unscaled_mobility = false
    enable_vitrification = true
    dt_init_s = 1e-4
    dt_max_s = 0.005
    dt_min_s = 1e-11
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
  [f_z_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_phi_C8]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_phi_PS]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_phi_CB]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_C8_solids_frac]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_mobility_factor]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_wall_potential]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_mu_C8_liq]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [k_z_nm]
    type = StratifiedZAux
    variable = f_z_nm
    model = column
    quantity = z_nm
    execute_on = 'initial timestep_end'
  []
  [k_phi_C8]
    type = StratifiedZAux
    variable = f_phi_C8
    model = column
    quantity = phi_C8
    execute_on = 'initial timestep_end'
  []
  [k_phi_PS]
    type = StratifiedZAux
    variable = f_phi_PS
    model = column
    quantity = phi_PS
    execute_on = 'initial timestep_end'
  []
  [k_phi_CB]
    type = StratifiedZAux
    variable = f_phi_CB
    model = column
    quantity = phi_CB
    execute_on = 'initial timestep_end'
  []
  [k_C8_solids_frac]
    type = StratifiedZAux
    variable = f_C8_solids_frac
    model = column
    quantity = C8_solids_frac
    execute_on = 'initial timestep_end'
  []
  [k_mobility_factor]
    type = StratifiedZAux
    variable = f_mobility_factor
    model = column
    quantity = mobility_factor
    execute_on = 'initial timestep_end'
  []
  [k_wall_potential]
    type = StratifiedZAux
    variable = f_wall_potential
    model = column
    quantity = wall_potential
    execute_on = 'initial timestep_end'
  []
  [k_mu_C8_liq]
    type = StratifiedZAux
    variable = f_mu_C8_liq
    model = column
    quantity = mu_C8_liq
    execute_on = 'initial timestep_end'
  []
[]
[Postprocessors]
  [total_height_nm]
    type = StratifiedZMetric
    model = column
    quantity = total_height_nm
    execute_on = 'initial timestep_end'
  []
  [liquid_L_nm]
    type = StratifiedZMetric
    model = column
    quantity = liquid_L_nm
    execute_on = 'initial timestep_end'
  []
  [crystal_C8_nm]
    type = StratifiedZMetric
    model = column
    quantity = crystal_C8_nm
    execute_on = 'initial timestep_end'
  []
  [liquid_C8_nm]
    type = StratifiedZMetric
    model = column
    quantity = liquid_C8_nm
    execute_on = 'initial timestep_end'
  []
  [total_C8_nm]
    type = StratifiedZMetric
    model = column
    quantity = total_C8_nm
    execute_on = 'initial timestep_end'
  []
  [PS_nm]
    type = StratifiedZMetric
    model = column
    quantity = PS_nm
    execute_on = 'initial timestep_end'
  []
  [CB_nm]
    type = StratifiedZMetric
    model = column
    quantity = CB_nm
    execute_on = 'initial timestep_end'
  []
  [crystallized_C8_frac]
    type = StratifiedZMetric
    model = column
    quantity = crystallized_C8_frac
    execute_on = 'initial timestep_end'
  []
  [bottom_PS_purity]
    type = StratifiedZMetric
    model = column
    quantity = bottom_PS_purity
    execute_on = 'initial timestep_end'
  []
  [PS_centroid_nm]
    type = StratifiedZMetric
    model = column
    quantity = PS_centroid_nm
    execute_on = 'initial timestep_end'
  []
  [total_C8_centroid_nm]
    type = StratifiedZMetric
    model = column
    quantity = total_C8_centroid_nm
    execute_on = 'initial timestep_end'
  []
  [sat_onset_s]
    type = StratifiedZMetric
    model = column
    quantity = sat_onset_s
    execute_on = 'initial timestep_end'
  []
  [cryst_onset_s]
    type = StratifiedZMetric
    model = column
    quantity = cryst_onset_s
    execute_on = 'initial timestep_end'
  []
  [C8_balance_error]
    type = StratifiedZMetric
    model = column
    quantity = C8_balance_error
    execute_on = 'initial timestep_end'
  []
  [PS_balance_error]
    type = StratifiedZMetric
    model = column
    quantity = PS_balance_error
    execute_on = 'initial timestep_end'
  []
  [CB_balance_error]
    type = StratifiedZMetric
    model = column
    quantity = CB_balance_error
    execute_on = 'initial timestep_end'
  []
  [volume_balance_error]
    type = StratifiedZMetric
    model = column
    quantity = volume_balance_error
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 0.5666666666666667
  end_time = 6.8
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [exo]
    type = Exodus
    execute_on = 'final'
  []
  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
