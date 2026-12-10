[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 400
  ny = 200
  xmin = 0.0
  xmax = 200.0
  ymin = 0.0
  ymax = 100.0
[]
[Problem]
  solve = false
[]
[UserObjects]
  [ribbon]
    type = RibbonXYUO
    nx = 400
    ny = 200
    fv_threads = 8
    lx_um = 200.0
    ly_um = 100.0
    height0_um = 3.3225907749424
    c8_mg_ml = 10
    ps_mg_ml = 3
    temperature_K = 308.15
    speed_um_s = 1000
    blade_x0_um = 0.0
    moving_blade = true
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    cap_perm_length_um = 0.020
    wall_strat = 3.943
    wall_range_um = 0.003591
    c8_sat_40C_mg_ml = 80.0
    dH_diss_over_R_K = 3200.0
    k_cryst_40C_um_s = 120.0
    W_eta_um = 0.50
    M_eta_40C_s = 1350.0
    eps2_aniso = 0.42
    eps4_aniso = 0.06
    gb_penalty = 3.5
    enable_cnt = true
    cnt_J0_um2_s = 0.65
    cnt_B_40C = 0.28
    seed_radius_um = 1.40
    rng_seed = 20261127
    enable_shear_alignment = true
    precursor_aspect_r = 2.2907
    precursor_Dr_40C_s = 61.6
    D_C8_40C_um2_s = 614.73
    D_PS_40C_um2_s = 19.79
    dt_max_s = 1.2e-4
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
  [f_crystal_C8_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_bottom_PS_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_eta]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_grain_id]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_theta_deg]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_pom_0deg]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_pom_45deg]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [k_crystal_C8_nm]
    type = RibbonXYAux
    variable = f_crystal_C8_nm
    model = ribbon
    quantity = crystal_C8_nm
    execute_on = 'final'
  []
  [k_bottom_PS_nm]
    type = RibbonXYAux
    variable = f_bottom_PS_nm
    model = ribbon
    quantity = bottom_PS_nm
    execute_on = 'final'
  []
  [k_eta]
    type = RibbonXYAux
    variable = f_eta
    model = ribbon
    quantity = eta
    execute_on = 'final'
  []
  [k_grain_id]
    type = RibbonXYAux
    variable = f_grain_id
    model = ribbon
    quantity = grain_id
    execute_on = 'final'
  []
  [k_theta_deg]
    type = RibbonXYAux
    variable = f_theta_deg
    model = ribbon
    quantity = theta_deg
    execute_on = 'final'
  []
  [k_pom_0deg]
    type = RibbonXYAux
    variable = f_pom_0deg
    model = ribbon
    quantity = pom_0deg
    execute_on = 'final'
  []
  [k_pom_45deg]
    type = RibbonXYAux
    variable = f_pom_45deg
    model = ribbon
    quantity = pom_45deg
    execute_on = 'final'
  []
[]
[Postprocessors]
  [blade_x_um]
    type = RibbonXYMetric
    model = ribbon
    quantity = blade_x_um
    execute_on = 'initial timestep_end'
  []
  [drying_front_x_um]
    type = RibbonXYMetric
    model = ribbon
    quantity = drying_front_x_um
    execute_on = 'initial timestep_end'
  []
  [crystal_coverage]
    type = RibbonXYMetric
    model = ribbon
    quantity = crystal_coverage
    execute_on = 'initial timestep_end'
  []
  [mean_crystal_C8_nm]
    type = RibbonXYMetric
    model = ribbon
    quantity = mean_crystal_C8_nm
    execute_on = 'initial timestep_end'
  []
  [mean_liquid_C8_nm]
    type = RibbonXYMetric
    model = ribbon
    quantity = mean_liquid_C8_nm
    execute_on = 'initial timestep_end'
  []
  [mean_PS_nm]
    type = RibbonXYMetric
    model = ribbon
    quantity = mean_PS_nm
    execute_on = 'initial timestep_end'
  []
  [mean_CB_nm]
    type = RibbonXYMetric
    model = ribbon
    quantity = mean_CB_nm
    execute_on = 'initial timestep_end'
  []
  [nematic_Sx]
    type = RibbonXYMetric
    model = ribbon
    quantity = nematic_Sx
    execute_on = 'initial timestep_end'
  []
  [nematic_S2]
    type = RibbonXYMetric
    model = ribbon
    quantity = nematic_S2
    execute_on = 'initial timestep_end'
  []
  [nucleated_grains]
    type = RibbonXYMetric
    model = ribbon
    quantity = nucleated_grains
    execute_on = 'initial timestep_end'
  []
  [first_nuc_s]
    type = RibbonXYMetric
    model = ribbon
    quantity = first_nuc_s
    execute_on = 'initial timestep_end'
  []
  [C8_balance_error]
    type = RibbonXYMetric
    model = ribbon
    quantity = C8_balance_error
    execute_on = 'initial timestep_end'
  []
  [PS_balance_error]
    type = RibbonXYMetric
    model = ribbon
    quantity = PS_balance_error
    execute_on = 'initial timestep_end'
  []
  [CB_balance_error]
    type = RibbonXYMetric
    model = ribbon
    quantity = CB_balance_error
    execute_on = 'initial timestep_end'
  []
  [steps]
    type = RibbonXYMetric
    model = ribbon
    quantity = steps
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 1.521666666666667
  end_time = 9.130000000000001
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
