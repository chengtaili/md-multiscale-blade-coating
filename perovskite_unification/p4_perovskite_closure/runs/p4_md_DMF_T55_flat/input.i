[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 400
  ny = 200
  xmin = 0.0
  xmax = 200
  ymin = 0.0
  ymax = 100
[]
[Problem]
  solve = false
[]
[UserObjects]
  [uni]
    type = UniversalShearingUO
    nx = 400
    ny = 200
    fv_threads = 6
    lx_um = 200
    ly_um = 100
    height0_um = 1.55
    solute_mg_ml = 360
    passive_mg_ml = 1.5
    rho_solute_mg_ml = 4150
    rho_passive_mg_ml = 1050
    NB = 2.2
    temperature_K = 328.15
    T_ref_K = 328.15
    speed_um_s = 210
    blade_x0_um = 0
    moving_blade = true
    use_antoine_cb = false
    v_evap_ref_um_s = 0.68
    dH_vap_over_R_K = 5807.591208055149
    ambient_activity = 0.002
    cap_perm_length_um = 0.035
    wall_strat = 0
    wall_range_um = 0.0035
    c_sat_ref_mg_ml = 430
    dH_diss_over_R_K = 480
    k_cryst_ref_um_s = 120
    adduct_init_frac = 0.34
    k_adduct_ref_s = 0.5850932596436682
    E_adduct_over_R_K = 5660.1
    capillary_stick_slip = 0
    symmetry_fold = 4
    W_eta_um = 0.5
    M_eta_ref_s = 3600
    eps2_aniso = 0
    eps4_aniso = 0.28
    eps6_aniso = 0
    gb_penalty = 3.5
    enable_cnt = true
    cnt_J0_um2_s = 0.65
    cnt_B_ref = 0.26
    seed_radius_um = 1.4
    rng_seed = 20261127
    enable_shear_alignment = true
    precursor_aspect_r = 1.1487
    precursor_Dr_ref_s = 342.58
    alpha_B = 3.2
    alpha_P = 6
    alpha_glass = 2.2
    guide_mode = 0
    seed_bar_width_um = 12
    seed_bar_theta_deg = 0
    channel_width_um = 40
    pillar_pitch_um = 25
    pillar_shear_boost = 2.5
    single_seed = false
    single_seed_x_um = 25
    single_seed_y_um = 25
    single_seed_theta_deg = 18
    single_seed_cryst_frac = 0.35
    D_solute_ref_um2_s = 608.9299999999999
    D_passive_ref_um2_s = 25
    c_nom_pom_nm = 125
    dt_max_s = 0.00012
    execute_on = 'initial timestep_end'
  []
[]
[AuxVariables]
  [f_crystal_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_adduct_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_passive_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [f_pinhole_risk]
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
  [f_pom_diag]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [k_crystal_nm]
    type = UniversalShearingAux
    variable = f_crystal_nm
    model = uni
    quantity = crystal_nm
    execute_on = 'final'
  []
  [k_adduct_nm]
    type = UniversalShearingAux
    variable = f_adduct_nm
    model = uni
    quantity = adduct_nm
    execute_on = 'final'
  []
  [k_passive_nm]
    type = UniversalShearingAux
    variable = f_passive_nm
    model = uni
    quantity = passive_nm
    execute_on = 'final'
  []
  [k_pinhole_risk]
    type = UniversalShearingAux
    variable = f_pinhole_risk
    model = uni
    quantity = pinhole_risk
    execute_on = 'final'
  []
  [k_eta]
    type = UniversalShearingAux
    variable = f_eta
    model = uni
    quantity = eta
    execute_on = 'final'
  []
  [k_grain_id]
    type = UniversalShearingAux
    variable = f_grain_id
    model = uni
    quantity = grain_id
    execute_on = 'final'
  []
  [k_theta_deg]
    type = UniversalShearingAux
    variable = f_theta_deg
    model = uni
    quantity = theta_deg
    execute_on = 'final'
  []
  [k_pom_0deg]
    type = UniversalShearingAux
    variable = f_pom_0deg
    model = uni
    quantity = pom_0deg
    execute_on = 'final'
  []
  [k_pom_diag]
    type = UniversalShearingAux
    variable = f_pom_diag
    model = uni
    quantity = pom_diag
    execute_on = 'final'
  []
[]
[Postprocessors]
  [blade_x_um]
    type = UniversalShearingMetric
    model = uni
    quantity = blade_x_um
    execute_on = 'initial timestep_end'
  []
  [drying_front_x_um]
    type = UniversalShearingMetric
    model = uni
    quantity = drying_front_x_um
    execute_on = 'initial timestep_end'
  []
  [crystal_coverage]
    type = UniversalShearingMetric
    model = uni
    quantity = crystal_coverage
    execute_on = 'initial timestep_end'
  []
  [mean_crystal_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_crystal_nm
    execute_on = 'initial timestep_end'
  []
  [mean_free_solute_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_free_solute_nm
    execute_on = 'initial timestep_end'
  []
  [mean_adduct_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_adduct_nm
    execute_on = 'initial timestep_end'
  []
  [mean_passive_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_passive_nm
    execute_on = 'initial timestep_end'
  []
  [mean_solvent_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_solvent_nm
    execute_on = 'initial timestep_end'
  []
  [mean_pinhole_risk]
    type = UniversalShearingMetric
    model = uni
    quantity = mean_pinhole_risk
    execute_on = 'initial timestep_end'
  []
  [ridge_roughness_Ra_nm]
    type = UniversalShearingMetric
    model = uni
    quantity = ridge_roughness_Ra_nm
    execute_on = 'initial timestep_end'
  []
  [order_S2x]
    type = UniversalShearingMetric
    model = uni
    quantity = order_S2x
    execute_on = 'initial timestep_end'
  []
  [order_S4x]
    type = UniversalShearingMetric
    model = uni
    quantity = order_S4x
    execute_on = 'initial timestep_end'
  []
  [order_S6x]
    type = UniversalShearingMetric
    model = uni
    quantity = order_S6x
    execute_on = 'initial timestep_end'
  []
  [order_Sm_x]
    type = UniversalShearingMetric
    model = uni
    quantity = order_Sm_x
    execute_on = 'initial timestep_end'
  []
  [nucleated_grains]
    type = UniversalShearingMetric
    model = uni
    quantity = nucleated_grains
    execute_on = 'initial timestep_end'
  []
  [first_nuc_s]
    type = UniversalShearingMetric
    model = uni
    quantity = first_nuc_s
    execute_on = 'initial timestep_end'
  []
  [solute_balance_error]
    type = UniversalShearingMetric
    model = uni
    quantity = solute_balance_error
    execute_on = 'initial timestep_end'
  []
  [passive_balance_error]
    type = UniversalShearingMetric
    model = uni
    quantity = passive_balance_error
    execute_on = 'initial timestep_end'
  []
  [solvent_balance_error]
    type = UniversalShearingMetric
    model = uni
    quantity = solvent_balance_error
    execute_on = 'initial timestep_end'
  []
  [steps]
    type = UniversalShearingMetric
    model = uni
    quantity = steps
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 1.3125
  end_time = 10.5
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
