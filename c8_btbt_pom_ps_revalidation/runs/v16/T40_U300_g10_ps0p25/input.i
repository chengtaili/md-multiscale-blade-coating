[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 200
  xmin = 0.0
  xmax = 600
[]
[Problem]
  solve = false
[]
[UserObjects]
  [meniscus]
    type = MeniscusSteadyUO
    nx = 200
    length_um = 600
    gap_um = 10
    blade_land_um = 500.0
    rear_meniscus_R_um = 800.0
    include_couette = true
    c8_mg_ml = 10
    ps_mg_ml = 0.25
    temperature_K = 313.15
    speed_um_s = 300
    v_evap_40C_um_s = 1.356
    ambient_activity = 0.002
    dt_max_s = 0.05
    execute_on = 'initial timestep_end'
  []
[]
[Postprocessors]
  [Q_in_um2_s]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = Q_in_um2_s
    execute_on = 'initial timestep_end'
  []
  [Q_out_um2_s]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = Q_out_um2_s
    execute_on = 'initial timestep_end'
  []
  [Q_evap_um2_s]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = Q_evap_um2_s
    execute_on = 'initial timestep_end'
  []
  [out_height_nm]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = out_height_nm
    execute_on = 'initial timestep_end'
  []
  [out_C8_nm]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = out_C8_nm
    execute_on = 'initial timestep_end'
  []
  [out_PS_nm]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = out_PS_nm
    execute_on = 'initial timestep_end'
  []
  [out_CB_nm]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = out_CB_nm
    execute_on = 'initial timestep_end'
  []
  [volume_balance_error]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = volume_balance_error
    execute_on = 'initial timestep_end'
  []
  [C8_balance_error]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = C8_balance_error
    execute_on = 'initial timestep_end'
  []
  [PS_balance_error]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = PS_balance_error
    execute_on = 'initial timestep_end'
  []
  [drying_front_xi_um]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = drying_front_xi_um
    execute_on = 'initial timestep_end'
  []
  [max_dH_dt_um_s]
    type = MeniscusSteadyMetric
    model = meniscus
    quantity = max_dH_dt_um_s
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 1.0625
  end_time = 8.5
[]
[Outputs]
  file_base = result
  [csv]
    type = CSV
    execute_on = 'initial timestep_end'
  []
  [console]
    type = Console
    execute_on = 'final'
    output_nonlinear = false
    output_linear = false
  []
[]
