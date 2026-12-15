[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 96
  xmax = 1
[]
[Problem]
  solve = false
[]
[UserObjects]
  [ternary]
    type = TernaryZ
    nz = 96
    end_s = 1.75
    execute_on = 'initial timestep_end'
    height0_um = 1.19879
    phi_C8_0 = 0.009057971014492754
    phi_PS_0 = 0.002857142857142857
    N_C8 = 5.296157
    N_PS = 1672.9835
    chi_C8_PS = 1.0
    chi_C8_CB = 0.5
    chi_PS_CB = 0.4
    gradient_length_um = 0.005
    mobility_C8_um2_s = 5
    mobility_PS_um2_s = 0.20933
    surface_preference = 1.705
    surface_range_um = 0.010
    evaporation_um_s = 1.92
    solvent_remaining_target = 0.022
    initial_wave = 1e-05
    internal_dt_s = 0.0005
  []
[]
[AuxVariables]
  [C8]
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
  [physical_z_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [height_nm]
    family = MONOMIAL
    order = CONSTANT
  []
  [C8_solids_fraction]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[AuxKernels]
  [C8]
    type = TernaryZAux
    variable = C8
    model = ternary
    quantity = C8
    execute_on = 'initial timestep_end'
  []
  [PS]
    type = TernaryZAux
    variable = PS
    model = ternary
    quantity = PS
    execute_on = 'initial timestep_end'
  []
  [CB]
    type = TernaryZAux
    variable = CB
    model = ternary
    quantity = CB
    execute_on = 'initial timestep_end'
  []
  [physical_z_nm]
    type = TernaryZAux
    variable = physical_z_nm
    model = ternary
    quantity = physical_z_nm
    execute_on = 'initial timestep_end'
  []
  [height_nm]
    type = TernaryZAux
    variable = height_nm
    model = ternary
    quantity = height_nm
    execute_on = 'initial timestep_end'
  []
  [C8_solids_fraction]
    type = TernaryZAux
    variable = C8_solids_fraction
    model = ternary
    quantity = C8_solids_fraction
    execute_on = 'initial timestep_end'
  []
[]
[Executioner]
  type = Transient
  dt = 0.02
  end_time = 1.75
[]
[Outputs]
  file_base = result
  [exo]
    type = Exodus
    execute_on = 'initial timestep_end'
  []
[]
