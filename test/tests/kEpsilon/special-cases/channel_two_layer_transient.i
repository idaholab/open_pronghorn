!include channel_ERCOFTAC_buoyant.i

[LinearFVKernels]
  [u_time]
    type = LinearFVTimeDerivative
    variable = vel_x
    factor = rho_functor
  []
  [v_time]
    type = LinearFVTimeDerivative
    variable = vel_y
    factor = rho_functor
  []
  [temperature_time]
    type = LinearFVTimeDerivative
    variable = T
    factor = rho_cp
  []
  [k_time]
    type = LinearFVTurbulentTimeDerivative
    variable = TKE
    factor = rho_functor
  []
  [epsilon_time]
    type = LinearFVTurbulentBlendedTimeDerivative
    variable = TKED
    factor = rho_functor
    walls = ${walls}
    blending_factor = two_layer_lambda
  []
[]

[FunctorMaterials]
  [heat_capacity]
    type = ParsedFunctorMaterial
    property_name = rho_cp
    functor_names = rho_functor
    expression = '${cp} * rho_functor'
  []
[]

[Executioner]
  type := PIMPLE
  dt = 0.1
  num_steps = 3
  continue_on_max_its := false
[]

[Outputs/csv]
  create_final_symlink = true
[]
