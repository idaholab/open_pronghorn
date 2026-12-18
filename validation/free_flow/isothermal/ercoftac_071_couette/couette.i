# ERCOFTAC 071, Bech et al. (1995). Fully developed plane Couette flow.
# h = U_w = rho = 1. The plates at y = 0, 2 move at -U_w and +U_w.
Re = 1300
mu = '${fparse 1 / Re}'
walls = 'bottom top'
ny = 100
sigma_k = 1.0
sigma_eps = 1.3

[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 1
  ny = ${ny}
  ymax = 2
[]

[Problem]
  linear_sys_names = 'u_sys v_sys p_sys k_sys eps_sys'
  previous_nl_solution_required = true
[]

[GlobalParams]
  rho = 1
  mu = ${mu}
  u = vel_x
  v = vel_y
  k_epsilon_variant = StandardTwoLayer
  wall_treatment = neq
[]

[Variables]
  [vel_x]
    type = MooseLinearVariableFVReal
    solver_sys = u_sys
  []
  [vel_y]
    type = MooseLinearVariableFVReal
    solver_sys = v_sys
  []
  [pressure]
    type = MooseLinearVariableFVReal
    solver_sys = p_sys
  []
  [k]
    type = MooseLinearVariableFVReal
    solver_sys = k_sys
    initial_condition = 0.01
  []
  [eps]
    type = MooseLinearVariableFVReal
    solver_sys = eps_sys
    initial_condition = 0.002
  []
[]

[UserObjects]
  [rc]
    type = RhieChowMassFlux
    pressure = pressure
    p_diffusion_kernel = p_diffusion
    pressure_projection_method = consistent
  []
[]

[FVInterpolationMethods]
  [upwind]
    type = FVAdvectedUpwind
  []
[]

# The mean fields depend only on y and v = 0, so all advection terms vanish.
[LinearFVKernels]
  [u_advection_stress]
    type = LinearWCNSFVMomentumFlux
    variable = vel_x
    momentum_component = x
    mu = mu_eff
    rhie_chow_user_object = rc
    advected_interp_method_name = upwind
    use_deviatoric_terms = true
    use_nonorthogonal_correction = false
  []
  [v_advection_stress]
    type = LinearWCNSFVMomentumFlux
    variable = vel_y
    momentum_component = y
    mu = mu_eff
    rhie_chow_user_object = rc
    advected_interp_method_name = upwind
    use_deviatoric_terms = true
    use_nonorthogonal_correction = false
  []
  [u_pressure]
    type = LinearFVMomentumPressure
    variable = vel_x
    pressure = pressure
    momentum_component = x
  []
  [v_pressure]
    type = LinearFVMomentumPressure
    variable = vel_y
    pressure = pressure
    momentum_component = y
  []
  [p_diffusion]
    type = LinearFVPressureCorrectionDiffusion
    variable = pressure
    diffusion_tensor = Ainv
    use_nonorthogonal_correction = false
  []
  [divergence]
    type = LinearFVDivergence
    variable = pressure
    face_flux = HbyA
    force_boundary_execution = true
  []
  [k_diffusion]
    type = LinearFVTurbulentDiffusion
    variable = k
    diffusion_coeff = mu_eff_k
    use_nonorthogonal_correction = false
  []
  [k_source]
    type = kEpsilonTKESourceSink
    variable = k
    epsilon = eps
    mu_t = mu_t
    walls = ${walls}
  []
  [eps_diffusion]
    type = LinearFVTurbulentBlendedDiffusion
    variable = eps
    diffusion_coeff = mu_eff_eps
    use_nonorthogonal_correction = false
    walls = ${walls}
    blending_factor = two_layer_lambda
  []
  [eps_source]
    type = kEpsilonTKEDSourceSink
    variable = eps
    tke = k
    mu_t = mu_t
    walls = ${walls}
    wall_distance = wall_distance
    two_layer_lambda = two_layer_lambda
    two_layer_epsilon = two_layer_epsilon
  []
[]

[LinearFVBCs]
  [lower_plate]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = vel_x
    boundary = bottom
    functor = -1
  []
  [upper_plate]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = vel_x
    boundary = top
    functor = 1
  []
  [no_penetration]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = vel_y
    boundary = ${walls}
    functor = 0
  []
  [pressure]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = pressure
    boundary = 'left right'
    functor = 0
  []
  [wall_viscosity]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = mu_t
    boundary = ${walls}
    functor = 0
  []
[]

[AuxVariables]
  [mu_t]
    type = MooseLinearVariableFVReal
    initial_condition = 0.005
  []
  [wall_distance]
    type = MooseVariableFVReal
  []
[]

[AuxKernels]
  [distance]
    type = WallDistanceAux
    variable = wall_distance
    walls = ${walls}
    execute_on = INITIAL
  []
  [viscosity]
    type = kEpsilonViscosity
    variable = mu_t
    tke = k
    epsilon = eps
    walls = ${walls}
    wall_distance = wall_distance
    two_layer_lambda = two_layer_lambda
    two_layer_mu_t = two_layer_mu_t
    execute_on = NONLINEAR
  []
[]

[FunctorMaterials]
  [mu_eff]
    type = FunctorEffectiveDynamicViscosity
    property_name = mu_eff
    mu_t = mu_t
    mu_t_inverse_factor = 1
  []
  [mu_eff_k]
    type = FunctorEffectiveDynamicViscosity
    property_name = mu_eff_k
    mu_t = mu_t
    mu_t_inverse_factor = ${sigma_k}
  []
  [mu_eff_eps]
    type = FunctorEffectiveDynamicViscosity
    property_name = mu_eff_eps
    mu_t = mu_t
    mu_t_inverse_factor = ${sigma_eps}
  []
  [two_layer]
    type = kEpsilonTwoLayerFunctorMaterial
    tke = k
    wall_distance = wall_distance
  []
[]

[Executioner]
  type = SIMPLE
  rhie_chow_user_object = rc
  momentum_systems = 'u_sys v_sys'
  pressure_system = p_sys
  turbulence_systems = 'k_sys eps_sys'
  momentum_equation_relaxation = 0.9
  pressure_variable_relaxation = 1
  turbulence_equation_relaxation = '1 1'
  turbulence_field_relaxation = '0.4 0.4'
  momentum_absolute_tolerance = 1e-9
  pressure_absolute_tolerance = 1e-9
  turbulence_absolute_tolerance = '1e-9 1e-9'
  momentum_l_abs_tol = 1e-14
  pressure_l_abs_tol = 1e-14
  turbulence_l_abs_tol = 1e-14
  momentum_l_tol = 1e-12
  pressure_l_tol = 1e-12
  turbulence_l_tol = 1e-12
  num_iterations = 2000
  continue_on_max_its = false
[]

[VectorPostprocessors]
  [profile]
    type = LineValueSampler
    start_point = '0.5 ${fparse 1 / ny} 0'
    end_point = '0.5 ${fparse 2 - 1 / ny} 0'
    num_points = ${ny}
    variable = vel_x
    sort_by = y
    execute_on = timestep_end
  []
[]

[Outputs]
  [csv]
    type = CSV
    execute_on = FINAL
    create_final_symlink = true
  []
[]
