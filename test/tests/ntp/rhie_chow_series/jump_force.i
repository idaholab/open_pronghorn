!include two_layer.i

# Drive the flow in the thin layer only. The pressure drop changes by -F_B L_B.
force_b = 25000

[LinearFVKernels/drive]
  type = LinearFVSource
  variable = vel_x
  block = layer_b
  source_density = ${force_b}
[]

[UserObjects/ins_rhie_chow_interpolator]
  include_predictor_jump = true
[]

[Postprocessors]
  [dp_exact]
    expression := '${mu} * ${u} * (${D_A} * ${L_A} + ${D_B} * ${L_B}) - ${force_b} * ${L_B}'
  []
  [umin]
    type = ElementExtremeValue
    variable = vel_x
    value_type = min
  []
  [umax]
    type = ElementExtremeValue
    variable = vel_x
    value_type = max
  []
[]
