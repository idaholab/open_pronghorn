# Analytical drops for the imposed superficial velocity.
[Postprocessors]
  [dp_kta]
    type = ParsedPostprocessor
    expression = 'Re := ${rho} * ${u} * ${d} / (${mu} * (1 - ${eps})); (320 / Re + 6 / Re^0.1) * ${L} * (1 - ${eps}) / (${eps}^3 * ${d}) * 0.5 * ${rho} * ${u}^2'
  []
  [dp_ergun]
    type = ParsedPostprocessor
    expression = '(150 * ${mu} * (1 - ${eps})^2 / (${eps}^3 * ${d}^2) * ${u} + 1.75 * ${rho} * (1 - ${eps}) / (${eps}^3 * ${d}) * ${u}^2) * ${L}'
  []
  [error_kta]
    type = ParsedPostprocessor
    pp_names = 'dp dp_kta'
    expression = 'dp / dp_kta - 1'
  []
  [error_ergun]
    type = ParsedPostprocessor
    pp_names = 'dp dp_ergun'
    expression = 'dp / dp_ergun - 1'
  []
[]
