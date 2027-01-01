# Stage 3: the 1 GW anchor

The anchor is Ludewig et al.'s Design 1 at 1 GW, 7 MPa chamber pressure and a 3000 K outlet,
with 37 elements. This stage reaches it with the Newton Darcy-Forchheimer model by a steady
power continuation. The cold-frit orifice is designed together with the flow.

```bash
mpirun -n 4 open_pronghorn-opt -i anchor.i continuation.i orifice_implicit.i Outputs/file_base=anchor_out
mpirun -n 4 open_pronghorn-opt -i anchor.i continuation.i orifice_implicit.i stability.i
```

The inputs are:

- `anchor.i`: the element, its mesh and the 1 GW power distribution. It includes
  `anchor_body.i`, which also serves the 3-D stage. The fuel-bed power density averages
  4e10 W/m³, with the inlet-peaked axial shape of the published anchor (12 slices, from 1.28 to
  0.82).
- `continuation.i`: the time variable becomes a continuation parameter (THEORY.md 6.1). Each step
  is a steady Newton solve started from the previous one. The power fraction runs as follows:
  - 0 (cold flow), then
  - 5 % up to `t_design`, then
  - a linear ramp to 1 at `t = 1`.
- `stability.i`: after the anchor, the orifice is frozen and the element is marched in physical
  time (see below).
- `orifice_implicit.i`: the orifice `chi_j = exp(lambda_j)` of each axial slice is a scalar
  unknown of the Newton system (`NTPSliceUniformityConstraint`). Its equations make every slice's
  gas outlet temperature equal to the mean over the slices, with the mean of `lambda` fixed at
  `orifice_level = 2`. The design is switched on gradually at 5 % power, between `design_on` and
  `design_full`.

## Results

| quantity | this model | one-dimensional reference model |
|---|---|---|
| element power | 26.92 MW | 1 GW / 37 (design) |
| mixed outlet gas temperature | 2989.4 K | 2988.6 K |
| largest fuel temperature | 3193 K | |
| inlet pressure | 7.84 MPa | |
| orifice multiplier, inlet slice → exit slice | 0.15 → 20.6 | |
| energy balance (H_out − H_in − Q)/Q | −3e-10 | |
| absolute relative mass imbalance | below 1e-12 | |

The mixed outlet temperature follows from the first law with the hydrogen model of stage 1. It
is within 0.03 % of the one-dimensional channel model this tutorial reproduces, which uses the
same hydrogen model and anchor state. The orifice is the result specific to the 2-D model: it opens
the inlet slice, where the power peaks, and throttles the cold frit more and more towards the exit
end.

## Power continuation with a uniform frit

With a uniform cold frit the continuation reaches about 8.5 % of design power.
Uniformly increasing the resistance lowers that value to 3.3 % for `chi = 30`
and 2.0 % for `chi = 100`. A hotter slice loses density, takes less flow and
heats further. These values mark the last converged states on this branch.

```bash
open_pronghorn-opt -i anchor.i continuation.i s_design=0.3 t_design=0.6 \
    Executioner/dtmin=1e-6 Executioner/error_on_dtmin=false
```

Repeat with `cold_frit_multiplier=30` or `cold_frit_multiplier=100`.
Each calculation stops at the minimum step size. With the orifice design
active, the constraint fixes the mean of the logarithms. This leaves every
slice free to change resistance. `NTPDarcyMassFluxFunctorMaterial` also
keeps the mass flux in the heat-transfer correlation in the Newton Jacobian.

## Response to a power perturbation

At `t_freeze = 1.05`, `stability.i` holds the orifice profile fixed. It enables
gas mass storage with `PWCNSFVMassTimeDerivative` and the gas and particle
energy storage terms. The particle heat capacity is 2.5e6 J/(m³ K).
The power in the middle slice increases by 10 % for 0.1 s.

In this calculation the slice outlet rises 142 K above the steady value
and the peak fuel temperature reaches 3345 K. Both relax toward their initial
values with an e-folding time of about 2.0 s. This test describes the
response of the coupled model to this perturbation. The pseudo-time steps
in stage 4 include a lagged density and an artificial particle heat capacity.

## Mesh

`nz` and the radial cells can be changed on the command line. The orifice has one component per
axial cell, so its order must follow `nz`:

```bash
open_pronghorn-opt -i anchor.i continuation.i orifice_implicit.i nz=24 log_chi_order=TWENTYFOURTH
```

A coarse version of this run is the regression test `test/tests/ntp/element_anchor`.
