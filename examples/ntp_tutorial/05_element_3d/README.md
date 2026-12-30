# Stage 5: the element in three dimensions

Stages 2–4 assume the element is axisymmetric. In a core it is not: an element next to the edge
of the active core sees a power gradient across it. This stage solves the anchors of stages 3 and
4 in three dimensions, on half of the element (`0 <= theta <= pi`, symmetry planes at `theta = 0`
and `pi`): the Newton Darcy-Forchheimer model with the implicit orifice design, and the segregated
Navier-Stokes model (SIMPLE and PIMPLE) with the orifice designed on the flows.

```bash
open_pronghorn-opt -i mesh_3d.i --mesh-only --allow-unused      # the mesh only
mpirun -n 12 open_pronghorn-opt -i anchor_3d.i ../03_ludewig_anchor/continuation.i \
    ../03_ludewig_anchor/orifice_implicit.i tolerance_3d.i Outputs/file_base=anchor_3d_out
mpirun -n 8 open_pronghorn-opt -i anchor_3d.i ../03_ludewig_anchor/continuation.i \
    ../03_ludewig_anchor/orifice_implicit.i tolerance_3d.i tilt=0.05 \
    Executioner/dtmin=1e-6 Executioner/error_on_dtmin=false \
    Outputs/file_base=anchor_3d_tilt_out
python3 plot_3d.py anchor_3d_out.e:"no tilt" anchor_3d_tilt_out.e:"tilt 0.05"   # transverse.png

# segregated Navier-Stokes model (linear FV)
mpirun -n 8 open_pronghorn-opt -i element_simple_3d.i  # cold flow
mpirun -n 8 open_pronghorn-opt -i anchor_simple_3d.i \
    ../04_navier_stokes/orifice_flow.i orifice_sectors=8  # SIMPLE, 1 GW
mpirun -n 8 open_pronghorn-opt -i anchor_pimple_3d.i \
    ../04_navier_stokes/orifice_flow.i orifice_sectors=8  # PIMPLE, 1 GW
mpirun -n 8 open_pronghorn-opt -i anchor_pimple_3d.i \
    ../04_navier_stokes/orifice_flow.i t_end=10 pimple_steady_state_detection=false \
    Outputs/file_base=anchor_pimple_3d_rings_out                           # ring orifice: excursion
```

## Model

- **Mesh.** `element_mesh_3d.i` extrudes the reference strip of the axisymmetric mesh in a third
  coordinate and maps it onto the cones in cylindrical coordinates about the element axis `y`
  (`n_theta` cells over the half element). The axis, where the cells would collapse, is a
  0.4 mm symmetry cylinder.
- **Faceting.** The faceted annuli are 2.5 % smaller than the circular ones at `n_theta = 8`. The
  inlet mass flux therefore uses the mesh inlet area (`AreaPostprocessor`), and the power density
  is scaled by the exact over the meshed bed volume. The flow and power of the half element are
  then exact on any mesh.
- **Physics.** The physics, closures, continuation and orifice design are the stage-3 inputs.
  `anchor_3d.i` includes `../03_ludewig_anchor/anchor_body.i`. Two changes make the materials
  dimension-independent: the duct mobility treats both `x` and `z` as transverse, and the cell
  mass flux has three components.
- **Tolerance.** `tolerance_3d.i` raises the absolute tolerance of the continuation steps to
  1e-5. The 3-D residual has a higher round-off floor. Check the integrated mass and energy
  balances at the converged state.
- **Power tilt.** The power density is the axial anchor shape times `1 + tilt x / r_bed(z)`. This
  is a linear power gradient across the element, symmetric about `z = 0`. It does not change the
  element power.

## Results

| | axisymmetric (stage 3) | 3-D, no tilt |
|---|---|---|
| mixed outlet gas temperature | 2989.4 K | 2989.4 K |
| largest fuel temperature | 3193.2 K | 3197.1 K |
| inlet pressure | 7.841 MPa | 7.836 MPa |
| orifice multiplier, exit slice | 20.63 | 20.63 |
| absolute relative energy imbalance | below 1e-9 | below 1e-8 |

Without a tilt, the 3-D solution is axisymmetric to plotting accuracy and reproduces the
axisymmetric anchor. The largest fuel temperature differs by 0.12 % and the inlet pressure by
0.06 %. This verifies the 3-D model against the 2-D one.

For the tilts below, the continuation stops at the minimum step before full power. The orifice of the anchor is a set
of rings: it shapes the flow along the element, not around it. A transverse power gradient
drives the same flow excursion as the axial one, now around the circumference.

| power tilt (±, across the element) | largest power reached (fraction of design) |
|---|---|
| 0 | 1.00 |
| 0.01 | 0.513 |
| 0.05 | 0.178 |
| 0.15 | 0.050 |

At the turning point of the `tilt = 0.05` element:

- **Gas.** The ±5 % power difference has become a +47 % / −24 % spread of the gas temperature
  rise around the element.
- **Fuel.** The largest fuel temperature rise is 2.2 times the mean gas rise on the hot side,
  against 1.07 times without a tilt.

## Segregated Navier-Stokes model in 3-D

The cold-flow case starts from `segregated_plug_velocity`. The axial velocity
in the plenum falls from the inlet value to zero at the closed end. The
velocity in the chamber increases toward the outlet. This gives a finite
advective contribution in the first SIMPLE momentum solve. PIMPLE can
start from rest because its time derivative bounds the mobility by `dt / rho`.

At eight azimuthal cells, the cold SIMPLE pressure drop is 11.99 kPa.
The axisymmetric result is 11.6 kPa. The relative mass imbalance of the
3-D calculation is below 1e-9.

### Ring and column orifices

The default ring design assigns one resistance per axial slice. All sectors
in that slice share a multiplier, so the design cannot correct a redistribution
of flow around the circumference. The ring case in the longer suite measures
the growth of the azimuthal temperature difference during the PIMPLE ramp.

With `orifice_sectors=8`, `NTPElementColumnsDivision` divides each of the
12 slices into eight sectors. The design then uses the flow and power of
each of the 96 columns. Check the final power fraction, the mass and energy
balances and the remaining fuel temperature variation around the element.

For the specified power and flow, the expected mixed temperature is 2989.42 K
in three dimensions, compared with 2989.81 K for the axisymmetric SIMPLE
calculation. The normalized 3-D source deposits 26.916 MW per whole element.
The trapezoidal cells of the axisymmetric mesh give 26.920 MW.

**Energy balance in 3-D.** The cells of the 3-D mesh are mapped onto cones, so their faces are not
planar. The finite-volume kernels use the exact cell volume; the first-order element quadrature of
`ElementIntegralFunctorPostprocessor` and `VolumePostprocessor` overestimates it, by 6.0e-4 at
`nz = 6` and 1.5e-4 at `nz = 12`. The segregated postprocessors therefore integrate the power and
the bed volume with `NTPFVCellIntegral`, the sum over the finite-volume cells. With the quadrature
integrals the energy balance error was -1.5e-4 at every power, that volume difference exactly.

### Turbulent channels in 3-D

Include the common turbulence input and its 3-D velocity components. The
following case uses four cells across each free channel and includes the
radiative and dispersion terms in the beds.

```bash
mpirun -n 12 open_pronghorn-opt -i anchor_simple_3d.i ../04_navier_stokes/orifice_flow.i \
    ../common/channel_turbulence.i ../common/channel_turbulence_3d.i orifice_sectors=8 \
    n_ch=4 n_pl=4 n_ramp=30 simple_fixed_point=200 simple_iterations=600 \
    bed_emissivity=0.8 bed_dispersion=0.1 segregated_static_outputs=csv
```

Compare `T_fuel_max`, `p_in` and the static and mixed outlet temperatures
with the one-cell calculation. The longer suite checks that the column
design reaches full power with absolute relative mass and energy imbalances
below 1e-8 and 1e-7, respectively.
