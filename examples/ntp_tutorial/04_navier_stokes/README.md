# Stage 4. Segregated Navier-Stokes solution

The plenum decelerates as gas enters the cold frit. The resulting pressure
recovery changes the flow split from stage 3. Here we adjust the resistance
of each slice using its mass flow through the plenum to frit interface.

```bash
open_pronghorn-opt -i anchor_simple.i orifice_flow.i Outputs/file_base=anchor_simple_out
open_pronghorn-opt -i anchor_pimple.i orifice_flow.i Outputs/file_base=anchor_pimple_out
```

## Orifice design

`NTPRhieChowSliceFlow` sums the Rhie-Chow fluxes in each slice.
`NTPOrificeFlowDesignAux` adjusts the logarithm of the cold-frit drag
multiplier until each slice receives a fraction of the total mass flow
equal to its fraction of the fission power. The mean logarithm is held at
`orifice_level = 4`. The update is given in [Section 4.5](../THEORY.md).

SIMPLE ramps the power over 50 fixed-point iterations and holds it for
another 150. The CSV column `n_solves` counts these iterations. PIMPLE ramps
over 20 s of pseudo-time. Its mass equation stores the lagged density.
The density stays fixed during each pressure correction and is updated
between steps. The artificial particle heat capacity controls the approach
to steady state.

| Quantity at design power | SIMPLE | PIMPLE |
|---|---|---|
| Mixed outlet gas temperature | 2989.81 K | 2989.81 K |
| Largest fuel temperature | 3185 K | 3185 K |
| Inlet pressure | 8.868 MPa | 8.866 MPa |
| Cold-frit multiplier | 1.04 to 133 | 1.05 to 133 |
| Slice temperature spread divided by mean rise | 1.2e-3 | 1.1e-3 |
| Absolute relative energy imbalance | 1.1e-8 | 4.2e-10 |
| Absolute relative mass imbalance | 3.0e-13 | 8.9e-11 |

To compare against the stage 3 design, run

```bash
python3 extract_orifice.py ../03_ludewig_anchor/anchor_out.csv
diff orifice_profile.i orifice_profile_generated.i
```

Without `orifice_flow.i` the two inputs use the stored Newton profile. It
can starve the middle slices during the ramp. To freeze the flow-based
design after 200 updates, set `simple_fixed_point=300 orifice_max_updates=200`.
Drift in those iterations measures convergence of the segregated scheme.
Stage 3 tests the response to a power perturbation in physical time.

## Resolving the channels

With one cell across a channel, the wall friction is a duct correlation.
For resolved channels use the OpenPronghorn k-epsilon model with wall
functions on the solid walls.

```bash
open_pronghorn-opt -i ../02_element/element_simple_rz.i \
    ../common/channel_turbulence.i ../common/channel_turbulence_rz.i \
    n_ch=8 n_pl=8 simple_fixed_point=20 simple_iterations=600
```

The cold pressure drop is 3.91 kPa for eight cells across each channel.
`NTPElementGradient` excludes the jump in superficial velocity at each frit
from the strain rate. The RZ strain includes the circumferential component
`u_r/r`. The turbulence variables cover the flow mesh so that advection uses
the same oriented mass flux as the momentum equation. Only the free channels
solve transport equations. The hot frit supplies the inlet values for the
chamber, and harmonic diffusion gives zero turbulent flux into the beds.

For the longer calculation at power, run

```bash
open_pronghorn-opt -i anchor_simple.i orifice_flow.i \
    ../common/channel_turbulence.i ../common/channel_turbulence_rz.i \
    n_ch=8 n_pl=8 simple_iterations=600
```

Add `bed_emissivity=0.8 bed_dispersion=0.1 segregated_static_outputs=csv`
to include radiation and thermal dispersion in the packed beds and report
the static outlet temperature. Compare the energy balance, the peak fuel
temperature and the slice spread with the one-cell calculation.

The long cases check for full power, the first-law mixed temperature of
2989.81 K, and absolute relative mass and energy imbalances below 1e-8
and 1e-7, respectively.
