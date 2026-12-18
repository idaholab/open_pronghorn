# Turbulent plane Couette flow

!tag name=Turbulent plane Couette flow
     image=../../media/validation/free_flow/isothermal/ercoftac_071_couette/couette_icon.png
     description=Wall-driven turbulence at Reynolds number 1300
     pairs=compressibility:incompressible
           heattransfer:isothermal
           convection_type:forced
           transient:steady
           flow_regime:turbulent
           fluid:fictional
           flow_configuration:free-flow
           number_of_phases:one

## Problem description

In [ERCOFTAC case 071](http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case071),
two parallel plates move in opposite directions at speeds $-U_w$ and $+U_w$.
The gap is $2h$. Wall motion drives the flow with no imposed pressure gradient.
The direct numerical simulation (DNS) of [!cite](bech1995investigation) gives a friction
Reynolds number of $Re_\tau = 82.2$ at $Re = U_w h/\nu = 1300$.
This Reynolds number is well above transition. The laminar solution, a linear velocity
profile with $Re_\tau = \sqrt{Re} \approx 36$, would underpredict the friction Reynolds
number by more than half.

The steady mean velocity varies only across the gap. A single streamwise cell with
equal pressure at both ends represents this fully developed flow. The mean
wall-normal velocity is zero, so the advection terms vanish. The calculation uses
$h = U_w = \rho = 1$, the SIMPLE solver, and the standard two-layer
$k$–$\epsilon$ model (`k_epsilon_variant = StandardTwoLayer`). We validate two variants
that share the input and differ only in the near-wall length scales of
[kEpsilonTwoLayerFunctorMaterial.md]: the Wolfstein formulation
[!cite](wolfstein1969velocity) and the Norris-Reynolds formulation
[!cite](norris1975oneequation). The turbulent viscosity
vanishes at the plates. The default mesh has 100 uniform cells across the gap,
placing the first cell center at $y^+ \approx 0.81$.

### Choice of near-wall treatment

At $Re_\tau \approx 82$, $y^+ = 30$ lies at $y/h \approx 0.37$, so the flow has
almost no logarithmic layer and wall functions do not apply. The flow must be resolved
to the wall, where the high-Reynolds-number $k$–$\epsilon$ model is not valid. The
two-layer model solves the $k$ equation everywhere. In the viscosity-affected region,
$Re_d = \sqrt{k}\,d/\nu < 60$, it computes $\epsilon$ and $\mu_t$ from wall-distance
length scales instead (see [kEpsilonTwoLayerFunctorMaterial.md]). Here that region
reaches $d/h \approx 0.4$ from each plate. Because the shear stress is constant
across the gap, $Re_\tau$ depends directly on this near-wall treatment.

!media media/validation/free_flow/isothermal/ercoftac_071_couette/couette_icon.py
       image_name=couette_icon.png
       id=couette-071-flow
       style=width:50%;margin-left:auto;margin-right:auto;text-align:center
       caption=Computed mean velocity between the plates, which move in opposite directions. The arrows show the velocity profile, with thin near-wall layers and an almost linear core.

## Modeling parameters

!table id=tab:couette-props caption=Nondimensional parameters of the case.
| Parameter | Value |
| --- | --- |
| Density, $\rho$ | $1$ |
| Plate speed, $U_w$ | $1$ |
| Channel half-width, $h$ | $1$ |
| Dynamic viscosity, $\mu$ | $1/Re = 1/1300$ |
| Initial $k$ | $0.01$ |
| Initial $\epsilon$ | $0.002$ |
| $\sigma_k$ | $1.0$ |
| $\sigma_\epsilon$ | $1.3$ |

!table id=tab:couette-bcs caption=Boundary conditions. A one-term expansion takes the face value from the adjacent cell.
| Quantity | Plates (`bottom`, `top`) | Inlet and outlet (`left`, `right`) |
| --- | --- | --- |
| +Velocity+ $u$ | Dirichlet, $-U_w$ and $+U_w$ | One-term expansion |
| +Velocity+ $v$ | Dirichlet, $0$ | One-term expansion |
| +Pressure+ | One-term expansion | Dirichlet, $0$ |
| +TKE+ | One-term expansion, with implicit wall-cell production and destruction in [kEpsilonTKESourceSink.md] (`wall_treatment = neq`) | One-term expansion |
| +TKED+ | One-term expansion, with the two-layer $\epsilon$ imposed in wall cells by [kEpsilonTKEDSourceSink.md] | One-term expansion |
| $\mu_t$ | Dirichlet, $0$ | One-term expansion |

The full input file is embedded below.

!listing validation/free_flow/isothermal/ercoftac_071_couette/couette.i

## Comparison with direct numerical simulation

The reference data are the 35 pairs of wall distance and mean velocity from the
[ERCOFTAC database](http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case071:umean.dat).
The DNS gives velocity relative to the nearest plate. For each distance $d$,
the test interpolates $1 + u(d)/U_w$ and $1 - u(2h-d)/U_w$ to the DNS locations,
including the no-slip values in the interpolation. It computes the root mean
square and the maximum absolute error over both halves. The test also estimates $Re_\tau$ at each plate
from the velocity difference between the plate and the nearest cell center.

Since the flow is symmetric, we only show the solution from the lower plate
to the center of the channel. In the bottom panel we subtract the DNS velocity
from the computed velocity at each of the sampling locations. This allows us
to see the differences close to the wall, where the two profiles almost overlap.

!media media/validation/free_flow/isothermal/ercoftac_071_couette/couette_plot.py
       image_name=couette_profile.png
       id=couette-071-profile
       style=width:50%;margin-left:auto;margin-right:auto;text-align:center
       caption=Mean velocity relative to the lower plate for both two-layer variants, and difference with respect to the DNS of Bech et al. (1995) together with the maximum error allowed by the validation test.

## Reproducing the comparison

To run both variants and compare the solution on both sides of the channel with
the DNS data, run the following command from the repository root.

```bash
./run_tests -i validation --re ercoftac_071_couette -v
```

For each variant we check that the RMS error in the normalized velocity is below
0.01, that the largest error at any DNS location is below 0.02, and that the
friction Reynolds number at each plate is within 5% of the DNS value.

## Performance Chart

!alert note
The following figure showcases the measured total runtime of the problem over the different
commit history. We utilized INL's High-Performance Computational resources to run these
simulations so runtimes might vary depending on which physical resource the job got allocated.

!media media/validation/free_flow/isothermal/ercoftac_071_couette/couette_performance.py
       image_name=couette_performance.png
       id=fig:couette_performance
       caption=Runtime of both plane Couette validation cases over the latest commits.
       style=width:75%;margin-left:auto;margin-right:auto;text-align:center
