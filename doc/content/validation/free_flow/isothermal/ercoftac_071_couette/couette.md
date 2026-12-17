# Turbulent plane Couette flow

!tag name=Turbulent plane Couette flow
     image=../../media/validation/free_flow/isothermal/ercoftac_071_couette/profile.png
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
[Bech et al. (1995)](https://doi.org/10.1017/S0022112095000747) report a friction
Reynolds number of $Re_\tau = 82.2$ at $Re = U_w h/\nu = 1300$.

The steady mean velocity varies only across the gap. A single streamwise cell with
equal pressure at both ends represents this fully developed flow. The mean
wall-normal velocity is zero, so the advection terms vanish. The calculation uses
$h = U_w = \rho = 1$, the SIMPLE solver, and the standard two-layer
$k$–$\epsilon$ model with the Wolfstein length scales. The turbulent viscosity
vanishes at the plates. The default mesh has 100 uniform cells across the gap,
placing the first cell center at $y^+ \approx 0.81$.

## Comparison with direct numerical simulation

The file `umean.csv` contains the 35 pairs of wall distance and mean velocity from
[ERCOFTAC umean.dat](http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case071:umean.dat).
The DNS gives velocity relative to the nearest plate. For each distance $d$,
the test interpolates $1 + u(d)/U_w$ and $1 - u(2h-d)/U_w$ to the DNS locations,
including the no-slip values in the interpolation. It computes the root mean
square error over both halves. The test also estimates $Re_\tau$ at each plate
from the velocity difference between the plate and the nearest cell center.

Since the flow is symmetric, we only show the solution from the lower plate
to the center of the channel. In the bottom panel we subtract the DNS velocity
from the computed velocity at each of the sampling locations. This allows us
to see the differences close to the wall, where the two profiles almost overlap.

!media media/validation/free_flow/isothermal/ercoftac_071_couette/profile.py
       id=couette-071-profile
       caption=Mean velocity relative to the lower plate and difference with respect to the DNS of Bech et al. (1995).

## Reproducing the comparison

To run this case and compare the solution on both sides of the channel with
the DNS data, run the following command from the repository root.

```bash
./run_tests -i validation --re couette_071 -v
```

We check that the RMS error in the normalized velocity is below 0.01 and
that the friction Reynolds number at each plate is within 5% of the DNS
value. MooseDocs generates the figure from the same reference profile we
use for the regression test.

!listing validation/free_flow/isothermal/ercoftac_071_couette/couette.i block=FunctorMaterials
