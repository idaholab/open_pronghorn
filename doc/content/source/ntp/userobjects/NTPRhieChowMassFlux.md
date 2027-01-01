# NTPRhieChowMassFlux

`NTPRhieChowMassFlux` is a [RhieChowMassFlux](RhieChowMassFlux.md) for the segregated
(SIMPLE/PIMPLE) solvers in flows with steps of many orders of magnitude in the momentum diagonal,
as between the free channels and the packed beds of a particle-bed fuel element. The cell momentum
balance is $\mathbf{u}_C = -M_C (\nabla p_C + \mathbf{f}_C)$, with $M = V/A$ the cell mobility and
$\mathbf{f} = \mathbf{H}/V$ the force density of the off-diagonal and source terms. The base class
interpolates $\rho M$ and $\rho M \mathbf{f}$ linearly to the faces. Across a step in $M$, this gives
the face the mobility of the more permeable side, so a porous layer one cell thick loses its flow
resistance. The NTP object combines the two half cells in series,

\begin{equation}
\dot{m}_f = -(\rho M)_f \left[ (\nabla p)_f + \mathbf{f}_f \right] \cdot \mathbf{n}, \quad
(\rho M)_f = \frac{1}{(1 - g_C)/(\rho M)_C + g_C/(\rho M)_N}, \quad
\mathbf{f}_f = (1 - g_C)\, \mathbf{f}_C + g_C\, \mathbf{f}_N .
\end{equation}

The momentum predictor supplies the same normal mobilities to
[NTPElementGradient](NTPElementGradient.md). The pressure gradient then uses
the face pressure consistent with these two resistances. The tests in
`test/tests/ntp/rhie_chow_series` compare the pressure drop with the analytical
solution for equal and unequal cell widths. Set `include_predictor_jump = true`
to include the difference of the two normal momentum predictors when
reconstructing the interface pressure for the cell gradient. This option
leaves the face mass flux formula unchanged. A source in only one layer
tests both the pressure drop and the uniformity of the cell velocities.

On walls and symmetry planes with a zero normal pressure gradient, the
coefficient is made isotropic using its normal component. A tangential
pressure gradient would otherwise drive mass through the inclined outer
wall or the cut plane of a sector.

Use the name `ins_rhie_chow_interpolator` so the flow physics uses this
object for the pressure correction and advective fluxes.

!syntax parameters /UserObjects/NTPRhieChowMassFlux

!syntax inputs /UserObjects/NTPRhieChowMassFlux

!syntax children /UserObjects/NTPRhieChowMassFlux
