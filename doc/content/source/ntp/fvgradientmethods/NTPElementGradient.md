# NTPElementGradient

`NTPElementGradient` extends [FVGreenGaussGradient](FVGreenGaussGradient.md)
for the plenum, frits, fuel bed and chamber of a particle-bed element.
[NTPRhieChowMassFlux](NTPRhieChowMassFlux.md) supplies the normal mass mobility
$K = \rho\, \mathbf{n} \cdot M \mathbf{n}$ on each side of an internal face.
For a half-cell length $d$, the conductance is $w = K/d$. Continuity of the normal
pressure flux gives the face pressure used in the momentum gradient,

\begin{equation}
p_f = \frac{w_C p_C + w_N p_N}{w_C + w_N}.
\end{equation}

This keeps the large pressure drop of a thin frit out of the free-channel cell.
Before the first momentum predictor the usual Green-Gauss interpolation applies.

With `include_predictor_jump = true` in the mass flux object, the gradient at
a change of subdomain also accounts for the two normal momentum predictors.
Write $h_i = \rho_i(\mathbf H_i/A_i)\cdot\mathbf n$ using the same normal
from $C$ to $N$. Equating $-h_C-w_C(p_f-p_C)$ and $-h_N-w_N(p_N-p_f)$ gives

\begin{equation}
p_f = \frac{w_C p_C + w_N p_N + h_N - h_C}{w_C + w_N}.
\end{equation}

This relation is exact for a one-dimensional series connection. The
half-cell lengths on a tapered mesh use the projection on the face normal.

When `channel_blocks` is set, each velocity component uses its own cell value
on a channel to frit face. The velocity jump across the porous interface then
contributes no shear to the turbulence production. All other variables keep
the standard Green-Gauss interpolation.

The segregated input in `examples/ntp_tutorial/common/element_physics_segregated.i`
registers this method as `green-gauss`, the default for the flow variables.

!syntax parameters /FVGradientMethods/NTPElementGradient

!syntax inputs /FVGradientMethods/NTPElementGradient

!syntax children /FVGradientMethods/NTPElementGradient
