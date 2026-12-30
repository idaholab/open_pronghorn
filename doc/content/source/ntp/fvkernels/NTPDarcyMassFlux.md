# NTPDarcyMassFlux

`NTPDarcyMassFlux` assembles the pressure equation of the coupled fuel element.
The superficial mass flux along the face normal is

\begin{equation}
\dot{m}_f = -(\rho M)_f \nabla p_f \cdot \mathbf{n}_f .
\end{equation}

Each side evaluates `rho_mobility` at the face with the compact face pressure
gradient. This matters when an entire frit is represented by one cell.
The two half cells act as resistances in series. For the element $C$ and
neighbor $N$, the component-wise harmonic interpolation is

\begin{equation}
(\rho M)_f^{-1} = \frac{1-g_C}{(\rho M)_C} + \frac{g_C}{(\rho M)_N}.
\end{equation}

Here $1-g_C$ is the fraction of the center-to-center segment in $C$. A boundary
face takes the interior mobility. [NTPDarcyAdvection](NTPDarcyAdvection.md),
[NTPDarcyMassFluxFunctorMaterial](NTPDarcyMassFluxFunctorMaterial.md) and
[NTPDarcyFluxIntegral](NTPDarcyFluxIntegral.md) use the same face calculation.

For a cold frit with a solved orifice, `mesh_division` assigns each cell to
a slice $j$. Within `orifice_blocks`, the mobility is divided by $\exp(\lambda_j)$
before interpolation. Coupling `orifice_log_multiplier` to the scalar variable
of [NTPSliceUniformityConstraint](NTPSliceUniformityConstraint.md) includes the
orifice derivatives in the pressure Jacobian.

!syntax parameters /FVKernels/NTPDarcyMassFlux

!syntax inputs /FVKernels/NTPDarcyMassFlux

!syntax children /FVKernels/NTPDarcyMassFlux
