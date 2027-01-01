# NTPDarcyAdvection

`NTPDarcyAdvection` adds the upwind advection of a functor $q$ (`advected_quantity`) with the face
mass flux $\dot{m}_f$ of a Darcy-Forchheimer pressure field. This is the same flux that
[NTPDarcyMassFlux](NTPDarcyMassFlux.md) uses for the mass equation, and the shared parameters
(`pressure`, `rho_mobility` and the orifice parameters)
have the same meaning. It is used with `advected_quantity` set to the specific enthalpy (or an
enthalpy rise) for the gas energy equation.

The term is assembled in convective form,
$\rho \mathbf{u} \cdot \nabla q = \nabla \cdot (\rho \mathbf{u} q) - q \nabla \cdot (\rho \mathbf{u})$.
Each cell $P$ receives

\begin{equation}
\sum_f \dot{m}_f A_f \left( q_\mathrm{up} - q_P \right),
\end{equation}

with $q_\mathrm{up}$ the upwind value. At a converged flow ($\sum_f \dot{m}_f A_f = 0$), this equals the
conservative divergence exactly. During the iterations, it keeps a positive diagonal, equal to the sum
of $|\dot{m}_f| A_f$ over the inflow faces, even where the current pressure iterate does not
conserve mass. The conservative form has a zero diagonal in a cell with inflow and no outflow, which
makes the Newton Jacobian singular.

Use the same `inlet_mass_flux` as the pressure Neumann condition, positive
into the domain. The inlet contribution is the imposed mass flow times the
difference between the cell quantity and `boundary_value`. The outlet
contributes zero because the upwind quantity is the cell value. The
tutorial uses specific enthalpy with its inlet value as `boundary_value`.

!syntax parameters /FVKernels/NTPDarcyAdvection

!syntax inputs /FVKernels/NTPDarcyAdvection

!syntax children /FVKernels/NTPDarcyAdvection
