# kEpsilonTKESourceSink

`kEpsilonTKESourceSink` is a finite volume elemental kernel that computes the *turbulent source
and sink term for the turbulent kinetic energy equation* in the k–$\epsilon$ family of models.

!alert note
The explanations in this kernel documentation are a summary.
The reader is referred to the [theory](theory/turbulenceModeling.md) for more details if needed.

The turbulent kinetic energy (TKE) equation is written in conservative form as

\begin{equation}
\frac{\partial \rho k}{\partial t} + \nabla \cdot (\rho \mathbf{u} k)
= \nabla \cdot \left[ \left( \mu + \frac{\mu_t}{\sigma_k} \right) \nabla k \right]
+ P_k + G_b + G_{\text{nl}} - \gamma_M - \rho \epsilon,
\end{equation}

where:

- $k$ is the turbulent kinetic energy,
- $\mathbf{u}$ is the mean velocity,
- $\mu$ and $\mu_t$ are the molecular and turbulent dynamic viscosities,
- $\sigma_k$ is the turbulent Prandtl number for $k$ (set through the `scaling_coeff` of the
  turbulent diffusion kernel, not by this kernel),
- $P_k$ is the shear production,
- $G_b$ is the buoyancy production,
- $G_{\text{nl}}$ is the production due to nonlinear Reynolds stresses,
- $\gamma_M$ is a compressibility correction, and
- $\epsilon$ is the dissipation rate supplied by the $\epsilon$-equation.

All source terms ($P_k$, $G_b$, $G_{\text{nl}}$, $\gamma_M$) are per unit volume
(e.g. $P_k = \mu_t S^2$), so they already include the density.

`kEpsilonTKESourceSink` forms the *source and sink terms* for the k-equation by computing
the combination

\begin{equation}
\text{source} = P_k + G_b + G_{\text{nl}} - \gamma_M - \rho \epsilon,
\end{equation}

with expressions that depend on the chosen k–$\epsilon$ variant and options.

The kernel is designed to be used together with:

- [kEpsilonTKEDSourceSink.md] for the $\epsilon$-equation, and
- [kEpsilonViscosity.md] for the turbulent viscosity $\mu_t$.

## Model variants

The kernel supports several members of the k–$\epsilon$ family via the
[!param](/LinearFVKernels/kEpsilonTKESourceSink/k_epsilon_variant) parameter:

- `Standard` — classical high-Reynolds-number k–$\epsilon$ model.
- `StandardLowRe` — low-Reynolds-number k–$\epsilon$ model with damping functions.
- `StandardTwoLayer` — two-layer k–$\epsilon$ formulation using a blending between outer k–$\epsilon$ and
  near-wall length scales.
- `Realizable` — realizable k–$\epsilon$ model with variable $C_\mu$ depending on strain/rotation
  invariants.
- `RealizableTwoLayer` — realizable model with a two-layer near-wall treatment.

The choice of variant affects:

- how the shear production is formed,
- whether a curvature correction factor is applied,
- how near-wall behavior is modeled (two-layer vs. high-Re),
- whether low-Re damping functions and extra terms are used (via $\epsilon$-equation).


## Bulk formulation

In *bulk cells* (not explicitly treated as near-wall by this kernel), the source term is
computed as

\begin{equation}
\text{source}_{\text{bulk}} = P_k + G_b + G_{\text{nl}} - \gamma_M - \epsilon.
\end{equation}

The individual contributions are detailed below.

### Strain-rate tensor and invariants

The mean velocity gradient $\nabla \mathbf{u}$ is used to form the symmetric strain-rate tensor
$\mathbf{S}$ and the antisymmetric rotation tensor $\mathbf{W}$:

\begin{equation}
\mathbf{S} = \frac{1}{2} \left(\nabla \mathbf{u} + \nabla \mathbf{u}^T \right)
\end{equation}

\begin{equation}
\mathbf{W} = \frac{1}{2} \left(\nabla \mathbf{u} - \nabla \mathbf{u}^T \right)
\end{equation}

The invariants are defined as:

- $S^2 = 2 S_{ij} S_{ij}$,
- $W^2 = 2 W_{ij} W_{ij}$,
- $\nabla \cdot \mathbf{u}$.

These invariants are shared by the turbulence viscosity, nonlinear models, and curvature
correction.

### Shear production $G_k$

The base formulation of the shear production is

\begin{equation}
G_k = \mu_t S^2,
\end{equation}

where

- $\mu_t$ is the turbulent viscosity provided as a functor, and
- $S = \sqrt{2 \mathbf{S}:\mathbf{S}} = \sqrt{S^2}$.

For compressible flows, the implementation allows inclusion of the extra trace terms

\begin{equation}
G_k = \mu_t S^2
- \frac{2}{3}\left(\rho k \nabla \cdot \mathbf{u}
                 + \mu_t (\nabla\cdot\mathbf{u})^2\right),
\end{equation}

consistent with the constitutive relation for the Reynolds stress tensor in compressible flow.
These terms are turned on by
[!param](/LinearFVKernels/kEpsilonTKESourceSink/use_compressibility), the same switch that
turns on $\gamma_M$.

The shear production is then modified depending on the k–$\epsilon$ variant and the curvature correction
(see below).

### Curvature / rotation correction $f_c$

For the realizable variants, the curvature / rotation correction of [!cite](arolla2013modeling) is
enabled with [!param](/LinearFVKernels/kEpsilonTKESourceSink/use_curvature_correction)
(the default is `false`, i.e. $f_c = 1$). Setting it for a non-realizable variant is an error.
The factor is

\begin{equation}
f_c = \min\left(C_\text{max},\;
\frac{1}{C_{r1}\left(|\eta| - \eta\right) + \sqrt{1 - \min(C_{r2}\,\eta,\, 0.99)}}\right),
\qquad
\eta = \left(S_{ij}S_{ij} - W_{ij}W_{ij}\right) T^2,
\end{equation}
\begin{equation}
T = \max(T_1, T_3), \qquad T_1 = \frac{k}{\epsilon}, \qquad
T_2 = 6\sqrt{\frac{\nu}{\epsilon}}, \qquad T_3 = \left(T_1^{1.625}\, T_2\right)^{1/2.625},
\end{equation}
with $C_{r1} = 0.04645$, $C_{r2} = 0.25$ and $C_\text{max} = 1.25$.

$f_c = 1$ in simple shear ($S_{ij}S_{ij} = W_{ij}W_{ij}$). It reduces production where rotation
dominates strain ($\eta < 0$) and raises it, up to $C_\text{max}$, where strain dominates.
Only the local rotation tensor $W_{ij} = \frac{1}{2}(\partial_j u_i - \partial_i u_j)$ is used: the
streamline-curvature contribution of [!cite](wallin2002modelling) and frame rotation are not included.
The corrected shear production is

- *Standard*, *StandardLowRe*, *StandardTwoLayer*:
  \begin{equation}
  P_k = G_k;
  \end{equation}

- *Realizable*, *RealizableTwoLayer*:
  \begin{equation}
  P_k = f_c G_k.
  \end{equation}

### Buoyancy production $G_b$

If [!param](/LinearFVKernels/kEpsilonTKESourceSink/use_buoyancy) is `true`, buoyancy production is
added via

\begin{equation}
G_b = \beta \frac{\mu_t}{Pr_t} \left(\nabla T \cdot \mathbf{g}\right),
\end{equation}

where

- $\beta$ is the thermal expansion coefficient,
- $Pr_t$ is the turbulent Prandtl number,
- $T$ is the temperature,
- $\mathbf{g}$ is the gravitational acceleration.

The gradient $\nabla T$ and gravity vector are supplied as functors / parameters.
Buoyancy can either augment or reduce total
production depending on the sign of the dot product $\nabla T\cdot\mathbf{g}$.

### nonlinear production $G_{\text{nl}}$

`kEpsilonTKESourceSink` supports optional *nonlinear constitutive relations* for the Reynolds
stress tensor. The choice is controlled by
[!param](/LinearFVKernels/kEpsilonTKESourceSink/nonlinear_model):

- `nonlinear_model = none` — no nonlinear production, $G_{\text{nl}} = 0$;
- `nonlinear_model = quadratic` — quadratic constitutive relation;
- `nonlinear_model = cubic` — quadratic + cubic terms.

The nonlinear Reynolds stress contribution is computed in `TurbulenceMethods` as

\begin{equation}
G_{\text{nl}} = \mathbf{T}_{\text{RANS,NL}} : \nabla \mathbf{u},
\end{equation}

where $\mathbf{T}_{\text{RANS,NL}}$ depends on:

- the velocity gradient $\nabla \mathbf{u}$ (through $\mathbf{S}$ and $\mathbf{W}$),
- the invariants $S^2$, $W^2$,
- $\mu_t$, $k$, $\epsilon$,
- fixed model coefficients $C_{\text{NL}1\ldots 7}$ and a variable $C_\mu$.

For the `Standard`, `StandardTwoLayer` and `StandardLowRe` variants, `kEpsilonTKESourceSink` adds
$G_{\text{nl}}$ to the k-equation’s production. Nonlinear relations are not available for the
realizable variants; selecting one with `nonlinear_model != none` is an error.

\begin{equation}
\text{source} = (P_k + G_b + G_{\text{nl}} - \gamma_M) - \epsilon.
\end{equation}

### Compressibility correction $\gamma_M$

If [!param](/LinearFVKernels/kEpsilonTKESourceSink/use_compressibility) is `true`, a compressibility
correction is added to the sink term:

\begin{equation}
\gamma_M = \rho C_M \frac{k \epsilon}{c^2},
\end{equation}

where $C_M$ is a model coefficient and $c$ is the speed of sound. This is the dilatation
dissipation of [!cite](sarkar1991analysis): the default $C_M = 2$ recovers Sarkar's
$2\rho\epsilon M_t^2$ with $M_t^2 = k/c^2$ (the $Y_M$ term in Fluent). This term is computed by
`NS::computeGammaM` and is subtracted after the production limiter (see below). The same switch also
adds the $\tfrac{2}{3}$ dilatation terms to $G_k$ described above.

### Production limiter

To avoid excessive TKE generation in stagnation regions, a *production limiter* is applied:

\begin{equation}
G_k \le C_{PL}\,\rho\,\epsilon.
\end{equation}

The limiter coefficient $C_{PL}$ is available as
[!param](/LinearFVKernels/kEpsilonTKESourceSink/C_pl). This limiter follows the standard approach
from [!cite](menter1994two) and is applied in the bulk region. It acts on the production sum
$P_k + G_b + G_{\text{nl}}$. The compressibility sink $\gamma_M$ is subtracted afterwards, so the
limiter never removes it.

### Summary of bulk source

In non-wall-bounded cells, the kernel assembles the following source term for the residual:

\begin{equation}
\text{source}_{\text{bulk}}
= \underbrace{P_k}_{\text{shear (varies by variant)}}
+ \underbrace{G_b}_{\text{buoyancy}}
+ \underbrace{G_{\text{nl}}}_{\text{nonlinear model}}
- \underbrace{\gamma_M}_{\text{compressibility}}
- \underbrace{\epsilon}_{\text{dissipation}}.
\end{equation}


## Wall formulation

Cells adjacent to boundaries listed in
[!param](/LinearFVKernels/kEpsilonTKESourceSink/walls) are treated as *next-to-wall cells* with a
different expression for production and destruction, similar in spirit to
[LinearFVTKESourceSink.md]. Wall distances are typically computed using
[WallDistanceAux.md], which returns the distance from each cell centroid to the
nearest wall.

The near-wall treatment is implemented in the matrix contribution for this kernel, where a
distinction is made between the *viscous sublayer* and the *logarithmic region* based on the
non-dimensional wall distance

\begin{equation}
y^+ = \frac{\rho y_p u_\tau}{\mu},
\end{equation}

with

- $y_p$ the distance from the cell center to the wall,
- $u_\tau$ the friction velocity obtained from a wall-function model,
- $\mu$ the molecular viscosity.

The same wall-function options as used for the turbulent viscosity are available via
[!param](/LinearFVKernels/kEpsilonTKESourceSink/wall_treatment) (e.g. `eq_newton`,
`eq_incremental`, `eq_linearized`, `neq`).

### Viscous sublayer ($y^+ < 11.25$)

For cells in the viscous sublayer (sub-laminar region), turbulent production is negligible and the
model sets

\begin{equation}
G_k = 0.
\end{equation}

Destruction is modeled using a near-wall expression of the form

\begin{equation}
\epsilon = \frac{2\mu k}{y_p^2},
\end{equation}
which enforces rapid dissipation very close to the wall.

### Logarithmic region ($y^+ \ge 11.25$)

For cells in the log layer, production and destruction take the classical wall-function forms:

- Production:
  \begin{equation}
  G_k = \tau_w \|\nabla \mathbf{u}\|
      = \mu_w \|\nabla \mathbf{u}\| \frac{C_\mu^{1/4}\sqrt{k}}{\kappa y_p},
  \end{equation}

  where

  - $\tau_w$ is the wall shear stress,
  - $\mu_w$ is the effective wall viscosity (including turbulent contributions),
  - $\|\nabla \mathbf{u}\|$ is the wall-normal velocity gradient norm,
  - $C_\mu$ is the k–$\epsilon$ closure coefficient,
  - $\kappa \approx 0.41$ is the von Kármán constant.

- Destruction:
  \begin{equation}
  \epsilon = C_\mu^{3/4} \frac{\rho k^{3/2}}{\kappa y_p}.
  \end{equation}

In the logarithmic region, production and destruction are balanced in such a way that the near-wall
TKE profile is consistent with the log-law of the wall.

!alert note
When the near-wall treatment is handled by this kernel, the wall boundary condition for $k$
is effectively provided by the model and explicit Dirichlet boundary conditions for $k$ on
those walls are typically unnecessary.

## Interaction with $\epsilon$-equation and viscosity

`kEpsilonTKESourceSink` only forms the *k-equation* source terms. For a complete k–$\epsilon$ model, this
kernel must be used together with:

- [kEpsilonTKEDSourceSink.md], which provides the $\epsilon$-equation sources,

including:

1. realizable production terms,
2. nonlinear contributions,
3. low-Re extra production $G'$,
4. Yap correction,
5. buoyancy source for $\epsilon$;

- [kEpsilonViscosity.md], which computes the turbulent viscosity $\mu_t$
  from the current $k$ and $\epsilon$, including:

1. low-Re damping for SKE-LRe,
2. two-layer viscosity blending,
3. realizable variable $C_\mu$,
4. bulk wall treatment for $\mu_t$ (if requested).

The three objects together implement the full k–$\epsilon$ turbulence model family.

## Axisymmetric flow

For RZ meshes, specify the two in-plane velocities. The strain tensor includes
the circumferential component $u_r/r$. Swirl, nonlinear stress and curvature corrections are unsupported.

!syntax parameters /LinearFVKernels/kEpsilonTKESourceSink

!syntax inputs /LinearFVKernels/kEpsilonTKESourceSink

!syntax children /LinearFVKernels/kEpsilonTKESourceSink
