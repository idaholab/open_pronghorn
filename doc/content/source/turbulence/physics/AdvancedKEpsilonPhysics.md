# AdvancedKEpsilonPhysics

`AdvancedKEpsilonPhysics` sets up a k-$\epsilon$ turbulence model with a linear finite
volume discretization, for use alongside a linear finite volume flow Physics such as
[WCNSLinearFVFlowPhysics.md].

This Physics implemented deriving from the Navier Stokes module [WCNSLinearFVTurbulencePhysics.md],
and adds the model variants and corrections implemented in
OpenPronghorn. It does so by creating the OpenPronghorn [kEpsilonTKESourceSink.md],
[kEpsilonTKEDSourceSink.md] and [kEpsilonViscosity.md] objects in place of the module ones.

## Model variants

The variant is selected with the
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/k_epsilon_variant)
parameter:

- `Standard`: high-Reynolds-number standard k-$\epsilon$,
- `StandardLowRe`: low-Reynolds-number standard k-$\epsilon$,
- `StandardTwoLayer`: two-layer standard k-$\epsilon$,
- `Realizable`: realizable k-$\epsilon$, with a variable $C_\mu$,
- `RealizableTwoLayer`: two-layer realizable k-$\epsilon$.

For the two-layer variants, this Physics creates a [kEpsilonTwoLayerFunctorMaterial.md] providing
the wall-proximity blending factor, the algebraic near-wall epsilon and the algebraic near-wall
turbulent viscosity, and it discretizes the transport terms of the epsilon equation with the
blended kernels scaled by that blending factor.
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/two_layer_flavor) selects
the near-wall formulation (`Wolfstein` or `NorrisReynolds`), and
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/Rey_star) and
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/DeltaRey) the extent of the
blending region. See the [theory](theory/turbulenceModeling.md) section for the formulation of
each variant.

The following optional corrections can be enabled independently of the variant:
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_buoyancy),
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_compressibility),
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_yap),
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_low_re_Gprime),
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/nonlinear_model) and
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_curvature_correction).
The underlying kernels error out when a correction is not applicable
to the selected variant.

## Wall distance

The two-layer and low-Reynolds-number formulations, as well as the Yap and low-Reynolds extra
production corrections, need the distance to the nearest wall. When one of these is selected,
this Physics creates an auxiliary variable and a [WallDistanceAux.md] computing the distance to
the boundaries listed in
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/turbulence_walls). To use
an existing wall distance auxiliary field instead, pass its name with the
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/wall_distance) parameter,
in which case no object is created.

## Coupling with other Physics

The buoyancy production term requires a temperature field, a thermal expansion coefficient and a
gravity vector. These are not specified on this Physics: the temperature is taken from the coupled
fluid heat transfer Physics, while
[!param](/Physics/NavierStokes/FlowSegregated/WCNSLinearFVFlowPhysics/thermal_expansion) and
[!param](/Physics/NavierStokes/FlowSegregated/WCNSLinearFVFlowPhysics/gravity) are taken from the
coupled flow Physics. Setting
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/use_buoyancy) to `true`
without a fluid heat transfer Physics returns an error.

!alert note
The OpenPronghorn k-$\epsilon$ objects take the
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/C1_eps),
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/C2_eps) and
[!param](/Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics/Pr_t) closure
coefficients as constants, while the base Physics declares them as functors. Specifying a
non-constant functor for one of these returns an error.

!syntax parameters /Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics

!syntax inputs /Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics

!syntax children /Physics/NavierStokes/AdvancedKEpsilon/AdvancedKEpsilonPhysics
