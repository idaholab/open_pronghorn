# Advanced k-Epsilon Turbulence Physics

This syntax was created for the [AdvancedKEpsilonPhysics.md] `Physics`, which extends the MOOSE
[WCNSLinearFVTurbulencePhysics.md] with the k-$\epsilon$ model variants and corrections implemented
in OpenPronghorn. The additional nesting is intended to allow the definition of multiple instances
of this `Physics`, with different block restrictions.

!syntax list /Physics/NavierStokes/AdvancedKEpsilon objects=True actions=False subsystems=False

!syntax list /Physics/NavierStokes/AdvancedKEpsilon objects=False actions=False subsystems=True

!syntax list /Physics/NavierStokes/AdvancedKEpsilon objects=False actions=True subsystems=False
