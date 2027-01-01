//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include <vector>
#include <unordered_set>
#include "Moose.h"
#include "MooseUtils.h"
#include "ADReal.h"
#include "metaphysicl/raw_type.h"
#include "FEProblemBase.h"
#include "SubProblem.h"
#include "RankTwoTensor.h"

namespace NS
{

/**
 * Enumeration of the supported k-epsilon model variants.
 *
 * These are meant to map directly from input file MooseEnum options
 * in kernels / materials.
 */
enum class KEpsilonVariant
{
  Standard,          ///< High-Reynolds-number standard k-epsilon
  StandardLowRe,     ///< Low-Reynolds-number standard k-epsilon
  StandardTwoLayer,  ///< Two-layer standard k-epsilon
  Realizable,        ///< Realizable k-epsilon
  RealizableTwoLayer ///< Two-layer realizable k-epsilon
};

/**
 * Enumeration of the two-layer model flavour.
 */
enum class TwoLayerFlavor
{
  Wolfstein,
  NorrisReynolds
};

/**
 * Enumeration of the nonlinear closure options.
 */
enum class NonlinearConstitutiveRelation
{
  None,
  Quadratic,
  Cubic
};

/**
 * Convenience struct to hold run-time switches for optional corrections
 * that appear in a number of k-epsilon variants.
 */
struct KEpsilonSwitches
{
  bool use_buoyancy = false;             ///< Include buoyancy production G_b
  bool use_compressibility = false;      ///< Include compressibility modification gamma_M
  bool use_yap = false;                  ///< Include Yap correction gamma_y
  bool use_low_re_Gprime = false;        ///< Include low-Re extra production G'
  bool use_nonlinear = false;            ///< Include non-linear production G_nl
  bool use_curvature_correction = false; ///< Include curvature correction factor f_c
};

/**
 * Invariants of the strain-rate and rotation tensors together with the velocity divergence.
 *
 * Definitions:
 *   S_ij = 0.5 (du_i/dx_j + du_j/dx_i),
 *   W_ij = 0.5 (du_i/dx_j - du_j/dx_i),
 *   S2   = 2 S_ij S_ij,
 *   W2   = 2 W_ij W_ij.
 *
 * The factor of 2 in S2 and W2 is convenient because the magnitude often
 * appears as |S| = sqrt(2 S_ij S_ij).
 */
struct StrainRotationInvariants
{
  Real S2;    ///< 2 S_ij S_ij
  Real W2;    ///< 2 W_ij W_ij
  Real div_u; ///< divergence of velocity
};

/**
 * Compute the strain / rotation invariants and divergence from the velocity functors.
 *
 * This function is dimension-agnostic:
 *  - v == nullptr implies 1D,
 *  - w == nullptr and v != nullptr implies 2D,
 *  - v != nullptr and w != nullptr implies 3D.
 * In RZ, supply the radial coordinate to include the circumferential strain.
 */
StrainRotationInvariants
computeStrainRotationInvariants(const Moose::Functor<Real> & u,
                                const Moose::Functor<Real> * v,
                                const Moose::Functor<Real> * w,
                                const Moose::ElemArg & elem_arg,
                                const Moose::StateArg & state,
                                const unsigned int rz_radial_coord = libMesh::invalid_uint);

/// Transport kernels (flux kernels and time derivatives) acting on a variable
std::vector<const MooseObject *> getTransportKernels(const FEProblemBase & problem,
                                                     unsigned int sys_num,
                                                     unsigned int var_num,
                                                     THREAD_ID tid);

/// Whether functor \p name is the \p output functor of a kEpsilonTwoLayerFunctorMaterial
bool isTwoLayerOutput(const FEProblemBase & problem,
                      const std::string & output,
                      const std::string & name,
                      THREAD_ID tid);

/**
 * Small helper to compute the two-layer constant c_l from C_mu.
 * c_l = 0.42 * C_mu^{-3/4}
 */
Real cl_from_Cmu(const Real Cmu);

/**
 * Two-layer length scales (epsilon length and viscosity ratio).
 */
struct TwoLayerLengths
{
  Real l_eps;    ///< length scale used for epsilon, l_epsilon
  Real mu_ratio; ///< (mu_t / mu)_2layer
};

/**
 * Wolfstein two-layer model for l_eps and (mu_t/mu)_2layer.
 */
TwoLayerLengths twoLayerWolfstein(const Real Cmu, const Real d, const Real Re_d);

/**
 * Norris–Reynolds two-layer model for l_eps and (mu_t/mu)_2layer.
 */
TwoLayerLengths twoLayerNorrisReynolds(const Real Cmu, const Real d, const Real Re_d);

/**
 * Dispatcher for the two-layer length scales according to the selected flavour.
 *
 * @param flavor Wolfstein or NorrisReynolds
 * @param Cmu closure constant C_mu
 * @param d wall distance
 * @param Re_d wall-distance Reynolds number sqrt(k) d / nu
 */
TwoLayerLengths
twoLayerLengths(const TwoLayerFlavor flavor, const Real Cmu, const Real d, const Real Re_d);

/**
 * Wall-proximity blending factor shared by the two-layer mu_t and epsilon blending:
 *
 *   lambda = 0.5 (1 + tanh((Re_d - Re_star) / A)),  A = DeltaRe / atanh(0.98)
 *
 * lambda -> 0 in the viscosity-affected region (Re_d << Re_star), lambda -> 1 in the fully
 * turbulent region.
 */
Real twoLayerBlendingFactor(const Real Re_d, const Real Rey_star, const Real DeltaRey);

/**
 * Weight applied to the transport terms (time derivative, advection, diffusion) of a turbulence
 * equation in a given element:
 *   - 0 if the element is wall bounded (these rows are replaced by wall treatment)
 *   - lambda(elem) if a blending functor is provided
 *   - 1 otherwise
 * With no blending functor this reproduces the binary wall-bounded skip.
 */
Real turbulentBlendWeight(const Moose::ElemArg & elem_arg,
                          const std::unordered_set<const Elem *> & wall_bounded,
                          const Moose::Functor<Real> * lambda,
                          const Moose::StateArg & state);

/**
 * Low-Re standard k-epsilon damping function f2.
 *
 * f2 = 1 - C exp(-Re_t^2)
 */
Real f2_SKE_LRe(const Real C, const Real Re_t);

/**
 * Low-Re standard k-epsilon damping function for the turbulent viscosity.
 *
 * fmu = 1 - exp( - (Cd0 sqrt(Re_d) + Cd1 Re_d + Cd2 Re_d^2) )
 */
Real fmu_SKE_LRe(const Real Cd0, const Real Cd1, const Real Cd2, const Real Re_d);

/**
 * Realizable k-epsilon f2 function.
 *
 * f2 = k / (k + sqrt(nu epsilon))
 */
Real f2_RKE(const Real k, const Real nu, const Real eps);

/**
 * Realizable k-epsilon C_mu of Shih et al. (1995):
 *
 *   C_mu = 1 / (A0 + As k U* / eps)
 *   U*   = sqrt(S_ij S_ij + Omega_ij Omega_ij)
 *   As   = sqrt(6) cos(phi),  phi = 1/3 acos(sqrt(6) W)
 *   W    = S_ij S_jk S_ki / S_tilde^3,  S_tilde = sqrt(S_ij S_ij)
 *
 * with S_ij and Omega_ij the mean strain-rate and rotation-rate tensors. The system-rotation
 * term of Omega_ij is not included (stationary frame).
 *
 * @param grad_u velocity gradient tensor, grad_u(i, j) = du_i/dx_j
 * @param k turbulent kinetic energy
 * @param eps turbulent kinetic energy dissipation rate
 * @param A0 model constant A0
 */
Real Cmu_realizable(const RankTwoTensor & grad_u, const Real k, const Real eps, const Real A0);

/**
 * Calibrated epsilon destruction coefficient C2_eps of a k-epsilon variant:
 * 1.92 for the Standard variants (Launder-Spalding), 1.9 for the Realizable variants (Shih et al.)
 */
Real defaultC2eps(const KEpsilonVariant variant);

/**
 * Variable epsilon production coefficient of the realizable k-epsilon model:
 *
 *   C1 = max(0.43, eta / (eta + 5)),  eta = S k / eps,  S = sqrt(2 S_ij S_ij)
 */
Real C1_realizable(const Real eta);

/**
 * Compute the variable C_mu used with non-linear constitutive relations.
 *
 *   C_mu = Ca0 / (Ca1 + Ca2 S_bar + Ca3 W_bar)
 *   S_bar = (k/eps) sqrt(S2)
 *   W_bar = (k/eps) sqrt(W2)
 */
Real Cmu_nonlinear(const Real Ca0,
                   const Real Ca1,
                   const Real Ca2,
                   const Real Ca3,
                   const StrainRotationInvariants & inv,
                   const Real k,
                   const Real eps);

/**
 * Turbulent production G_k with optional compressibility terms.
 *
 * Gk = mu_t S^2
 *    - 2/3 rho k div(u) (if include_compressibility_terms)
 *    - 2/3 mu_t (div(u))^2 (if include_compressibility_terms)
 */
Real computeGk(const Real mu_t,
               const Real S2,
               const Real rho,
               const Real k,
               const Real div_u,
               const bool include_compressibility_terms);

/**
 * Buoyancy production G_b.
 *
 * Gb = beta mu_t / Pr_t * (gradT · g)
 */
Real computeGb(const Real beta,
               const Real mu_t,
               const Real Pr_t,
               const libMesh::VectorValue<Real> & grad_T,
               const libMesh::VectorValue<Real> & g);

/**
 * Compressibility modification gamma_M.
 *
 * gamma_M = rho C_M k epsilon / c^2
 */
Real computeGammaM(const Real rho, const Real C_M, const Real k, const Real eps, const Real c);

/**
 * Yap correction gamma_y.
 *
 * gamma_y = C_w epsilon^2 / k * max[(l / l_eps - 1) (l / l_eps)^2, 0]
 *
 * with the turbulence length l = k^{3/2} / epsilon and l_eps = C_l d,
 * C_l = 0.42 C_mu^{-3/4} ~ 2.55 (Yap 1987). The epsilon equation gets the source rho * gamma_y.
 */
Real computeGammaY(const Real C_w, const Real eps, const Real k, const Real l, const Real l_eps);

/**
 * Low-Re additional production G' for the standard k-epsilon model.
 *
 * G' = D f2 (Gk + 2 mu k / d^2) exp(-E Re_d^2)
 *
 * with mu the molecular dynamic viscosity (2 mu k / d^2 = rho eps at the wall).
 */
Real computeGprime(const Real D,
                   const Real E,
                   const Real f2,
                   const Real Gk,
                   const Real mu,
                   const Real k,
                   const Real d,
                   const Real Re_d);

/// Request gradients for velocity components provided by linear FV variables.
void requestVelocityGradients(SubProblem & problem, THREAD_ID tid, const InputParameters & params);

/**
 * Utility function to compute velocity gradient tensor in multiple dimensions.
 *
 * This function is dimension-agnostic:
 *  - v == nullptr implies 1D,
 *  - w == nullptr and v != nullptr implies 2D,
 *  - v != nullptr and w != nullptr implies 3D.
 * In RZ, supply the radial coordinate to include the circumferential strain.
 */
RankTwoTensor computeVelocityGradient(const Moose::Functor<Real> & u,
                                      const Moose::Functor<Real> * v,
                                      const Moose::Functor<Real> * w,
                                      const Moose::ElemArg & elem_arg,
                                      const Moose::StateArg & state,
                                      const unsigned int rz_radial_coord = libMesh::invalid_uint);

/**
 * Build the non-linear Reynolds stress contribution T_RANS,NL for the
 * Standard k-epsilon variants using either the quadratic or cubic
 * constitutive relation.
 *
 * S and W are built from grad_u:
 *   S = 0.5 (grad_u + grad_u^T)
 *   W = 0.5 (grad_u - grad_u^T)
 */
RankTwoTensor computeTRANS_NL(const NonlinearConstitutiveRelation model,
                              const RankTwoTensor & grad_u,
                              const StrainRotationInvariants & inv,
                              const Real mu_t,
                              const Real k,
                              const Real eps);

/**
 * Convenience helper to turn T_RANS,NL into the scalar non-linear
 * production term
 *
 *   G_nl = T_RANS,NL : grad(u)
 */
Real computeGnl(const NonlinearConstitutiveRelation model,
                const RankTwoTensor & grad_u,
                const StrainRotationInvariants & inv,
                const Real mu_t,
                const Real k,
                const Real eps);

/**
 * Curvature / rotation correction factor f_c of Arolla & Durbin (2013), "Modeling rotation and
 * curvature effects within scalar eddy viscosity model framework", Int. J. Heat Fluid Flow 39:
 *
 *   f_c = min(C_max, 1 / [C_r1 (|eta| - eta) + sqrt(1 - min(C_r2 eta, 0.99))])
 *   eta = (S:S - W:W) T^2,  T = max(T1, T3)
 *   T1 = k/eps,  T2 = 6 sqrt(nu/eps),  T3 = (T1^1.625 T2)^(1/2.625)
 *
 * with C_r1 = 0.04645, C_r2 = 0.25, C_max = 1.25. W is the local rotation tensor only: the
 * Wallin & Johansson (2002) streamline-curvature contribution W_S (C_ct = 1) and the frame
 * rotation are not included. f_c = 1 in simple shear.
 *
 * It scales the shear production in the Realizable k-epsilon variants:
 *   P_k = f_c G_k
 *   P_eps = f_c rho C1 S eps
 *
 * @param inv  strain / rotation invariants (S2 = 2 S:S, W2 = 2 W:W)
 * @param k    turbulent kinetic energy
 * @param eps  turbulent dissipation rate
 * @param nu   kinematic viscosity
 */
Real computeCurvatureFactor(const StrainRotationInvariants & inv,
                            const Real k,
                            const Real eps,
                            const Real nu);

} // namespace NS
