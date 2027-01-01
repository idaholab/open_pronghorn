//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "TurbulenceMethods.h"
#include "SystemBase.h"
#include "kEpsilonTwoLayerFunctorMaterial.h"
#include "LinearFVFluxKernel.h"
#include "MooseLinearVariableFV.h"
#include "LinearFVTimeDerivative.h"
#include "TheWarehouse.h"
#include "libmesh/utility.h"

namespace NS
{

StrainRotationInvariants
computeStrainRotationInvariants(const Moose::Functor<Real> & u,
                                const Moose::Functor<Real> * v,
                                const Moose::Functor<Real> * w,
                                const Moose::ElemArg & elem_arg,
                                const Moose::StateArg & state,
                                const unsigned int rz_radial_coord)
{
  // Reuse the common gradient builder
  const RankTwoTensor grad_vel = computeVelocityGradient(u, v, w, elem_arg, state, rz_radial_coord);

  // Divergence = tr(grad u)
  const Real div_u = grad_vel(0, 0) + grad_vel(1, 1) + grad_vel(2, 2);

  // Symmetric strain-rate tensor and anti-symmetric rotation tensor
  const RankTwoTensor S = 0.5 * (grad_vel + grad_vel.transpose());
  const RankTwoTensor W = 0.5 * (grad_vel - grad_vel.transpose());

  // Invariants: S2 = 2 S_ij S_ij, W2 = 2 W_ij W_ij
  const Real S2 = 2.0 * S.doubleContraction(S);
  const Real W2 = 2.0 * W.doubleContraction(W);

  StrainRotationInvariants out;
  out.S2 = S2;
  out.W2 = W2;
  out.div_u = div_u;
  return out;
}

Real
cl_from_Cmu(const Real Cmu)
{
  return 0.42 * std::pow(Cmu, -0.75);
}

TwoLayerLengths
twoLayerWolfstein(const Real Cmu, const Real d, const Real Re_d)
{
  const Real cl = cl_from_Cmu(Cmu);
  TwoLayerLengths out;
  out.l_eps = cl * d * (1.0 - std::exp(-Re_d / (2.0 * cl)));
  out.mu_ratio = 0.42 * Re_d * std::pow(Cmu, 0.25) * (1.0 - std::exp(-Re_d / 70.0));
  return out;
}

TwoLayerLengths
twoLayerNorrisReynolds(const Real Cmu, const Real d, const Real Re_d)
{
  const Real cl = cl_from_Cmu(Cmu);
  TwoLayerLengths out;
  out.l_eps = cl * d * Re_d / (Re_d + 5.3);
  out.mu_ratio = 0.42 * Re_d * std::pow(Cmu, 0.25) * (1.0 - std::exp(-Re_d / 50.5));
  return out;
}

TwoLayerLengths
twoLayerLengths(const TwoLayerFlavor flavor, const Real Cmu, const Real d, const Real Re_d)
{
  switch (flavor)
  {
    case TwoLayerFlavor::Wolfstein:
      return twoLayerWolfstein(Cmu, d, Re_d);
    case TwoLayerFlavor::NorrisReynolds:
      return twoLayerNorrisReynolds(Cmu, d, Re_d);
  }
  mooseError("Unknown two-layer flavor.");
}

Real
twoLayerBlendingFactor(const Real Re_d, const Real Rey_star, const Real DeltaRey)
{
  const Real A = std::abs(DeltaRey / std::atanh(0.98));
  return 0.5 * (1.0 + std::tanh((Re_d - Rey_star) / A));
}

// Used later in the Blended Kernels for the two layer treatment. Recovers
// the standard wall function behavior when lambda is null.
Real
turbulentBlendWeight(const Moose::ElemArg & elem_arg,
                     const std::unordered_set<const Elem *> & wall_bounded,
                     const Moose::Functor<Real> * lambda,
                     const Moose::StateArg & state)
{
  if (wall_bounded.count(elem_arg.elem))
    return 0.0;
  return lambda ? (*lambda)(elem_arg, state) : 1.0;
}

Real
f2_SKE_LRe(const Real C, const Real Re_t)
{
  return 1.0 - C * std::exp(-Re_t * Re_t);
}

Real
fmu_SKE_LRe(const Real Cd0, const Real Cd1, const Real Cd2, const Real Re_d)
{
  const Real arg = Cd0 * std::sqrt(Re_d) + Cd1 * Re_d + Cd2 * Re_d * Re_d;
  return 1.0 - std::exp(-arg);
}

Real
f2_RKE(const Real k, const Real nu, const Real eps)
{
  return k / (k + std::sqrt(nu * eps));
}

Real
Cmu_realizable(const RankTwoTensor & grad_u, const Real k, const Real eps, const Real A0)
{
  // Mean strain-rate and rotation-rate tensors
  const RankTwoTensor S = 0.5 * (grad_u + grad_u.transpose());
  const RankTwoTensor Omega = 0.5 * (grad_u - grad_u.transpose());

  const Real SS = S.doubleContraction(S);
  const Real S_tilde = std::sqrt(std::max(SS, 0.0));

  // W = S_ij S_jk S_ki / S_tilde^3 = tr(S^3) / S_tilde^3; W = 0 for vanishing strain
  Real W = 0.0;
  if (S_tilde > 1e-20)
    W = (S * S * S).trace() / Utility::pow<3>(S_tilde);

  // sqrt(6) W lies in [-1, 1] analytically; clamp against round-off before acos
  const Real arg = std::max(-1.0, std::min(1.0, std::sqrt(6.0) * W));
  const Real phi = std::acos(arg) / 3.0;
  const Real As = std::sqrt(6.0) * std::cos(phi);

  const Real U_star = std::sqrt(std::max(SS + Omega.doubleContraction(Omega), 0.0));

  return 1.0 / (A0 + As * std::max(k, 0.0) * U_star / std::max(eps, 1e-20));
}

namespace
{
bool
isRealizable(const KEpsilonVariant variant)
{
  return variant == KEpsilonVariant::Realizable || variant == KEpsilonVariant::RealizableTwoLayer;
}
}

Real
defaultC2eps(const KEpsilonVariant variant)
{
  return isRealizable(variant) ? 1.9 : 1.92;
}

Real
C1_realizable(const Real eta)
{
  return std::max(0.43, eta / (eta + 5.0));
}

Real
Cmu_nonlinear(const Real Ca0,
              const Real Ca1,
              const Real Ca2,
              const Real Ca3,
              const StrainRotationInvariants & inv,
              const Real k,
              const Real eps)
{
  if (eps <= 0.0 || k <= 0.0)
    return 0.0;

  const Real k_over_eps = k / eps;
  const Real S_bar = k_over_eps * std::sqrt(std::max(inv.S2, 0.0));
  const Real W_bar = k_over_eps * std::sqrt(std::max(inv.W2, 0.0));

  return Ca0 / (Ca1 + Ca2 * S_bar + Ca3 * W_bar);
}

Real
computeGk(const Real mu_t,
          const Real S2,
          const Real rho,
          const Real k,
          const Real div_u,
          const bool include_compressibility_terms)
{
  Real Gk = mu_t * S2;
  if (include_compressibility_terms)
    Gk -= (2.0 / 3.0) * (rho * k * div_u + mu_t * div_u * div_u);
  return Gk;
}

Real
computeGb(const Real beta,
          const Real mu_t,
          const Real Pr_t,
          const libMesh::VectorValue<Real> & grad_T,
          const libMesh::VectorValue<Real> & g)
{
  return beta * mu_t / Pr_t * (grad_T * g);
}

Real
computeGammaM(const Real rho, const Real C_M, const Real k, const Real eps, const Real c)
{
  return rho * C_M * k * eps / (c * c);
}

Real
computeGammaY(const Real C_w, const Real eps, const Real k, const Real l, const Real l_eps)
{
  if (k <= 0.0)
    return 0.0;

  const Real ratio = l / l_eps;
  const Real tmp = (ratio - 1.0) * ratio * ratio;
  const Real val = std::max(tmp, 0.0);
  return C_w * eps * eps / k * val;
}

Real
computeGprime(const Real D,
              const Real E,
              const Real f2,
              const Real Gk,
              const Real mu,
              const Real k,
              const Real d,
              const Real Re_d)
{
  // 2 mu k / d^2 = rho eps_wall: molecular viscosity (Lien et al. 1996)
  const Real term = Gk + 2.0 * mu * k / (d * d);
  return D * f2 * term * std::exp(-E * Re_d * Re_d);
}

void
requestVelocityGradients(SubProblem & problem, THREAD_ID tid, const InputParameters & params)
{
  // We may get a RawValueFunctor when we ask for a non-AD functor. In that case we
  // need to look up the variable by name to request its gradients. On orthogonal
  // meshes the diffusion kernel may not have requested them for us.
  for (const auto component : {"u", "v", "w"})
    if (params.isParamValid(component))
    {
      const auto & name = params.get<MooseFunctorName>(component);
      if (problem.hasVariable(name))
        if (auto * var =
                dynamic_cast<MooseLinearVariableFV<Real> *>(&problem.getVariable(tid, name)))
          var->requestCellGradients();
    }
}

RankTwoTensor
computeVelocityGradient(const Moose::Functor<Real> & u_var,
                        const Moose::Functor<Real> * v_var,
                        const Moose::Functor<Real> * w_var,
                        const Moose::ElemArg & elem_arg,
                        const Moose::StateArg & state,
                        const unsigned int rz_radial_coord)
{

  RankTwoTensor grad_vel; // zero initialization

  // grad_u_ij = du_i / dx_j

  // Dim > 0
  const auto & u_grad = u_var.gradient(elem_arg, state);
  grad_vel(0, 0) = u_grad(0);

  if (v_var) // Dim > 1
  {
    const auto & v_grad = v_var->gradient(elem_arg, state);
    grad_vel(0, 1) = u_grad(1);
    grad_vel(1, 0) = v_grad(0);
    grad_vel(1, 1) = v_grad(1);

    if (rz_radial_coord != libMesh::invalid_uint)
    {
      // The circumferential strain of an axisymmetric flow without swirl is u_r / r.
      const auto & ur = rz_radial_coord == 0 ? u_var : *v_var;
      grad_vel(2, 2) = ur(elem_arg, state) / elem_arg.elem->vertex_average()(rz_radial_coord);
    }
    else if (w_var) // Dim > 2
    {
      const auto & w_grad = w_var->gradient(elem_arg, state);
      grad_vel(0, 2) = u_grad(2);
      grad_vel(1, 2) = v_grad(2);
      grad_vel(2, 0) = w_grad(0);
      grad_vel(2, 1) = w_grad(1);
      grad_vel(2, 2) = w_grad(2);
    }
  }

  return grad_vel;
}

namespace
{
// Model coefficients for the non-linear constitutive relation.
// Quadratic / cubic model constants:
static constexpr Real CNL1 = 0.75;
static constexpr Real CNL2 = 3.75;
static constexpr Real CNL3 = 4.75;
static constexpr Real CNL4 = -10.0;
static constexpr Real CNL5 = -2.0;
static constexpr Real CNL6 = 1000.0;
static constexpr Real CNL7 = 1.0;

// Coefficients for C_mu expression (same as your doc for Ca0..3)
static constexpr Real Ca0 = 0.667;
static constexpr Real Ca1 = 1.25;
static constexpr Real Ca2 = 1.0;
static constexpr Real Ca3 = 0.9;
} // anonymous namespace (don't want users modifying this).

RankTwoTensor
computeTRANS_NL(const NonlinearConstitutiveRelation model,
                const RankTwoTensor & grad_u,
                const StrainRotationInvariants & inv,
                const Real mu_t,
                const Real k,
                const Real eps)
{
  RankTwoTensor Tnl; // default = 0

  if (model == NonlinearConstitutiveRelation::None || mu_t <= 0.0 || k <= 0.0 || eps <= 0.0)
    return Tnl;

  // Build strain- and rotation-rate tensors from grad(u)
  RankTwoTensor S = 0.5 * (grad_u + grad_u.transpose());
  RankTwoTensor W = 0.5 * (grad_u - grad_u.transpose());

  // Invariants given in StrainRotationInvariants:
  // S2 = 2 S_ij S_ij, W2 = 2 W_ij W_ij
  const Real SdotS = 0.5 * inv.S2; // S_ij S_ij
  const Real WdotW = 0.5 * inv.W2; // W_ij W_ij = tr(W W^T)

  // Dimensionless strain rate S_bar = (k/eps) sqrt(2 S_ij S_ij)
  const Real S_bar = (k / eps) * std::sqrt(std::max(inv.S2, 0.0));

  // Variable C_mu
  const Real Cmu = Cmu_nonlinear(Ca0, Ca1, Ca2, Ca3, inv, k, eps);

  if (Cmu <= 0.0)
    return Tnl;

  // Denominator used in C1, C2, C3: (C_NL6 + C_NL7 S_bar^3) C_mu
  const Real denom = (CNL6 + CNL7 * S_bar * S_bar * S_bar) * Cmu;
  if (denom <= 0.0)
    return Tnl;

  const Real C1 = CNL1 / denom;
  const Real C2 = CNL2 / denom;
  const Real C3 = CNL3 / denom;

  // Identity tensor
  RankTwoTensor I;
  I.zero();
  I.addIa(1.0);

  // Quadratic bracket. Every term is symmetric; the C1 and C3 terms are traceless.
  const RankTwoTensor SS = S * S;
  const RankTwoTensor WWt = W * W.transpose();
  const RankTwoTensor WS = W * S;
  const RankTwoTensor SWt = S * W.transpose();

  const RankTwoTensor quad_bracket =
      C1 * (SS - (SdotS / 3.0) * I) + C2 * (WS + SWt) + C3 * (WWt - (WdotW / 3.0) * I);

  // T_RANS,quad
  const RankTwoTensor Tquad = -4.0 * mu_t * (k / eps) * quad_bracket;

  if (model == NonlinearConstitutiveRelation::Quadratic)
    return Tquad;

  // Cubic additions
  if (model == NonlinearConstitutiveRelation::Cubic)
  {
    const Real C4 = CNL4 * Cmu * Cmu;
    const Real C5 = CNL5 * Cmu * Cmu;
    const Real k2_over_eps2 = (k * k) / (eps * eps);

    const RankTwoTensor SSw = SS * W;
    const RankTwoTensor WtSS = W.transpose() * SS;
    const RankTwoTensor term4 = SSw + WtSS;

    // (S:S - W:W^T) [S - 1/3 tr(S) I]; W:W^T = W_ij W_ij
    const RankTwoTensor term5 = (SdotS - WdotW) * (S - (S.trace() / 3.0) * I);

    RankTwoTensor cubic_bracket = C4 * term4 + C5 * term5;

    Tnl = Tquad - 8.0 * mu_t * k2_over_eps2 * cubic_bracket;
  }

  return Tnl;
}

Real
computeGnl(const NonlinearConstitutiveRelation model,
           const RankTwoTensor & grad_u,
           const StrainRotationInvariants & inv,
           const Real mu_t,
           const Real k,
           const Real eps)
{
  if (model == NonlinearConstitutiveRelation::None)
    return 0.0;

  const RankTwoTensor Tnl = computeTRANS_NL(model, grad_u, inv, mu_t, k, eps);

  // G_nl = T_RANS,NL : grad(u)
  return Tnl.doubleContraction(grad_u);
}

Real
computeCurvatureFactor(const StrainRotationInvariants & inv,
                       const Real k,
                       const Real eps,
                       const Real nu)
{
  // Arolla & Durbin (2013) model coefficients
  static constexpr Real Cr1 = 0.04645;
  static constexpr Real Cr2 = 0.25;
  static constexpr Real Cmax = 1.25;

  const Real k_c = std::max(k, 0.0);
  const Real eps_c = std::max(eps, 1e-20);
  const Real nu_c = std::max(nu, 0.0);

  // Time scale with Durbin's Kolmogorov limit for correct near-wall asymptotics:
  // T = max(T1, T3), T1 = k/eps, T2 = 6 sqrt(nu/eps), T3 = (T1^1.625 T2)^(1/2.625)
  const Real T1 = k_c / eps_c;
  const Real T2 = 6.0 * std::sqrt(nu_c / eps_c);
  const Real T3 = std::pow(std::pow(T1, 1.625) * T2, 1.0 / 2.625);
  const Real T = std::max(T1, T3);

  // eta = (S:S - W:W) T^2; inv.S2 = 2 S:S, inv.W2 = 2 W:W.
  // W is the local rotation tensor only (no streamline-curvature term W_S, i.e. C_ct = 1).
  const Real eta = 0.5 * (std::max(inv.S2, 0.0) - std::max(inv.W2, 0.0)) * T * T;

  const Real denom = Cr1 * (std::abs(eta) - eta) + std::sqrt(1.0 - std::min(Cr2 * eta, 0.99));

  return std::min(Cmax, 1.0 / denom);
}

std::vector<const MooseObject *>
getTransportKernels(const FEProblemBase & problem,
                    unsigned int sys_num,
                    unsigned int var_num,
                    THREAD_ID tid)
{
  std::vector<LinearFVFluxKernel *> flux;
  std::vector<LinearFVElementalKernel *> elemental;
  auto query = problem.theWarehouse()
                   .query()
                   .condition<AttribSysNum>(sys_num)
                   .condition<AttribVar>(static_cast<int>(var_num))
                   .condition<AttribThread>(tid);
  query.clone().condition<AttribSystem>("LinearFVFluxKernel").queryInto(flux);
  query.clone().condition<AttribSystem>("LinearFVElementalKernel").queryInto(elemental);

  std::vector<const MooseObject *> kernels(flux.begin(), flux.end());
  for (const auto kernel : elemental)
    if (dynamic_cast<const LinearFVTimeDerivative *>(kernel))
      kernels.push_back(kernel);
  return kernels;
}

bool
isTwoLayerOutput(const FEProblemBase & problem,
                 const std::string & output,
                 const std::string & name,
                 THREAD_ID tid)
{
  for (const auto & mat : problem.getMaterialWarehouse().getObjects(tid))
    if (dynamic_cast<const kEpsilonTwoLayerFunctorMaterial *>(mat.get()) &&
        mat->getParam<MooseFunctorName>(output) == name)
      return true;
  return false;
}

} // namespace NS
