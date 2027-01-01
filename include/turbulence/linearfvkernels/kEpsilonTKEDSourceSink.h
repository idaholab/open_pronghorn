//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "LinearFVElementalKernel.h"
#include "NS.h"
#include "TurbulenceMethods.h"

#include <unordered_set>
#include <map>
#include <vector>

/**
 * Kernel that adds contributions to the source and sink of the
 * turbulent dissipation rate epsilon in a linear finite-volume system.
 *
 * Responsibilities:
 *  - Bulk region:
 *      * implicit destruction term (matrix)
 *      * explicit production term (RHS), with optional model corrections
 *        and k–epsilon variant selection.
 *  - Near-wall region:
 *      * implicit Dirichlet-like treatment of epsilon using wall functions:
 *        the matrix coefficient enforces epsilon = epsilon_wall at the cell centroid.
 */
class kEpsilonTKEDSourceSink : public LinearFVElementalKernel
{
public:
  static InputParameters validParams();

  kEpsilonTKEDSourceSink(const InputParameters & params);

  virtual void initialSetup() override;

  /// Volumetric contribution to the system matrix
  virtual Real computeMatrixContribution() override;

  /// Volumetric contribution to the right-hand side
  virtual Real computeRightHandSideContribution() override;

protected:
  /// Error if the transport kernels of epsilon do not apply the two-layer blending factor
  void checkTwoLayerTransportKernels() const;

  /// Convenience: domain dimension
  const unsigned int _dim;
  /// Radial coordinate for axisymmetric flow without swirl
  const unsigned int _rz_radial_coord;

  /// x-velocity
  const Moose::Functor<Real> & _u_var;
  /// y-velocity (may be null in 1D)
  const Moose::Functor<Real> * _v_var;
  /// z-velocity (may be null in 1D/2D)
  const Moose::Functor<Real> * _w_var;

  /// Turbulent kinetic energy k (TKE)
  const Moose::Functor<Real> & _k;

  /// Density
  const Moose::Functor<Real> & _rho;
  /// Dynamic viscosity
  const Moose::Functor<Real> & _mu;
  /// Turbulent viscosity mu_t
  const Moose::Functor<Real> & _mu_t;

  /// Wall boundary names
  const std::vector<BoundaryName> & _wall_boundary_names;

  /// Wall-treatment choice (equilibrium / non-equilibrium / linearized, etc.)
  const NS::WallTreatmentEnum _wall_treatment;

  /// C_mu constant used in wall functions and for length scales
  const Real _C_mu;

  // ---- epsilon model constants ----

  /// C1_epsilon (production coefficient)
  const Real _C1_eps;
  /// C2_epsilon (destruction coefficient)
  const Real _C2_eps;
  /// C3_epsilon (buoyancy coefficient)
  Real _C3_eps;

  /// Low-Re / damping constant C in f2_SKE_LRe
  const Real _C_lowRe;
  /// Coefficient D in low-Re extra production G'
  const Real _D_lowRe;
  /// Coefficient E in low-Re extra production G'
  const Real _E_lowRe;
  /// Yap correction constant C_w
  const Real _Cw;

  // Production limiter (to match old LinearFVTKEDSourceSink behaviour)
  const Real _C_pl;

  // ---- k-epsilon variant and switches (mirrors LinearFVTKESourceSink) ----

  /// Selected k-epsilon variant
  const NS::KEpsilonVariant _variant;

  /// Whether a two-layer variant is selected
  const bool _two_layer;

  /// Switches for optional corrections
  NS::KEpsilonSwitches _switches;

  /// Turbulent Prandtl number for buoyancy (if used)
  const Real _Pr_t;

  /// Gravity vector (for buoyancy production)
  const libMesh::VectorValue<Real> _g;

  /// Optional functor: temperature (for buoyancy)
  const Moose::Functor<Real> * _T_functor;
  /// Optional functor: thermal expansion coefficient beta(T)
  const Moose::Functor<Real> * _beta_functor;
  /// Isentropic logarithmic derivative of dynamic viscosity for rapid spherical distortion.
  const Moose::Functor<Real> * _rapid_distortion_dlnmu_dlnrho;
  /// Optional functor: wall distance d (used for Yap and low-Re G')
  const Moose::Functor<Real> * _wall_distance_functor;

  /// Optional functor: two-layer wall-proximity blending factor lambda
  const Moose::Functor<Real> * _two_layer_lambda;
  /// Optional functor: two-layer algebraic (damped) epsilon
  const Moose::Functor<Real> * _two_layer_epsilon;

  /// Flags for optional functors
  const bool _has_T;
  const bool _has_beta;
  const bool _has_wall_distance;

  /// Nonlinear constitutive model
  NS::NonlinearConstitutiveRelation _nonlinear_model;

  ///@{
  /// Maps for wall treatment
  std::unordered_set<const Elem *> _wall_bounded;
  std::map<const Elem *, std::vector<Real>> _dist;
  std::map<const Elem *, std::vector<const FaceInfo *>> _face_infos;
  ///@}

  /**
   * Bulk implicit destruction coefficient C2_eps f2 rho / T_e (per unit volume).
   */
  Real computeBulkDestructionCoeff(const Moose::ElemArg & elem_arg, const Moose::StateArg & state);

  /**
   * Bulk explicit production source C1_eps Pe / T_e (per unit volume).
   */
  Real computeBulkProductionRHS(const Moose::ElemArg & elem_arg, const Moose::StateArg & state);

  /**
   * Coefficient a_alg = rho eps_alg / k of the algebraic two-layer epsilon relation
   * a_alg (eps - eps_alg), which has the same dimensions as the bulk destruction coefficient.
   */
  Real computeAlgebraicCoeff(const Moose::ElemArg & elem_arg, const Moose::StateArg & state) const;

  /**
   * Compute epsilon production "P_epsilon" in the bulk, based on the chosen
   * k–epsilon variant and switches. The returned value does *not* include
   * the C1_epsilon / T_e factor; that is applied by the kernel when assembling
   * the RHS. For the realizable variants it excludes the shear production, which is
   * computeRealizableShearProduction(). It also excludes the Yap source (computeYapSource()).
   */
  Real computeBulkPe(const Moose::ElemArg & elem_arg,
                     const Moose::StateArg & state,
                     const NS::StrainRotationInvariants & inv);

  /**
   * Shear production of epsilon in the realizable variants, f_c rho C1 S eps with
   * C1 = max(0.43, eta / (eta + 5)), eta = S k / eps (per unit volume).
   */
  Real computeRealizableShearProduction(const Moose::ElemArg & elem_arg,
                                        const Moose::StateArg & state) const;

  /**
   * Yap correction source rho * gamma_y (per unit volume), with the turbulence length
   * l = k^{3/2} / eps and l_eps = C_l d (Yap 1987). Added directly to the epsilon RHS.
   */
  Real computeYapSource(const Moose::ElemArg & elem_arg, const Moose::StateArg & state) const;

  /**
   * Compute the turbulent time scale T_e used in the epsilon equation.
   * For now this is simply k / epsilon, but this function makes it easy to
   * extend to the realizable model's alternative definitions.
   */
  Real computeTimeScale(const Moose::ElemArg & elem_arg, const Moose::StateArg & state) const;

  /**
   * Compute an "epsilon at the wall" value for a wall-bounded element,
   * using simple wall function reasoning:
   *
   *   epsilon_wall ≈ C_mu^{3/4} k^{3/2} / (kappa y)
   *
   * averaged across all adjacent wall faces.
   */
  Real computeWallEpsilon(const Moose::ElemArg & elem_arg, const Moose::StateArg & state) const;
};
