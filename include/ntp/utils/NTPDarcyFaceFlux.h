//* This file is part of OpenPronghorn.
//* https://github.com/idaholab/open_pronghorn
//* https://mooseframework.inl.gov/open_pronghorn
//*
//* OpenPronghorn is powered by the MOOSE Framework
//* https://mooseframework.inl.gov
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
//*
//* Copyright 2025, Battelle Energy Alliance, LLC
//* ALL RIGHTS RESERVED
//*

#pragma once

#include "MooseTypes.h"
#include "MooseFunctor.h"
#include "MathFVUtils.h"
#include "MooseVariableFV.h"

#include <set>

class MeshDivision;
class FaceInfo;
class MooseVariableScalar;

/**
 * Face mass flux of the Darcy-type flow of a particle-bed element, as a plain calculator shared by
 * the kernels (mass, energy) and by the cell-velocity reconstruction, so that all of them see the
 * same face fluxes:
 *
 *   m_f = -(rho M)_f grad(p) . n_f
 *
 * Use each material's mobility at the face and combine the two half cells in series.
 */
class NTPDarcyFaceFlux
{
public:
  NTPDarcyFaceFlux(const MooseVariableFV<Real> & pressure,
                   const Moose::Functor<ADRealVectorValue> & rho_mobility);

  /// Add an orifice exp(lambda_j) on the drag of the cells of the given subdomains
  void setOrifice(const MeshDivision & division,
                  const MooseVariableScalar & log_multiplier,
                  const std::set<SubdomainID> & blocks);

  /**
   * Component j of a scalar variable as an AD number, from the current solution vector with the
   * derivative seeded at the component's dof. Scalar AD values cached by the variable are not
   * always seeded in finite-volume face loops; this evaluation is.
   */
  static ADReal scalarComponent(const MooseVariableScalar & var, unsigned int j);

  /// Mass flux through the face, positive along the face normal (element to neighbor)
  ADReal massFlux(const FaceInfo & fi, const Moose::StateArg & state) const;

private:
  /// Mobility of one side of the face, divided by the orifice multiplier if applicable
  ADRealVectorValue
  sideMobility(const FaceInfo & fi, const Elem & elem, const Moose::StateArg & state) const;

  const MooseVariableFV<Real> & _pressure;
  const Moose::Functor<ADRealVectorValue> & _rho_mobility;
  const MeshDivision * _division = nullptr;
  const MooseVariableScalar * _log_orifice = nullptr;
  std::set<SubdomainID> _orifice_blocks;
};
