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

#include "NTPLinearFVEnthalpyExchange.h"
#include "NS.h"
#include "MooseMesh.h"
#include "FVUtils.h"
#include "FaceInfo.h"

registerMooseObject("OpenPronghornApp", NTPLinearFVEnthalpyExchange);

InputParameters
NTPLinearFVEnthalpyExchange::validParams()
{
  auto params = LinearFVEnthalpyVolumetricHeatTransfer::validParams();
  params.addClassDescription("Adds the particle temperature response to the linearized gas "
                             "enthalpy equation of the NTP packed bed.");
  params.set<bool>("is_solid") = false;
  params.suppressParameter<bool>("is_solid");
  params.addRequiredParam<MooseFunctorName>(
      "solid_conductivity",
      "Particle conductivity (diagonal tensor) used to estimate the local conduction.");
  params.addRangeCheckedParam<Real>(
      "elimination_floor",
      0.05,
      "elimination_floor > 0 & elimination_floor <= 1",
      "Smallest fraction 1 - beta of the exchange kept on the gas diagonal with the partial "
      "elimination. A cell with little flow keeps a diagonal this way; the convergence rate of "
      "the gas-particle iterations is about this fraction where the exchange dominates.");
  return params;
}

NTPLinearFVEnthalpyExchange::NTPLinearFVEnthalpyExchange(const InputParameters & params)
  : LinearFVEnthalpyVolumetricHeatTransfer(params),
    _kappa_s(getFunctor<RealVectorValue>("solid_conductivity")),
    _floor(getParam<Real>("elimination_floor"))
{
}

Real
NTPLinearFVEnthalpyExchange::diagonalFraction(const Moose::ElemArg & elem,
                                              const Moose::StateArg & state) const
{
  // Estimate the particle conductance to adjacent solid cells. Only the linearization
  // depends on this estimate, so the converged heat transfer is unchanged.
  const Elem * const cell = _current_elem_info->elem();
  const auto & mesh = _fe_problem.mesh();
  const auto k_c = _kappa_s(elem, state);
  Real G = 0;
  const auto accumulate =
      [&](const Elem &, const Elem * neighbor, const FaceInfo * fi, const Point &, Real coord, bool)
  {
    if (!neighbor || !hasBlocks(neighbor->subdomain_id()))
      return;
    const auto & n = fi->normal();
    const auto k_n = _kappa_s(Moose::ElemArg{neighbor, false}, state);
    Real k_f = 0;
    for (const auto i : make_range(Moose::dim))
      k_f += n(i) * n(i) * 0.5 * (k_c(i) + k_n(i));
    G += k_f * fi->faceArea() * coord / fi->dCNMag();
  };
  Moose::FV::loopOverElemFaceInfo(*cell,
                                  mesh,
                                  accumulate,
                                  mesh.getCoordSystem(cell->subdomain_id()),
                                  mesh.getAxisymmetricRadialCoord());
  const Real alphaV = _h_solid_fluid(elem, state) * _current_elem_volume;
  if (alphaV <= 0)
    return 1;
  // 1 - beta = G / (alpha V + G), kept above the floor
  return std::max(G / (alphaV + G), _floor);
}

Real
NTPLinearFVEnthalpyExchange::computeMatrixContribution()
{
  const auto elem = makeElemArg(_current_elem_info->elem());
  const auto state = determineState();
  return diagonalFraction(elem, state) *
         LinearFVEnthalpyVolumetricHeatTransfer::computeMatrixContribution();
}

Real
NTPLinearFVEnthalpyExchange::computeRightHandSideContribution()
{
  // Scale the h0 term by the same fraction as the diagonal, leaving alpha (Ts - T) intact.
  const auto elem = makeElemArg(_current_elem_info->elem());
  const auto state = determineState();
  const Real h = _var.getElemValue(*_current_elem_info, state);
  const Real delta_T = _temp_solid.getElemValue(*_current_elem_info, state) -
                       _temp_fluid.getElemValue(*_current_elem_info, state);
  return _h_solid_fluid(elem, state) * delta_T * _current_elem_volume +
         h * computeMatrixContribution();
}
