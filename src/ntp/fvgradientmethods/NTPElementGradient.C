//* This file is part of OpenPronghorn.
//* https://github.com/idaholab/open_pronghorn
//* https://mooseframework.inl.gov/open_pronghorn
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
//*
//* Copyright 2025, Battelle Energy Alliance, LLC
//* ALL RIGHTS RESERVED
//*

#include "NTPElementGradient.h"
#include "FaceInfo.h"
#include "FEProblemBase.h"
#include "LinearSystem.h"
#include "MooseLinearVariableFV.h"
#include "RhieChowMassFlux.h"

registerMooseObject("OpenPronghornApp", NTPElementGradient);

InputParameters
NTPElementGradient::validParams()
{
  auto params = FVGreenGaussGradient::validParams();
  params.addClassDescription("Computes the pressure gradient using the half-cell conductances "
                             "from NTPRhieChowMassFlux.");
  params.addParam<std::vector<SubdomainName>>(
      "channel_blocks",
      {},
      "Free channels where the velocity gradient excludes the jump at the frit.");
  return params;
}

NTPElementGradient::NTPElementGradient(const InputParameters & params)
  : FVGreenGaussGradient(params)
{
}

void
NTPElementGradient::resolveGradientMethodDependencies(FEProblemBase & problem)
{
  const auto & channels = getParam<std::vector<SubdomainName>>("channel_blocks");
  const auto ids = problem.mesh().getSubdomainIDs(channels);
  _channel_blocks = {ids.begin(), ids.end()};
}

void
NTPElementGradient::linkFlowSystem(const RhieChowMassFlux & rc)
{
  if (_rc && _rc != &rc)
    mooseError("Use a separate NTPElementGradient for each flow system.");
  _rc = &rc;
}

void
NTPElementGradient::setFaceWeight(const FaceInfo & fi,
                                  const Real elem_mobility,
                                  const Real neighbor_mobility,
                                  const Real predictor_jump)
{
  const Real elem_conductance = elem_mobility / (1 - fi.gC());
  const Real neighbor_conductance = neighbor_mobility / fi.gC();
  const Real sum = elem_conductance + neighbor_conductance;
  // Match -rho H/A - rho M grad(p) on the two half cells. Both predictors
  // use the normal pointing from the element to its neighbor.
  _weights[fi.id()] = {elem_conductance / sum, predictor_jump * (fi.dCN() * fi.normal()) / sum};
}

FVGreenGaussGradient::InternalFaceValues
NTPElementGradient::internalFaceValues(const FaceInfo & fi,
                                       const ElemInfo & elem_info,
                                       const ElemInfo & neighbor_info,
                                       const MooseLinearVariableFV<Real> & variable,
                                       const Real elem_value,
                                       const Real neighbor_value) const
{
  if (_rc && variable.sys().number() == _rc->pressureSystem().number() &&
      variable.number() == _rc->pressureVariableNumber())
  {
    const auto it = _weights.find(fi.id());
    if (it != _weights.end())
    {
      const auto & [weight, offset] = it->second;
      const Real pressure = weight * elem_value + (1 - weight) * neighbor_value + offset;
      return {pressure, pressure};
    }
  }

  if (_rc && !_channel_blocks.empty() &&
      _channel_blocks.count(elem_info.subdomain_id()) !=
          _channel_blocks.count(neighbor_info.subdomain_id()))
    for (const auto i : make_range(_rc->dimension()))
      if (variable.sys().number() == _rc->momentumSystem(i).number() &&
          variable.number() == _rc->velocityVariable(i).number())
        return {elem_value, neighbor_value};

  return FVGreenGaussGradient::internalFaceValues(
      fi, elem_info, neighbor_info, variable, elem_value, neighbor_value);
}
