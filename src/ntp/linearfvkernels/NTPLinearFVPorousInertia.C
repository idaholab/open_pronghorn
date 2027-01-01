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

#include "NTPLinearFVPorousInertia.h"
#include "RhieChowMassFlux.h"
#include "LinearSystem.h"

registerMooseObject("OpenPronghornApp", NTPLinearFVPorousInertia);

InputParameters
NTPLinearFVPorousInertia::validParams()
{
  InputParameters params = LinearFVFluxKernel::validParams();
  params.addClassDescription(
      "Additional upwind inertia for a superficial velocity equation "
      "with unit pressure coefficient. External ports must be in free flow.");
  params.addRequiredParam<UserObjectName>("rhie_chow_user_object", "Provider of face mass fluxes");
  params.addRequiredParam<MooseFunctorName>("porosity", "Void fraction");
  params.addParam<MooseFunctorName>("fraction", 1, "Fraction of the correction applied");
  return params;
}

NTPLinearFVPorousInertia::NTPLinearFVPorousInertia(const InputParameters & params)
  : LinearFVFluxKernel(params),
    _rc(getUserObject<RhieChowMassFlux>("rhie_chow_user_object")),
    _porosity(getFunctor<Real>("porosity")),
    _fraction(getFunctor<Real>("fraction"))
{
  _rc.checkBlocks(_var);
}

void
NTPLinearFVPorousInertia::addMatrixContribution()
{
  if (_current_face_type != FaceInfo::VarFaceNeighbors::BOTH)
    return;

  // In each layer the transported velocity is u/eps. Dividing the
  // bulk momentum equation by eps gives the second factor 1/eps.
  const auto & fi = *_current_face_info;
  const auto state = determineState();
  const Real mass = _rc.getMassFlux(fi) * _current_face_area;
  const auto donor =
      (mass >= 0 ? fi.elemInfo() : fi.neighborInfo())->dofIndices()[_sys_num][_var_num];
  const auto add = [&](const ElemInfo * const info, Real outward)
  {
    if (!hasBlocks(info->subdomain_id()))
      return;
    const auto cell = makeElemArg(info->elem());
    const Real eps = _porosity(cell, state);
    if (!(eps > 0 && eps <= 1))
      mooseError("Expected a porosity in (0,1].");
    if (eps == 1)
      return;
    const Real correction = _fraction(cell, state) * outward * (1 / (eps * eps) - 1);
    const auto row = info->dofIndices()[_sys_num][_var_num];
    for (auto & matrix : _matrices)
      matrix->add(row, donor, correction);
  };
  add(fi.elemInfo(), mass);
  add(fi.neighborInfo(), -mass);
}
