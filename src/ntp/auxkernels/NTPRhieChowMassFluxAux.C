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

#include "NTPRhieChowMassFluxAux.h"
#include "RhieChowMassFlux.h"
#include "FaceInfo.h"
#include "FVUtils.h"
#include "MooseMesh.h"

registerMooseObject("OpenPronghornApp", NTPRhieChowMassFluxAux);

InputParameters
NTPRhieChowMassFluxAux::validParams()
{
  InputParameters params = AuxKernel::validParams();
  params.addClassDescription("Cell superficial mass flux of the segregated solvers, reconstructed "
                             "from the Rhie-Chow face mass fluxes.");
  params.addRequiredParam<UserObjectName>("rhie_chow_user_object", "The Rhie-Chow object");
  params.addRequiredParam<MooseEnum>(
      "component", MooseEnum("x=0 y=1 z=2"), "Component of the mass flux");
  return params;
}

NTPRhieChowMassFluxAux::NTPRhieChowMassFluxAux(const InputParameters & parameters)
  : AuxKernel(parameters), _component(getParam<MooseEnum>("component")), _rc(nullptr)
{
  if (isNodal())
    paramError("variable", "Must be an elemental variable");
}

void
NTPRhieChowMassFluxAux::initialSetup()
{
  AuxKernel::initialSetup();
  _rc = &getUserObject<RhieChowMassFlux>("rhie_chow_user_object");
}

Real
NTPRhieChowMassFluxAux::computeValue()
{
  const auto & elem_info = _mesh.elemInfo(_current_elem->id());
  const Point & xc = elem_info.centroid();

  Real sum = 0;
  auto accumulate = [&](const Elem &,
                        const Elem *,
                        const FaceInfo * face,
                        const Point &,
                        Real coord,
                        bool outward)
  {
    const Real mdot = _rc->getMassFlux(*face);
    sum += (outward ? mdot : -mdot) * face->faceArea() * coord *
           (face->faceCentroid()(_component) - xc(_component));
  };
  Moose::FV::loopOverElemFaceInfo(*_current_elem,
                                  _mesh,
                                  accumulate,
                                  _mesh.getCoordSystem(_current_elem->subdomain_id()),
                                  _mesh.getAxisymmetricRadialCoord());
  return sum / (elem_info.volume() * elem_info.coordFactor());
}
