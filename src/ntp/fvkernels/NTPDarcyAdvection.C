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

#include "NTPDarcyAdvection.h"

registerMooseObject("OpenPronghornApp", NTPDarcyAdvection);

InputParameters
NTPDarcyAdvection::validParams()
{
  InputParameters params = NTPDarcyFluxInterface::validParams();
  params.addClassDescription("Upwind advection of a functor with the Darcy-Forchheimer face mass "
                             "flux of a pressure field, in convective form.");
  params.addRequiredParam<MooseFunctorName>("advected_quantity",
                                            "The advected functor, e.g. the specific enthalpy");
  params.addRequiredParam<MooseFunctorName>("boundary_value", "Advected quantity at the inlet");
  params.addRequiredParam<BoundaryName>("inlet", "Boundary with a prescribed mass flux");
  params.addRequiredParam<MooseFunctorName>(
      "inlet_mass_flux", "Inward mass flux used by the pressure Neumann condition [kg/(m^2 s)]");
  return params;
}

NTPDarcyAdvection::NTPDarcyAdvection(const InputParameters & params)
  : NTPDarcyFluxInterface(params),
    _q(getFunctor<ADReal>("advected_quantity")),
    _q_inlet(getFunctor<ADReal>("boundary_value")),
    _inlet(_mesh.getBoundaryID(getParam<BoundaryName>("inlet"))),
    _inlet_mass_flux(getFunctor<ADReal>("inlet_mass_flux"))
{
}

ADReal
NTPDarcyAdvection::computeQpResidual()
{
  mooseError("NTPDarcyAdvection assembles the element and neighbor sides separately");
}

std::pair<ADReal, ADReal>
NTPDarcyAdvection::sideResiduals()
{
  const auto state = determineState();
  const auto area = _face_info->faceArea() * _face_info->faceCoord();

  if (_face_type == FaceInfo::VarFaceNeighbors::BOTH)
  {
    const auto mdot = faceMassFlux(state);
    const auto q_elem = _q(elemArg(), state);
    const auto q_neighbor = _q(neighborArg(), state);
    const auto q_up = mdot > 0 ? q_elem : q_neighbor;
    return {area * mdot * (q_up - q_elem), -area * mdot * (q_up - q_neighbor)};
  }

  if (!_face_info->boundaryIDs().count(_inlet))
    return {0, 0};

  // Use the imposed mass flow even when the pressure iterate is still uniform.
  const bool elem_side = _face_type == FaceInfo::VarFaceNeighbors::ELEM;
  const auto cell = elem_side ? elemArg() : neighborArg();
  const auto face = singleSidedFaceArg();
  const ADReal residual =
      area * _inlet_mass_flux(face, state) * (_q(cell, state) - _q_inlet(face, state));
  return {elem_side ? residual : 0, elem_side ? 0 : residual};
}

void
NTPDarcyAdvection::computeResidual(const FaceInfo & fi)
{
  if (skipForBoundary(fi))
    return;
  _face_info = &fi;
  _normal = fi.normal();
  _face_type = fi.faceType(std::make_pair(_var.number(), _var.sys().number()));
  const auto [r_elem, r_neighbor] = sideResiduals();

  if (_face_type == FaceInfo::VarFaceNeighbors::ELEM ||
      _face_type == FaceInfo::VarFaceNeighbors::BOTH)
  {
    prepareVectorTag(_assembly, _var.number());
    _local_re(0) = MetaPhysicL::raw_value(r_elem);
    accumulateTaggedLocalResidual();
  }
  if (_face_type == FaceInfo::VarFaceNeighbors::NEIGHBOR ||
      _face_type == FaceInfo::VarFaceNeighbors::BOTH)
  {
    prepareVectorTagNeighbor(_assembly, _var.number());
    _local_re(0) = MetaPhysicL::raw_value(r_neighbor);
    accumulateTaggedLocalResidual();
  }
}

void
NTPDarcyAdvection::computeJacobian(const FaceInfo & fi)
{
  if (skipForBoundary(fi))
    return;
  _face_info = &fi;
  _normal = fi.normal();
  _face_type = fi.faceType(std::make_pair(_var.number(), _var.sys().number()));
  const auto [r_elem, r_neighbor] = sideResiduals();

  if (_face_type == FaceInfo::VarFaceNeighbors::ELEM ||
      _face_type == FaceInfo::VarFaceNeighbors::BOTH)
    addResidualsAndJacobian(
        _assembly, std::array<ADReal, 1>{{r_elem}}, _var.dofIndices(), _var.scalingFactor());
  if (_face_type == FaceInfo::VarFaceNeighbors::NEIGHBOR ||
      _face_type == FaceInfo::VarFaceNeighbors::BOTH)
    addResidualsAndJacobian(_assembly,
                            std::array<ADReal, 1>{{r_neighbor}},
                            _var.dofIndicesNeighbor(),
                            _var.scalingFactor());
}
