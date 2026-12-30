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

#include "NTPLinearFVViscousStressCorrection.h"
#include "TurbulenceMethods.h"
#include "SubProblem.h"
#include "NS.h"

registerMooseObject("OpenPronghornApp", NTPLinearFVViscousStressCorrection);

InputParameters
NTPLinearFVViscousStressCorrection::validParams()
{
  InputParameters params = LinearFVFluxKernel::validParams();
  params.addClassDescription(
      "Transpose and dilatation part of the compressible Newtonian viscous stress, "
      "mu (grad u^T - 2/3 div(u) I) . n, on the internal faces of the kernel's blocks (explicit).");
  params.addRequiredParam<MooseFunctorName>(NS::mu, "Dynamic viscosity (effective if turbulent)");
  MooseEnum component("x=0 y=1 z=2");
  params.addRequiredParam<MooseEnum>("momentum_component", component, "Momentum component");
  params.addRequiredParam<MooseFunctorName>("u", "Velocity in the x direction");
  params.addParam<MooseFunctorName>("v", "Velocity in the y direction");
  params.addParam<MooseFunctorName>("w", "Velocity in the z direction");
  return params;
}

NTPLinearFVViscousStressCorrection::NTPLinearFVViscousStressCorrection(
    const InputParameters & params)
  : LinearFVFluxKernel(params),
    _mu(getFunctor<Real>(NS::mu)),
    _index(getParam<MooseEnum>("momentum_component")),
    _u(getFunctor<Real>("u")),
    _v(isParamValid("v") ? &getFunctor<Real>("v") : nullptr),
    _w(isParamValid("w") ? &getFunctor<Real>("w") : nullptr),
    _rz_radial_coord(getBlockCoordSystem() == Moose::COORD_RZ
                         ? _subproblem.getAxisymmetricRadialCoord()
                         : libMesh::invalid_uint),
    _face_stress(0)
{
  const auto dim = _subproblem.mesh().dimension();
  if ((dim > 1 && !_v) || (dim > 2 && !_w))
    paramError("u", "Supply the velocity in each mesh direction.");
  if (_index >= dim)
    paramError("momentum_component", "Not a component of the mesh dimension");
  NS::requestVelocityGradients(_subproblem, _tid, params);
}

bool
NTPLinearFVViscousStressCorrection::hasFaceSide(const FaceInfo & fi, const bool fi_elem_side) const
{
  // only faces with both cells in the blocks: no stress across a porosity jump or a boundary
  if (!fi.neighborPtr() || !hasBlocks(fi.elemPtr()->subdomain_id()) ||
      !hasBlocks(fi.neighborPtr()->subdomain_id()))
    return false;
  return LinearFVFluxKernel::hasFaceSide(fi, fi_elem_side);
}

Real
NTPLinearFVViscousStressCorrection::faceStress()
{
  if (_cached_rhs_contribution)
    return _face_stress;

  const auto state = determineState();
  const auto & fi = *_current_face_info;
  const Real gc = fi.gC();

  const auto stress = [&](const Elem * elem)
  {
    const auto grad =
        NS::computeVelocityGradient(_u, _v, _w, makeElemArg(elem), state, _rz_radial_coord);
    auto column = grad.column(_index);
    column(_index) -= 2. / 3 * grad.trace();
    return column;
  };

  const auto face_vector = gc * stress(fi.elemPtr()) + (1 - gc) * stress(fi.neighborPtr());
  const Real mu_face = gc * _mu(makeElemArg(fi.elemPtr()), state) +
                       (1 - gc) * _mu(makeElemArg(fi.neighborPtr()), state);
  _face_stress = mu_face * (face_vector * fi.normal());
  _cached_rhs_contribution = true;
  return _face_stress;
}

Real
NTPLinearFVViscousStressCorrection::computeElemRightHandSideContribution()
{
  return faceStress() * _current_face_area;
}

Real
NTPLinearFVViscousStressCorrection::computeNeighborRightHandSideContribution()
{
  return -faceStress() * _current_face_area;
}
