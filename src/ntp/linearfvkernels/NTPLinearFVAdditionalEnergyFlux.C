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

#include "NTPLinearFVAdditionalEnergyFlux.h"
#include "RhieChowMassFlux.h"
#include "TurbulenceMethods.h"
#include "MooseMesh.h"

registerMooseObject("OpenPronghornApp", NTPLinearFVAdditionalEnergyFlux);

InputParameters
NTPLinearFVAdditionalEnergyFlux::validParams()
{
  InputParameters params = LinearFVFluxKernel::validParams();
  params.addClassDescription("Advect an additional energy with the mass flux and include optional "
                             "internal viscous work in a segregated enthalpy equation.");
  params.addRequiredParam<UserObjectName>("rhie_chow_user_object", "Provider of face mass fluxes");
  params.addParam<MooseFunctorName>("specific_energy", 0, "Additional energy per unit mass (J/kg)");
  params.addParam<MooseFunctorName>(
      "mu", "Effective viscosity for the stress work (zero outside the channels)");
  params.addParam<MooseFunctorName>("u", "Velocity in x");
  params.addParam<MooseFunctorName>("v", "Velocity in y");
  params.addParam<MooseFunctorName>("w", "Velocity in z");
  return params;
}

NTPLinearFVAdditionalEnergyFlux::NTPLinearFVAdditionalEnergyFlux(const InputParameters & params)
  : LinearFVFluxKernel(params),
    _rc(getUserObject<RhieChowMassFlux>("rhie_chow_user_object")),
    _energy(getFunctor<Real>("specific_energy")),
    _mu(isParamValid("mu") ? &getFunctor<Real>("mu") : nullptr),
    _u(isParamValid("u") ? &getFunctor<Real>("u") : nullptr),
    _v(isParamValid("v") ? &getFunctor<Real>("v") : nullptr),
    _w(isParamValid("w") ? &getFunctor<Real>("w") : nullptr),
    _radial(getBlockCoordSystem() == Moose::COORD_RZ ? _subproblem.getAxisymmetricRadialCoord()
                                                     : libMesh::invalid_uint)
{
  _rc.checkBlocks(_var);
  if (_mu)
  {
    if (!_u || (_subproblem.mesh().dimension() >= 2 && !_v) ||
        (_subproblem.mesh().dimension() == 3 && !_w))
      paramError("u", "Provide the velocity components for the stress work.");
    NS::requestVelocityGradients(_subproblem, _tid, params);
  }
}

Real
NTPLinearFVAdditionalEnergyFlux::flux() const
{
  const auto & fi = *_current_face_info;
  const auto state = determineState();
  const Real mass = _rc.getMassFlux(fi);
  const auto left = makeElemArg(fi.elemPtr());
  const auto right = makeElemArg(fi.neighborPtr());
  Real energy = mass * _energy(mass >= 0 ? left : right, state);
  if (_mu && (*_mu)(left, state) > 0 && (*_mu)(right, state) > 0)
  {
    const auto work = [&](const auto & cell)
    {
      const auto grad = NS::computeVelocityGradient(*_u, _v, _w, cell, state, _radial);
      const RealVectorValue velocity(
          (*_u)(cell, state), _v ? (*_v)(cell, state) : 0, _w ? (*_w)(cell, state) : 0);
      Real contraction = 0;
      for (unsigned int i = 0; i < LIBMESH_DIM; ++i)
        for (unsigned int j = 0; j < LIBMESH_DIM; ++j)
          contraction += velocity(i) * fi.normal()(j) *
                         (grad(i, j) + grad(j, i) - (i == j ? 2 * grad.trace() / 3 : 0));
      return (*_mu)(cell, state) * contraction;
    };
    energy -= fi.gC() * work(left) + (1 - fi.gC()) * work(right);
  }
  return energy * _current_face_area;
}

Real
NTPLinearFVAdditionalEnergyFlux::computeElemRightHandSideContribution()
{
  return -flux();
}

Real
NTPLinearFVAdditionalEnergyFlux::computeNeighborRightHandSideContribution()
{
  return flux();
}

Real
NTPLinearFVAdditionalEnergyFlux::computeBoundaryRHSContribution(const LinearFVBoundaryCondition &)
{
  // Stationary walls and traction-free ports do no viscous work.
  const Real mass = _rc.getMassFlux(*_current_face_info);
  return mass == 0 ? 0
                   : -mass * _energy(singleSidedFaceArg(_current_face_info), determineState()) *
                         _current_face_area;
}
