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

#include "NTPDarcyMassFluxFunctorMaterial.h"
#include "FaceInfo.h"
#include "FVUtils.h"
#include "MooseMesh.h"
#include "MeshDivision.h"
#include "MooseVariableScalar.h"
#include "FEProblemBase.h"

registerMooseObject("OpenPronghornApp", NTPDarcyMassFluxFunctorMaterial);

InputParameters
NTPDarcyMassFluxFunctorMaterial::validParams()
{
  InputParameters params = FunctorMaterial::validParams();
  params.addClassDescription("Cell superficial mass flux of a Darcy-type flow, reconstructed from "
                             "its face mass fluxes, as an AD functor.");
  params.addRequiredParam<VariableName>("pressure", "The pressure variable");
  params.addRequiredParam<MooseFunctorName>("rho_mobility",
                                            "Diagonal mass mobility rho M [s], as in the kernels");
  params.addCoupledVar("orifice_log_multiplier", "As in NTPDarcyMassFlux");
  params.addParam<MeshDivisionName>("mesh_division", "As in NTPDarcyMassFlux");
  params.addParam<std::vector<SubdomainName>>("orifice_blocks", {}, "As in NTPDarcyMassFlux");
  params.addRequiredParam<BoundaryName>("inlet", "Boundary with a prescribed mass flux");
  params.addRequiredParam<MooseFunctorName>(
      "inlet_mass_flux", "Inward mass flux used by the pressure Neumann condition [kg/(m^2 s)]");
  params.addParam<MooseFunctorName>("mass_flux_x_name", "G_x", "Name of the radial component");
  params.addParam<MooseFunctorName>("mass_flux_y_name", "G_y", "Name of the axial component");
  params.addParam<MooseFunctorName>("mass_flux_z_name", "G_z", "Name of the third component");
  return params;
}

NTPDarcyMassFluxFunctorMaterial::NTPDarcyMassFluxFunctorMaterial(const InputParameters & parameters)
  : FunctorMaterial(parameters),
    _pressure(dynamic_cast<const MooseVariableFV<Real> &>(
        _subproblem.getVariable(_tid, getParam<VariableName>("pressure")))),
    _flux(_pressure, getFunctor<ADRealVectorValue>("rho_mobility")),
    _inlet(_mesh.getBoundaryID(getParam<BoundaryName>("inlet"))),
    _inlet_mass_flux(getFunctor<ADReal>("inlet_mass_flux"))
{
  if (isCoupledScalar("orifice_log_multiplier"))
  {
    if (!isParamValid("mesh_division"))
      paramError("mesh_division", "Required with 'orifice_log_multiplier'");
    const auto ids = _mesh.getSubdomainIDs(getParam<std::vector<SubdomainName>>("orifice_blocks"));
    _flux.setOrifice(_fe_problem.getMeshDivision(getParam<MeshDivisionName>("mesh_division")),
                     *getScalarVar("orifice_log_multiplier", 0),
                     std::set<SubdomainID>(ids.begin(), ids.end()));
  }

  const std::vector<std::string> names = {
      "mass_flux_x_name", "mass_flux_y_name", "mass_flux_z_name"};
  for (const auto component : make_range(3u))
    addFunctorProperty<ADReal>(
        getParam<MooseFunctorName>(names[component]),
        [this, component](const auto & r, const auto & t) -> ADReal
        {
          const Elem * elem = nullptr;
          if constexpr (std::is_same_v<std::decay_t<decltype(r)>, Moose::ElemArg>)
            elem = r.elem;
          else if constexpr (std::is_same_v<std::decay_t<decltype(r)>, Moose::FaceArg>)
            elem = r.face_side ? r.face_side : r.fi->elemPtr();
          else
            mooseError("NTPDarcyMassFluxFunctorMaterial is evaluated on cells (or faces) only");
          return cellMassFlux(*elem, t)(component);
        });
}

ADRealVectorValue
NTPDarcyMassFluxFunctorMaterial::cellMassFlux(const Elem & elem,
                                              const Moose::StateArg & state) const
{
  const auto & elem_info = _mesh.elemInfo(elem.id());
  const Point & xc = elem_info.centroid();

  ADRealVectorValue sum;
  auto accumulate = [&](const Elem &,
                        const Elem *,
                        const FaceInfo * face,
                        const Point &,
                        Real coord,
                        bool outward)
  {
    ADReal mdot;
    if (_pressure.isInternalFace(*face) || _pressure.isDirichletBoundaryFace(*face, &elem, state))
      mdot = (outward ? 1 : -1) * _flux.massFlux(*face, state);
    else
    {
      // Only a prescribed inflow contributes on a Neumann boundary.
      if (!face->boundaryIDs().count(_inlet))
        return;
      mdot = -_inlet_mass_flux(
          Moose::FaceArg{
              face, Moose::FV::LimiterType::CentralDifference, true, false, &elem, nullptr},
          state);
    }

    for (const auto i : make_range(Moose::dim))
      sum(i) += mdot * face->faceArea() * coord * (face->faceCentroid()(i) - xc(i));
  };
  Moose::FV::loopOverElemFaceInfo(elem,
                                  _mesh,
                                  accumulate,
                                  _mesh.getCoordSystem(elem.subdomain_id()),
                                  _mesh.getAxisymmetricRadialCoord());
  return sum / (elem_info.volume() * elem_info.coordFactor());
}
