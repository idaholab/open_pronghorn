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

#include "NTPRhieChowMassFlux.h"
#include "NTPElementGradient.h"
#include "LinearFVGradientReader.h"
#include "MathFVUtils.h"
#include "FEProblemBase.h"
#include "LinearSystem.h"
#include "MooseLinearVariableFV.h"
#include "PetscVectorReader.h"
#include "LinearFVExtrapolatedPressureBC.h"
#include "LinearFVPressureSymmetryBC.h"

registerMooseObject("OpenPronghornApp", NTPRhieChowMassFlux);

InputParameters
NTPRhieChowMassFlux::validParams()
{
  InputParameters params = RhieChowMassFlux::validParams();
  params.addParam<bool>(
      "include_predictor_jump",
      false,
      "Include the jump in rho H/A in the pressure reconstructed at a material interface");
  params.addClassDescription(
      "Rhie-Chow face mass flux of the segregated solvers with the series (half-segment "
      "resistance) face coupling, for steps of many orders of magnitude in the momentum diagonal "
      "such as packed beds next to free channels.");
  return params;
}

NTPRhieChowMassFlux::NTPRhieChowMassFlux(const InputParameters & params)
  : RhieChowMassFlux(params), _include_predictor_jump(getParam<bool>("include_predictor_jump"))
{
}

void
NTPRhieChowMassFlux::meshChanged()
{
  if (_gradient)
    _gradient->clearWeights();
  RhieChowMassFlux::meshChanged();
}

void
NTPRhieChowMassFlux::computeHbyA(bool verbose)
{
  RhieChowMassFlux::computeHbyA(verbose);

  if (!_gradient)
  {
    _gradient = dynamic_cast<NTPElementGradient *>(
        &_fe_problem.getFVGradientMethod(pressureGradientField().method().name(), _tid));
    if (!_gradient)
      paramError("pressure", "The pressure gradient must use NTPElementGradient.");
    _gradient->linkFlowSystem(*this);
  }

  const auto time_arg = Moose::currentState();
  std::vector<PetscVectorReader> hbya_reader;
  std::vector<PetscVectorReader> ainv_reader;
  for (const auto i : index_range(_HbyA_raw))
  {
    hbya_reader.emplace_back(*_HbyA_raw[i]);
    ainv_reader.emplace_back(*_Ainv_raw[i]);
  }
  const auto sys_num = _global_momentum_system_numbers[0];

  for (const auto * fi : _flow_face_info)
  {
    auto & Ainv = _Ainv[fi->id()];
    const auto & n = fi->normal();
    if (!_vel[0]->isInternalFace(*fi))
    {
      // Remove the tangential pressure flux on inclined walls and symmetry planes.
      if (!fi->boundaryIDs().empty())
      {
        const auto * bc = _p->getBoundaryCondition(*fi->boundaryIDs().begin());
        if (dynamic_cast<const LinearFVExtrapolatedPressureBC *>(bc) ||
            dynamic_cast<const LinearFVPressureSymmetryBC *>(bc))
        {
          Real normal_mobility = 0;
          for (const auto i : make_range(_dim))
            normal_mobility += n(i) * n(i) * Ainv(i);
          for (const auto i : make_range(_dim))
            Ainv(i) = normal_mobility;
        }
      }
      continue;
    }

    const auto elem_dof = fi->elemInfo()->dofIndices()[sys_num][0];
    const auto neighbor_dof = fi->neighborInfo()->dofIndices()[sys_num][0];
    const Real elem_rho = _rho(makeElemArg(fi->elemPtr()), time_arg);
    const Real neighbor_rho = _rho(makeElemArg(fi->neighborPtr()), time_arg);

    // The element occupies (1 - gC) of the segment between cell centers.
    const Real gc = fi->gC();
    Real elem_mobility = 0;
    Real neighbor_mobility = 0;
    Real hbya_flux = 0;
    Real predictor_jump = 0;
    const bool interface =
        _include_predictor_jump && fi->elemSubdomainID() != fi->neighborSubdomainID();
    for (const auto i : index_range(_HbyA_raw))
    {
      const Real M_elem = ainv_reader[i](elem_dof);
      const Real M_neighbor = ainv_reader[i](neighbor_dof);
      const Real f_elem = hbya_reader[i](elem_dof) / M_elem;
      const Real f_neighbor = hbya_reader[i](neighbor_dof) / M_neighbor;
      if (interface)
        predictor_jump += n(i) * (neighbor_rho * hbya_reader[i](neighbor_dof) -
                                  elem_rho * hbya_reader[i](elem_dof));
      Ainv(i) = Moose::FV::harmonicInterpolation(
          elem_rho * M_elem, neighbor_rho * M_neighbor, 1 - gc, gc);
      hbya_flux += n(i) * Ainv(i) * ((1 - gc) * f_elem + gc * f_neighbor);
      elem_mobility += n(i) * n(i) * M_elem;
      neighbor_mobility += n(i) * n(i) * M_neighbor;
    }
    _HbyA_flux[fi->id()] = hbya_flux;
    _gradient->setFaceWeight(
        *fi, elem_rho * elem_mobility, neighbor_rho * neighbor_mobility, predictor_jump);
  }
}
