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

#include "NTPLinearFVChamberRadiation.h"
#include "NTPChamberRadiation.h"
#include "ElemInfo.h"

registerMooseObject("OpenPronghornApp", NTPLinearFVChamberRadiation);

InputParameters
NTPLinearFVChamberRadiation::validParams()
{
  InputParameters params = LinearFVElementalKernel::validParams();
  params.addClassDescription("Net radiative heat received by the hot frit from the chamber.");
  params.addRequiredParam<UserObjectName>("radiation", "Chamber radiation vector postprocessor");
  params.addParam<MooseFunctorName>(
      "radiation_fraction", 1, "Uniform fraction of the radiative heat rate for continuation");
  return params;
}

NTPLinearFVChamberRadiation::NTPLinearFVChamberRadiation(const InputParameters & parameters)
  : LinearFVElementalKernel(parameters),
    _radiation(getUserObject<NTPChamberRadiation>("radiation")),
    _fraction(getFunctor<Real>("radiation_fraction"))
{
}

Real
NTPLinearFVChamberRadiation::computeRightHandSideContribution()
{
  const auto * elem = _current_elem_info->elem();
  // The enclosure balance already includes the area of the ring.
  return _fraction(makeElemArg(elem), determineState()) * _radiation.heating(elem->id());
}
