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

#pragma once

#include "AuxKernel.h"
class SinglePhaseFluidProperties;

/**
 * Deviations from the molecular hydrogen properties for the segregated element.
 * Update with the lagged pressure and temperature between steady solves. The
 * enthalpy correction is advected separately from the molecular enthalpy.
 */
class NTPHydrogenStateAux : public AuxKernel
{
public:
  static InputParameters validParams();
  NTPHydrogenStateAux(const InputParameters & parameters);

protected:
  Real computeValue() override;
  const Moose::Functor<Real> & _pressure;
  const Moose::Functor<Real> & _temperature;
  const SinglePhaseFluidProperties & _gas;
  const SinglePhaseFluidProperties * _dense;
  const bool _equilibrium;
  const MooseEnum _quantity;
};
