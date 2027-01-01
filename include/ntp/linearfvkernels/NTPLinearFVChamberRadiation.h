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

#include "LinearFVElementalKernel.h"

class NTPChamberRadiation;

/// Add the net radiation received by the frit at the previous outer iteration.
class NTPLinearFVChamberRadiation : public LinearFVElementalKernel
{
public:
  static InputParameters validParams();

  NTPLinearFVChamberRadiation(const InputParameters & parameters);

  virtual Real computeMatrixContribution() override { return 0; }
  virtual Real computeRightHandSideContribution() override;

protected:
  const NTPChamberRadiation & _radiation;
  const Moose::Functor<Real> & _fraction;
};
