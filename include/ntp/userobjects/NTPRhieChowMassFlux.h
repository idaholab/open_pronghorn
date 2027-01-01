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

#pragma once

#include "RhieChowMassFlux.h"

class NTPElementGradient;

/**
 * Rhie-Chow coupling for the free channels, frits and bed of the NTP element.
 * Interpolate the mass mobility as two resistances in series and integrate the
 * momentum source over the same two half cells.
 */
class NTPRhieChowMassFlux : public RhieChowMassFlux
{
public:
  static InputParameters validParams();

  NTPRhieChowMassFlux(const InputParameters & params);

  void computeHbyA(bool verbose) override;
  void meshChanged() override;

protected:
  /// Include the jump in the normal momentum predictor at a material interface.
  const bool _include_predictor_jump;

  /// The pressure gradient uses the same normal mobilities as the pressure correction.
  NTPElementGradient * _gradient = nullptr;
};
