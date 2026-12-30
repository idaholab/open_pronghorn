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

#include "FVFluxKernel.h"
#include "NTPDarcyFaceFlux.h"

/**
 * Common parameters and mass flux for the Darcy pressure and energy equations.
 *
 * Orifice solved with the flow: with a scalar 'orifice_log_multiplier' lambda holding one value per
 * slice of 'mesh_division', the mobility of a cell in 'orifice_blocks' (the cold frit) and slice j
 * is divided by exp(lambda_j) before the face interpolation, i.e. its drag is multiplied by
 * chi_j = exp(lambda_j). The scalar is read here, in the kernel, so that its derivatives enter the
 * Jacobian.
 */
class NTPDarcyFluxInterface : public FVFluxKernel
{
public:
  static InputParameters validParams();

  NTPDarcyFluxInterface(const InputParameters & params);

protected:
  /// Mass flux through the current face, positive along the face normal (element to neighbor)
  ADReal faceMassFlux(const Moose::StateArg & state) const;

  /// The face-flux calculator shared with the other Darcy objects
  NTPDarcyFaceFlux _flux;
};
