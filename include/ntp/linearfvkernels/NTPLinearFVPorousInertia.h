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

#include "LinearFVFluxKernel.h"

class RhieChowMassFlux;

/**
 * Correct the first order momentum advection of the pressure-normalized
 * superficial velocity equation in stationary porous layers.
 */
class NTPLinearFVPorousInertia : public LinearFVFluxKernel
{
public:
  static InputParameters validParams();
  NTPLinearFVPorousInertia(const InputParameters & parameters);

  void addMatrixContribution() override;
  Real computeElemMatrixContribution() override { return 0; }
  Real computeNeighborMatrixContribution() override { return 0; }
  Real computeElemRightHandSideContribution() override { return 0; }
  Real computeNeighborRightHandSideContribution() override { return 0; }
  Real computeBoundaryMatrixContribution(const LinearFVBoundaryCondition &) override { return 0; }
  Real computeBoundaryRHSContribution(const LinearFVBoundaryCondition &) override { return 0; }

protected:
  const RhieChowMassFlux & _rc;
  const Moose::Functor<Real> & _porosity;
  const Moose::Functor<Real> & _fraction;
};
