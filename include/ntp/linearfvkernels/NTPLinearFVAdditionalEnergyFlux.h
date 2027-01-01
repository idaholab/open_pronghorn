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
 * Additional energy flux in the steady segregated h equation.
 * The mass flux carries a prescribed specific energy (e.g. kinetic energy).
 * Optionally include viscous work on internal faces of the open channels.
 */
class NTPLinearFVAdditionalEnergyFlux : public LinearFVFluxKernel
{
public:
  static InputParameters validParams();
  NTPLinearFVAdditionalEnergyFlux(const InputParameters & parameters);

  Real computeElemMatrixContribution() override { return 0; }
  Real computeNeighborMatrixContribution() override { return 0; }
  Real computeBoundaryMatrixContribution(const LinearFVBoundaryCondition &) override { return 0; }
  Real computeElemRightHandSideContribution() override;
  Real computeNeighborRightHandSideContribution() override;
  Real computeBoundaryRHSContribution(const LinearFVBoundaryCondition &) override;

protected:
  Real flux() const;
  const RhieChowMassFlux & _rc;
  const Moose::Functor<Real> & _energy;
  const Moose::Functor<Real> * _mu;
  const Moose::Functor<Real> * _u;
  const Moose::Functor<Real> * _v;
  const Moose::Functor<Real> * _w;
  const unsigned int _radial;
};
