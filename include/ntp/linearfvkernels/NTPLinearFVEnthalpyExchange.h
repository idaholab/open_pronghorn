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

#include "LinearFVEnthalpyVolumetricHeatTransfer.h"

/**
 * Include the local response of the particles in the gas enthalpy equation.
 * The fraction G / (alpha V + G) scales only the linearized temperature change.
 * G estimates conduction to adjacent cells and alpha V is the gas-solid conductance.
 */
class NTPLinearFVEnthalpyExchange : public LinearFVEnthalpyVolumetricHeatTransfer
{
public:
  static InputParameters validParams();

  NTPLinearFVEnthalpyExchange(const InputParameters & params);

  Real computeMatrixContribution() override;
  Real computeRightHandSideContribution() override;

protected:
  /// Particle conductivity (diagonal tensor) for the partial elimination
  const Moose::Functor<RealVectorValue> & _kappa_s;
  /// Smallest fraction 1 - beta kept on the gas diagonal
  const Real _floor;

  /// The fraction 1 - beta of the exchange coefficient on the gas diagonal
  Real diagonalFraction(const Moose::ElemArg & elem, const Moose::StateArg & state) const;
};
