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

#include "GeneralVectorPostprocessor.h"

#include <unordered_map>

/**
 * Diffuse grey exchange between the rings of the inner surface of the hot frit. Each
 * straight face in RZ generates one ring. The chamber is a frustum with a transparent gas.
 * The end disks reradiate unless a black outlet temperature is prescribed.
 */
class NTPChamberRadiation : public GeneralVectorPostprocessor
{
public:
  static InputParameters validParams();

  NTPChamberRadiation(const InputParameters & parameters);

  virtual void initialize() override;
  virtual void execute() override;

  /// Heat rate received by the chamber-side cell of the hot frit [W]
  Real heating(dof_id_type elem_id) const;

protected:
  const SubdomainID _chamber;
  const SubdomainID _wall;
  const Moose::Functor<Real> & _temperature;
  const Real _emissivity;
  const bool _open;
  const Real _outlet_temperature;

  /// Ring data in order of increasing axial coordinate
  VectorPostprocessorValue & _z;
  VectorPostprocessorValue & _area;
  VectorPostprocessorValue & _flux;
  VectorPostprocessorValue & _power;
  std::unordered_map<dof_id_type, Real> _heating;
};
