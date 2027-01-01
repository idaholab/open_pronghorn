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

#include "FunctorMaterial.h"

/**
 * Packed-bed closures for the frits and the fuel bed. The coupled model solves
 * for pressure and needs the mobility. SIMPLE and PIMPLE solve for velocity
 * and use the same pressure drop law as a momentum sink.
 */
template <bool is_ad>
class NTPPackedBedFunctorMaterialTempl : public FunctorMaterial
{
public:
  static InputParameters validParams();

  NTPPackedBedFunctorMaterialTempl(const InputParameters & parameters);

protected:
  using Scalar = GenericReal<is_ad>;
  using Vector = GenericRealVectorValue<is_ad>;

  /// Mobility M [m^3 s / kg] and superficial speed |u| from the local pressure gradient
  template <typename Space, typename Time>
  void mobility(const Space & r, const Time & t, Scalar & M, Scalar & speed) const;

  const Real _eps;
  const Real _d;
  const MooseEnum _pressure_drop_model;
  const MooseEnum _heat_transfer_model;
  const Real _k_solid;
  const bool _include_gas_conductivity;
  const Real _k_axial_mult;
  const Real _k_radial_mult;
  /// Particle emissivity (0: no radiative conductivity) and the particle temperature
  const Real _emissivity;
  const MooseEnum _radiation_model;
  const Moose::Functor<Scalar> & _radiation_fraction;
  const Moose::Functor<Scalar> * const _T_solid;
  /// Coefficient of the gas thermal dispersion conductivity (0: none)
  const Real _dispersion;
  /// Smallest Reynolds number used in the correlations
  const Real _Re_floor;

  const Moose::Functor<Scalar> & _rho;
  const Moose::Functor<Scalar> & _mu;
  const Moose::Functor<Scalar> & _k_fluid;
  const Moose::Functor<Scalar> & _cp;
  const Moose::Functor<Scalar> * const _p;
  const Moose::Functor<Scalar> * const _u;
  const Moose::Functor<Scalar> * const _v;
  /// Spatially varying drag multiplier (orifice shaping)
  const Moose::Functor<Scalar> & _orifice;
  /// Optional reconstructed cell mass flux for the heat-transfer speed
  const Moose::Functor<Scalar> * const _G_x;
  const Moose::Functor<Scalar> * const _G_y;
  const Moose::Functor<Scalar> * const _G_z;
};

typedef NTPPackedBedFunctorMaterialTempl<true> NTPPackedBedFunctorMaterial;
typedef NTPPackedBedFunctorMaterialTempl<false> NTPPackedBedSegregatedFunctorMaterial;
