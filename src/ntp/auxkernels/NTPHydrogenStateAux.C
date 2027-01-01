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

#include "NTPHydrogenStateAux.h"
#include "SinglePhaseFluidProperties.h"
#include "NASA7Polynomials.h"

registerMooseObject("OpenPronghornApp", NTPHydrogenStateAux);

InputParameters
NTPHydrogenStateAux::validParams()
{
  auto params = AuxKernel::validParams();
  params.addClassDescription("Hydrogen property increments relative to frozen molecular hydrogen "
                             "for a steady segregated solve.");
  params.addRequiredParam<MooseFunctorName>("pressure", "Absolute pressure (Pa)");
  params.addRequiredParam<MooseFunctorName>("temperature", "Temperature (K)");
  params.addRequiredParam<UserObjectName>("gas", "Reference molecular hydrogen");
  params.addParam<UserObjectName>("dense",
                                  "Normal hydrogen below the matching interval (200 to 300 K)");
  params.addParam<bool>("equilibrium", false, "Equilibrate H2 with atomic H at high temperature");
  params.addRequiredParam<MooseEnum>(
      "quantity",
      MooseEnum("dh rho_ratio mu_ratio k_ratio atomic_fraction"),
      "Enthalpy increment (J/kg), ratio to the reference property or mass fraction of H");
  return params;
}

NTPHydrogenStateAux::NTPHydrogenStateAux(const InputParameters & params)
  : AuxKernel(params),
    _pressure(getFunctor<Real>("pressure")),
    _temperature(getFunctor<Real>("temperature")),
    _gas(getUserObject<SinglePhaseFluidProperties>("gas")),
    _dense(isParamValid("dense") ? &getUserObject<SinglePhaseFluidProperties>("dense") : nullptr),
    _equilibrium(getParam<bool>("equilibrium")),
    _quantity(getParam<MooseEnum>("quantity"))
{
  if (isNodal())
    paramError("variable", "Use an elemental variable.");
}

Real
NTPHydrogenStateAux::computeValue()
{
  const auto cell = makeElemArg(_current_elem);
  const auto state = determineState();
  const Real p = _pressure(cell, state);
  const Real T = _temperature(cell, state);
  const bool ratio = _quantity == "rho_ratio" || _quantity == "mu_ratio" || _quantity == "k_ratio";

  if (_dense && T < 300 && _quantity != "atomic_fraction")
  {
    if (T < 20 || p <= 0)
      mooseError("Invalid dense hydrogen state at ", p, " Pa and ", T, " K.");
    const Real t = std::max(Real(0), (T - 200) / 100);
    const Real weight = 1 - t * t * (3 - 2 * t);
    if (_quantity == "rho_ratio")
      return 1 + weight * (_dense->rho_from_p_T(p, T) / _gas.rho_from_p_T(p, T) - 1);
    if (_quantity == "mu_ratio")
      return 1 + weight * (_dense->mu_from_p_T(p, T) / _gas.mu_from_p_T(p, T) - 1);
    if (_quantity == "k_ratio")
    {
      const auto k = _dense->k_from_p_T(p, T);
      if (!(k > 0) || !std::isfinite(k))
        mooseError("Invalid dense hydrogen conductivity at ", p, " Pa and ", T, " K.");
      return 1 + weight * (k / _gas.k_from_p_T(p, T) - 1);
    }

    // One fixed reference for both property sets, independent of local pressure.
    const Real pref = NASA7::reference_pressure;
    return weight * (_dense->h_from_p_T(p, T) - _dense->h_from_p_T(pref, 300) -
                     _gas.h_from_p_T(p, T) + _gas.h_from_p_T(pref, 300));
  }
  if (!_equilibrium || T < 1000 || _quantity == "mu_ratio" || _quantity == "k_ratio")
    return ratio ? 1 : 0;

  // H2 -> 2 H. GRI-Mech 3.0, atomic hydrogen above 1000 K, reference pressure 1 atm.
  // Continue cp at 3500 K as for the molecular gas. Temperatures above the fit
  // can occur on the way to the steady solution.
  static const auto h2 = NASA7::speciesData("H2");
  const Real Tc = std::min(T, Real(3500));
  const Real cp = NASA7::cpOverR(h2, Tc);
  const Real hm = Tc * NASA7::hOverRT(h2, Tc) + cp * (T - Tc);
  const Real sm = NASA7::sOverR(h2, Tc) + cp * std::log(T / Tc);
  const Real ha = 2.5 * T + 25473.6599;
  const Real sa = 2.5 * std::log(T) - 0.446682853;
  const Real log_Kp = (hm - 2 * ha) / T + 2 * sa - sm;
  if (p <= 0)
    mooseError("Hydrogen dissociation requires a positive absolute pressure.");
  const Real x = 1 / std::sqrt(1 + 4 * p / NASA7::reference_pressure * std::exp(-log_Kp));
  if (_quantity == "rho_ratio")
    return 1 / (1 + x);
  if (_quantity == "atomic_fraction")
    return x;
  return x * 8.314462618 / _gas.molarMass() * (2 * ha - hm);
}
