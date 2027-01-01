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

#include "NTPPackedBedFunctorMaterial.h"
#include "NS.h"
#include "NTPPackedBedCorrelations.h"

registerMooseObject("OpenPronghornApp", NTPPackedBedFunctorMaterial);
registerMooseObject("OpenPronghornApp", NTPPackedBedSegregatedFunctorMaterial);

template <bool is_ad>
InputParameters
NTPPackedBedFunctorMaterialTempl<is_ad>::validParams()
{
  InputParameters params = FunctorMaterial::validParams();
  params.addClassDescription(is_ad
                                 ? "Mass mobility and heat transfer in a packed-bed fuel element."
                                 : "Momentum drag and heat transfer in a packed-bed fuel element.");
  params.addRequiredRangeCheckedParam<Real>(
      "porosity", "porosity > 0 & porosity < 1", "Bed void fraction [-]");
  params.addRequiredRangeCheckedParam<Real>(
      "particle_diameter", "particle_diameter > 0", "Particle diameter [m]");
  params.addParam<MooseEnum>(
      "pressure_drop_model", MooseEnum("kta ergun", "kta"), "Packed-bed pressure-drop closure");
  params.addParam<MooseEnum>("heat_transfer_model",
                             MooseEnum("achenbach kta", "achenbach"),
                             "Particle-to-fluid Nusselt-number correlation");
  params.addParam<MooseFunctorName>(
      "orifice_multiplier", 1, "Cold-frit orifice multiplier on the pressure drop [-]");
  params.addRequiredParam<Real>("solid_conductivity", "Particle material conductivity [W/(m K)]");
  params.addParam<bool>("include_gas_conductivity",
                        true,
                        "Include the gas contribution in the solid mixture rule. "
                        "This does not change diffusion in the gas equation.");
  params.addParam<Real>("axial_conductivity_multiplier", 1, "Multiplier on the axial conductivity");
  params.addParam<Real>(
      "radial_conductivity_multiplier", 1, "Multiplier on the radial conductivity");
  params.addRangeCheckedParam<Real>("particle_emissivity",
                                    0,
                                    "particle_emissivity >= 0 & particle_emissivity <= 1",
                                    "Emissivity of the particles (0 disables radiation)");
  params.addParam<MooseEnum>(
      "radiation_model",
      MooseEnum("parallel_plates zbs breitbach_barthels", "parallel_plates"),
      "Parallel plates with the directional conductivity multipliers, or isotropic radiation "
      "between spheres with the Zehner-Schluender or Breitbach-Barthels correlation");
  params.addParam<MooseFunctorName>(
      "radiation_fraction", 1, "Fraction of the radiative conductivity for continuation");
  params.addParam<MooseFunctorName>(
      "solid_temperature", "T_solid", "Particle temperature (for the radiative conductivity)");
  params.addRangeCheckedParam<Real>(
      "dispersion_coefficient",
      0,
      "dispersion_coefficient >= 0",
      "Coefficient C of the gas thermal dispersion conductivity C Pe k = C |G| cp d (about 0.1 "
      "transverse, 0.5 longitudinal); 0 switches it off");
  params.addParam<MooseFunctorName>(
      "dispersion_name", "k_dispersion", "Name of the gas thermal dispersion conductivity");
  params.addRangeCheckedParam<Real>("minimum_reynolds",
                                    1e-3,
                                    "minimum_reynolds > 0",
                                    "Floor on the Reynolds numbers used in the correlations");

  params.addParam<MooseFunctorName>(NS::density, NS::density, "Fluid density");
  params.addParam<MooseFunctorName>(NS::mu, NS::mu, "Fluid dynamic viscosity");
  params.addParam<MooseFunctorName>(NS::k, NS::k, "Fluid thermal conductivity");
  params.addParam<MooseFunctorName>(NS::cp, NS::cp, "Fluid isobaric specific heat");
  params.addParam<MooseFunctorName>("mass_flux_x", "Reconstructed superficial mass flux in x");
  params.addParam<MooseFunctorName>("mass_flux_y", "Reconstructed superficial mass flux in y");
  params.addParam<MooseFunctorName>("mass_flux_z", "Reconstructed superficial mass flux in z");
  if constexpr (is_ad)
  {
    params.addParam<MooseFunctorName>(NS::pressure, NS::pressure, "Pressure");
    params.addParam<MooseFunctorName>(
        "rho_mobility_name", "rho_mobility", "Name of the mass mobility vector rho M [s]");
    params.addParam<MooseFunctorName>(
        "speed_name", "superficial_speed", "Name of the superficial speed [m/s]");
  }
  else
  {
    params.addParam<MooseFunctorName>("u", "vel_x", "Superficial velocity in x");
    params.addParam<MooseFunctorName>("v", "vel_y", "Superficial velocity in y");
    params.addParam<MooseFunctorName>(
        "drag_name", "darcy_drag", "Name of the Darcy coefficient vector");
  }
  params.addParam<MooseFunctorName>(
      "alpha_name", "alpha", "Name of the interphase coefficient h a_s [W/(m^3 K)]");
  params.addParam<MooseFunctorName>(
      "kappa_name", "kappa_solid", "Name of the solid effective conductivity vector");
  return params;
}

template <bool is_ad>
NTPPackedBedFunctorMaterialTempl<is_ad>::NTPPackedBedFunctorMaterialTempl(
    const InputParameters & parameters)
  : FunctorMaterial(parameters),
    _eps(getParam<Real>("porosity")),
    _d(getParam<Real>("particle_diameter")),
    _pressure_drop_model(getParam<MooseEnum>("pressure_drop_model")),
    _heat_transfer_model(getParam<MooseEnum>("heat_transfer_model")),
    _k_solid(getParam<Real>("solid_conductivity")),
    _include_gas_conductivity(getParam<bool>("include_gas_conductivity")),
    _k_axial_mult(getParam<Real>("axial_conductivity_multiplier")),
    _k_radial_mult(getParam<Real>("radial_conductivity_multiplier")),
    _emissivity(getParam<Real>("particle_emissivity")),
    _radiation_model(getParam<MooseEnum>("radiation_model")),
    _radiation_fraction(getFunctor<Scalar>("radiation_fraction")),
    _T_solid(_emissivity > 0 ? &getFunctor<Scalar>("solid_temperature") : nullptr),
    _dispersion(getParam<Real>("dispersion_coefficient")),
    _Re_floor(getParam<Real>("minimum_reynolds")),
    _rho(getFunctor<Scalar>(NS::density)),
    _mu(getFunctor<Scalar>(NS::mu)),
    _k_fluid(getFunctor<Scalar>(NS::k)),
    _cp(getFunctor<Scalar>(NS::cp)),
    _p(is_ad ? &getFunctor<Scalar>(NS::pressure) : nullptr),
    _u(!is_ad && !isParamValid("mass_flux_x") ? &getFunctor<Scalar>("u") : nullptr),
    _v(!is_ad && !isParamValid("mass_flux_x") ? &getFunctor<Scalar>("v") : nullptr),
    _orifice(getFunctor<Scalar>("orifice_multiplier")),
    _G_x(isParamValid("mass_flux_x") ? &getFunctor<Scalar>("mass_flux_x") : nullptr),
    _G_y(isParamValid("mass_flux_y") ? &getFunctor<Scalar>("mass_flux_y") : nullptr),
    _G_z(isParamValid("mass_flux_z") ? &getFunctor<Scalar>("mass_flux_z") : nullptr)
{
  if (_radiation_model != "parallel_plates" && _k_solid <= 0)
    paramError("solid_conductivity", "Radiation between spheres requires positive conductivity.");
  if (bool(_G_x) != bool(_G_y) || (_G_z && !_G_x))
    paramError("mass_flux_x", "Supply the x and y components together with any z component.");

  // In a layer only one cell thick, use the mass flux from the faces for the
  // correlations. A cell pressure gradient averages across the porosity jump.
  const auto speed = [this](const auto & r, const auto & t) -> Scalar
  {
    using std::sqrt;
    if (_G_x)
    {
      const auto x = (*_G_x)(r, t);
      const auto y = (*_G_y)(r, t);
      const Scalar z = _G_z ? (*_G_z)(r, t) : Scalar(0);
      return sqrt(x * x + y * y + z * z + (is_ad ? 1e-20 : 0)) / _rho(r, t);
    }
    if constexpr (is_ad)
    {
      Scalar M, U;
      mobility(r, t, M, U);
      return U;
    }
    else
      return std::hypot((*_u)(r, t), (*_v)(r, t));
  };

  if constexpr (is_ad)
  {
    addFunctorProperty<Scalar>(getParam<MooseFunctorName>("speed_name"), speed);
    addFunctorProperty<Vector>(getParam<MooseFunctorName>("rho_mobility_name"),
                               [this](const auto & r, const auto & t) -> Vector
                               {
                                 Scalar M, U;
                                 mobility(r, t, M, U);
                                 const auto rhoM = _rho(r, t) * M;
                                 return Vector(rhoM, rhoM, rhoM);
                               });
  }
  else
  {
    using NTPPackedBed::PressureDrop;
    const auto model = _pressure_drop_model == "kta" ? PressureDrop::KTA : PressureDrop::ERGUN;
    addFunctorProperty<Vector>(getParam<MooseFunctorName>("drag_name"),
                               [this, model, speed](const auto & r, const auto & t) -> Vector
                               {
                                 const auto mu = _mu(r, t);
                                 const auto U = speed(r, t);
                                 const auto A =
                                     NTPPackedBed::viscousCoefficient(model, mu, _eps, _d);
                                 const auto B = NTPPackedBed::inertialCoefficient(
                                     model, _rho(r, t), mu, U, _eps, _d, _Re_floor);
                                 const auto D = _orifice(r, t) * (A + B * U) / mu;
                                 return Vector(D, D, D);
                               });
  }

  using NTPPackedBed::HeatTransfer;
  const auto model =
      _heat_transfer_model == "achenbach" ? HeatTransfer::ACHENBACH : HeatTransfer::KTA;
  const Real area = NTPPackedBed::specificSurface(_eps, _d);
  addFunctorProperty<Scalar>(
      getParam<MooseFunctorName>("alpha_name"),
      [this, speed, model, area](const auto & r, const auto & t) -> Scalar
      {
        const auto k = _k_fluid(r, t);
        const auto Nu = NTPPackedBed::nusselt(
            model, _rho(r, t), _mu(r, t), k, _cp(r, t), speed(r, t), _eps, _d, _Re_floor);
        return Nu * k / _d * area;
      });

  addFunctorProperty<Vector>(
      getParam<MooseFunctorName>("kappa_name"),
      [this](const auto & r, const auto & t) -> Vector
      {
        Scalar k = (1 - _eps) * _k_solid;
        if (_include_gas_conductivity)
          k += _eps * _k_fluid(r, t);
        if (_T_solid)
        {
          const Scalar T = (*_T_solid)(r, t);
          const Scalar f = _radiation_fraction(r, t);
          if (_radiation_model != "parallel_plates")
          {
            const Scalar k_rad =
                f *
                NTPPackedBed::packedRadiativeConductivity(
                    T, _emissivity, _d, _eps, _k_solid, _radiation_model == "breitbach_barthels");
            return Vector(
                _k_radial_mult * k + k_rad, _k_axial_mult * k + k_rad, _k_radial_mult * k + k_rad);
          }
          k += f * NTPPackedBed::radiativeConductivity(T, _emissivity, _d);
        }
        return Vector(_k_radial_mult * k, _k_axial_mult * k, _k_radial_mult * k);
      });

  // gas thermal dispersion, C |G| cp d
  addFunctorProperty<Scalar>(getParam<MooseFunctorName>("dispersion_name"),
                             [this, speed](const auto & r, const auto & t) -> Scalar
                             {
                               if (_dispersion == 0)
                                 return Scalar(0);
                               return NTPPackedBed::dispersionConductivity(
                                   speed(r, t) * _rho(r, t), _cp(r, t), _d, _dispersion);
                             });
}

template <bool is_ad>
template <typename Space, typename Time>
void
NTPPackedBedFunctorMaterialTempl<is_ad>::mobility(const Space & r,
                                                  const Time & t,
                                                  Scalar & M,
                                                  Scalar & speed) const
{
  using std::sqrt;

  const Real eps = _eps;
  const Real d = _d;
  const auto rho = _rho(r, t);
  const auto mu = _mu(r, t);
  const auto mult = _orifice(r, t);
  const auto grad_p = _p->gradient(r, t);
  // the small offset keeps the derivative of |grad p| finite where the gradient vanishes
  const auto G = sqrt(grad_p * grad_p + 1e-6);

  using NTPPackedBed::PressureDrop;
  const auto model = _pressure_drop_model == "kta" ? PressureDrop::KTA : PressureDrop::ERGUN;
  const Scalar A = mult * NTPPackedBed::viscousCoefficient(model, mu, eps, d);
  // |u| = M G and -grad p = (A + B |u|) u give B G M^2 + A M - 1 = 0
  const auto solve = [&](const Scalar & B) { return 2 / (A + sqrt(A * A + 4 * B * G)); };

  // Ergun is explicit; the weak Re_m^-0.1 dependence of KTA is a fixed point started from Ergun
  const Scalar zero_speed = 0;
  M = solve(mult * NTPPackedBed::inertialCoefficient(
                       PressureDrop::ERGUN, rho, mu, zero_speed, eps, d, _Re_floor));
  if (model == PressureDrop::KTA)
    for (unsigned int it = 0; it < 12; ++it)
    {
      const Scalar u = M * G;
      M = solve(mult * NTPPackedBed::inertialCoefficient(model, rho, mu, u, eps, d, _Re_floor));
    }
  speed = M * G;
}

template class NTPPackedBedFunctorMaterialTempl<true>;
template class NTPPackedBedFunctorMaterialTempl<false>;
