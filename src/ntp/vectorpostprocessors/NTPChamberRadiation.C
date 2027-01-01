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

#include "NTPChamberRadiation.h"
#include "FEProblemBase.h"
#include "MooseMesh.h"
#include "FaceInfo.h"

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"

#include <algorithm>
#include <array>
#include <map>

registerMooseObject("OpenPronghornApp", NTPChamberRadiation);

InputParameters
NTPChamberRadiation::validParams()
{
  InputParameters params = GeneralVectorPostprocessor::validParams();
  params.addClassDescription(
      "Diffuse grey radiation between the rings of a conical or cylindrical chamber in RZ. "
      "The gas is transparent and the closed ends reradiate. Positive flux leaves the frit.");
  params.addRequiredParam<SubdomainName>("chamber", "Chamber block");
  params.addRequiredParam<SubdomainName>("wall", "Frit block adjoining the chamber");
  params.addRequiredParam<MooseFunctorName>("temperature", "Frit surface temperature [K]");
  params.addRequiredRangeCheckedParam<Real>(
      "emissivity", "emissivity > 0 & emissivity <= 1", "Frit surface emissivity");
  params.addRangeCheckedParam<Real>(
      "outlet_temperature",
      "outlet_temperature >= 0",
      "Black surroundings seen through the outlet at maximum z [K]. Omit for a reradiating end.");
  return params;
}

NTPChamberRadiation::NTPChamberRadiation(const InputParameters & parameters)
  : GeneralVectorPostprocessor(parameters),
    _chamber(_fe_problem.mesh().getSubdomainID(getParam<SubdomainName>("chamber"))),
    _wall(_fe_problem.mesh().getSubdomainID(getParam<SubdomainName>("wall"))),
    _temperature(getFunctor<Real>("temperature")),
    _emissivity(getParam<Real>("emissivity")),
    _open(isParamValid("outlet_temperature")),
    _outlet_temperature(_open ? getParam<Real>("outlet_temperature") : 0),
    _z(declareVector("z")),
    _area(declareVector("area")),
    _flux(declareVector("flux")),
    _power(declareVector("power"))
{
  if (_wall == _chamber)
    paramError("wall", "The wall and chamber must be different blocks.");
}

void
NTPChamberRadiation::initialize()
{
  _heating.clear();
}

void
NTPChamberRadiation::execute()
{
  const auto & mesh = _fe_problem.mesh();
  if (mesh.getCoordSystem(_wall) != Moose::COORD_RZ || mesh.getAxisymmetricRadialCoord() != 0)
    mooseError("Chamber radiation requires an RZ mesh with x = r and y = z.");

  // Each pair of consecutive axial cuts bounds a ring. Collect its two ends and its temperature
  // on the processor owning the wall cell. A ring is identified by its lower axial coordinate.
  std::map<Real, dof_id_type> local_cells;
  std::vector<std::array<Real, 5>> rings;
  for (const auto * fi : mesh.faceInfo())
  {
    if (!fi->neighborPtr())
      continue;
    const bool wall_first = fi->elem().subdomain_id() == _wall;
    const auto & wall = wall_first ? fi->elem() : fi->neighbor();
    const auto & gas = wall_first ? fi->neighbor() : fi->elem();
    if (wall.subdomain_id() != _wall || gas.subdomain_id() != _chamber ||
        wall.processor_id() != processor_id())
      continue;
    const auto side = wall.build_side_ptr(wall_first ? fi->elemSideID() : fi->neighborSideID());
    const auto a = side->point(0)(1) < side->point(1)(1) ? 0 : 1;
    const auto & lo = side->point(a);
    const auto & hi = side->point(1 - a);
    if (lo(0) <= 0 || hi(0) <= 0 || lo(1) >= hi(1))
      mooseError("The chamber must have a positive radius and one wall face per axial interval.");
    rings.push_back(
        {lo(1), lo(0), hi(1), hi(0), _temperature(makeElemArg(&wall), determineState())});
    local_cells[lo(1)] = wall.id();
  }
  _communicator.allgather(rings);
  if (rings.empty())
    mooseError("No chamber-wall interface found.");
  std::sort(rings.begin(), rings.end());

  const unsigned int n = rings.size();
  std::vector<Real> z(n + 1), r(n + 1);
  z[n] = rings.back()[2];
  r[n] = rings.back()[3];
  for (const auto i : make_range(n))
  {
    z[i] = rings[i][0];
    r[i] = rings[i][1];
    if (i && (z[i] != rings[i - 1][2] || r[i] != rings[i - 1][3]))
      mooseError("The chamber wall must be a contiguous sequence of rings.");
    const auto radius = r[0] + (z[i] - z[0]) / (z[n] - z[0]) * (r[n] - r[0]);
    if (std::abs(r[i] - radius) > 1e-9 * r[i])
      mooseError("The chamber wall must be a straight line in RZ.");
  }

  // Exchange area A_i F_ij of two coaxial disks, in a form that avoids subtracting
  // nearly equal numbers for distant disks. All intermediate disks lie in the frustum.
  const auto disk = [&](unsigned int i, unsigned int j)
  {
    const Real a = r[i] * r[i];
    const Real b = r[j] * r[j];
    const Real c = a + b + Utility::pow<2>(z[i] - z[j]);
    return 2 * libMesh::pi * a * b / (c + std::sqrt(std::max(0., c * c - 4 * a * b)));
  };

  // Index the rings first and the two end disks last. Subtracting disk exchange areas
  // isolates the rays connecting a given pair of rings. Each ring also sees itself.
  std::vector<Real> area(n + 2);
  DenseMatrix<Real> exchange(n + 2, n + 2);
  area[n] = disk(0, 0);
  area[n + 1] = disk(n, n);
  exchange(n, n + 1) = exchange(n + 1, n) = disk(0, n);
  for (const auto i : make_range(n))
  {
    area[i] = libMesh::pi * (r[i] + r[i + 1]) * std::hypot(z[i + 1] - z[i], r[i + 1] - r[i]);
    exchange(i, n) = exchange(n, i) = disk(0, i) - disk(0, i + 1);
    exchange(i, n + 1) = exchange(n + 1, i) = disk(i + 1, n) - disk(i, n);
    exchange(i, i) = area[i] - disk(i, i) - disk(i + 1, i + 1) + 2 * disk(i, i + 1);
    for (unsigned int j = i + 1; j < n; ++j)
      exchange(i, j) = exchange(j, i) =
          disk(i + 1, j) - disk(i, j) - disk(i + 1, j + 1) + disk(i, j + 1);
  }

  // J_i = e_i sigma T_i^4 + (1 - e_i) sum_j F_ij J_j. A reradiating disk has J_i = G_i.
  constexpr Real sigma = 5.670374419e-8;
  DenseMatrix<Real> system(n + 2, n + 2);
  DenseVector<Real> rhs(n + 2), J(n + 2);
  for (const auto i : make_range(n + 2))
  {
    const Real e = i < n ? _emissivity : (i == n + 1 && _open ? 1 : 0);
    const Real T = i < n ? rings[i][4] : _outlet_temperature;
    rhs(i) = e * sigma * Utility::pow<4>(T);
    for (const auto j : make_range(n + 2))
      system(i, j) = (i == j ? 1 : 0) - (1 - e) * exchange(i, j) / area[i];
  }
  system.lu_solve(rhs, J);

  _z.resize(n);
  _area.resize(n);
  _flux.resize(n);
  _power.assign(n, 0);
  for (const auto i : make_range(n))
  {
    _z[i] = 0.5 * (z[i] + z[i + 1]);
    _area[i] = area[i];
    for (const auto j : make_range(n + 2))
      _power[i] += exchange(i, j) * (J(i) - J(j));
    _flux[i] = _power[i] / _area[i];
    const auto it = local_cells.find(z[i]);
    if (it != local_cells.end())
      _heating[it->second] -= _power[i];
  }
}

Real
NTPChamberRadiation::heating(dof_id_type elem_id) const
{
  const auto it = _heating.find(elem_id);
  return it == _heating.end() ? 0 : it->second;
}
